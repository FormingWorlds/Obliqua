# Tests of the spectrum driver (src/driver.jl): distinct modes, copies of repeated modes, and the threaded loop.

using Test
using Obliqua
using LinearAlgebra: BLAS

@testset "driver" begin
    @testset "distinct modes" begin
        # the legacy spectrum: (2, 2) twice at the same frequency, (2, 0) once
        nmk = [(2, 0, 1), (2, 2, 1), (2, 2, 3)]
        solve, rep = Obliqua.distinct_modes(nmk, fill(2e-7, 3))
        @test solve == [1, 2] && rep == [1, 2, 2]
        # equal frequency but different order m: both solved (maps depend on m)
        solve, rep = Obliqua.distinct_modes([(2, 0, -2), (2, 2, 0)], [1e-6, 1e-6])
        @test solve == [1, 2] && rep == [1, 2]
        # opposite frequencies are different modes here (no conjugate symmetry assumed)
        @test Obliqua.distinct_modes([(2, 2, 1), (2, 2, 3)], [1e-6, -1e-6])[1] == [1, 2]
        @test Obliqua.distinct_modes(Tuple{Int,Int,Int}[], Float64[]) == (Int[], Int[])
    end

    @testset "copy of a repeated mode" begin
        Nσ, nl = 3, 5
        out = (kT = zeros(ComplexF64, Nσ, 2), kL = zeros(ComplexF64, Nσ, 2), prf = zeros(Nσ, nl),
               mμ = zeros(Nσ, 2, 2, nl), mκ = zeros(Nσ, 2, 2, nl), ml = zeros(Nσ, 2, 2, nl),
               mf = zeros(Nσ, 2, 2, nl), md = zeros(Nσ, 2, 2, nl))
        s = (iseg = 2, i_start = 3, i_end = 5)
        out.kT[2, 2], out.kL[2, 2] = 0.3 - 0.01im, -0.1 + 0.002im
        out.prf[2, :] .= 1:5
        out.mμ[2, :, :, :] .= 7.0
        Obliqua.copy_mode!(out, s, 3, 2)
        @test out.kT[3, 2] == out.kT[2, 2] && out.kL[3, 2] == out.kL[2, 2]
        @test out.prf[3, 3:5] == [3.0, 4.0, 5.0]
        @test all(iszero, out.prf[3, 1:2])            # layers of other segments untouched
        @test all(==(7.0), out.mμ[3, :, :, 3:5]) && all(iszero, out.mμ[3, :, :, 1:2])
    end

    @testset "solve_spectrum!: capped Love numbers and their heating" begin
        # a response far above the cap (n = 2: Re k <= 4.5, |Im k| <= 3) with a heating that is not yet scaled to it; like the
        # tidal work it grows as σ
        dv, R = [2.0, 3.0], 6e6
        resp(n, σ) = (k = ComplexF64(10 - 5im), prf = [1.0, 2.0] .* (σ / 1e-6), ch = repeat([0.25 0.5], 4) .* (σ / 1e-6),
                      closure = 1.0, passive = true, finite = true)
        nmk = [(2, 2, s) for s in vcat(-3:-1, 1:12)]
        σ = [1e-6 * s for (_, _, s) in nmk]
        for tables in (false, true), cap in (false, true), ec in (false, true)
            k, prf, ch = zeros(ComplexF64, 15), zeros(15, 2), zeros(15, 4, 2)
            o = (tables = tables, rtol_k = 1e-3, rtol_h = 1e-2, dx0 = 0.5, prior = false, enforce_ec = ec, cap_LN = cap,
                 key = "test_driver", model = "fluid1d-relax")
            Obliqua.solve_spectrum!(k, prf, ch, resp, nmk, σ, ones(15), 0.1, dv, R, o)
            im_k = cap ? 3.0 : 5.0
            @test k ≈ [complex(cap ? 4.5 : 10.0, -sign(x) * im_k) for x in σ] rtol = 1e-10
            # heating: the tidal work of the returned Love number with enforce_ec, else as solved ((1 x 2 + 2 x 3) σ / 1e-6)
            heat = ec ? [-Obliqua.tidal_pref(2, abs(x), R) * -im_k for x in σ] : 8.0 .* abs.(σ) ./ 1e-6
            @test prf * dv ≈ heat rtol = 1e-10
            @test prf[:, 2] ≈ 2 .* prf[:, 1] rtol = 1e-10
            @test dropdims(sum(ch, dims = 2), dims = 2) ≈ prf rtol = 1e-10
        end
    end

    @testset "solve_spectrum!: groups of a rotating body" begin
        # grouping: per degree without rotation; per (n, m, sign of σ) with it, m = 0 sharing one group
        nmk = [(2, 0, -1), (2, 0, 1), (2, 2, 1), (2, 2, 3), (3, 2, 1)]
        σ = [1e-6, -1e-6, 2e-6, -2e-6, 3e-6]
        @test Obliqua.spectrum_groups(nmk, σ, false) == [((2, -1, 1), [1, 2, 3, 4]), ((3, -1, 1), [5])]
        @test Obliqua.spectrum_groups(nmk, σ, true) ==
              [((2, 0, 1), [1, 2]), ((2, 2, 1), [3]), ((2, 2, -1), [4]), ((3, 2, 1), [5])]
        @test isempty(Obliqua.spectrum_groups(Tuple{Int,Int,Int}[], Float64[], true))
        # a response odd in the spin: σ < 0 takes the conjugate of the response with the spin reversed (g = -1), and
        # the static mode is solved without rotation
        calls = Tuple{Int,Int,Int}[]; lk = ReentrantLock()     # the driver may call resp from several threads
        function resp(n, σ; m = -1, g = 0)
            lock(() -> push!(calls, (n, m, g)), lk)
            kr = ComplexF64(0.3 + 0.01 * m * g, σ == 0 ? 0.0 : -1e-3 * (1 + 0.1 * g))
            return (k = kr, prf = [1.0, 1.0], ch = fill(0.5, 4, 2), closure = 1.0, passive = true, finite = true)
        end
        nmk = [(2, 2, 1), (2, 2, 3), (2, 2, 2), (2, 0, 1), (2, 0, -1)]
        σ = [1e-6, -1e-6, 0.0, 1e-6, -1e-6]
        k, prf, ch = zeros(ComplexF64, 5), zeros(5, 2), zeros(5, 4, 2)
        o = (tables = false, enforce_ec = true, cap_LN = false, key = "test_driver", model = "veitchii", rot = true)
        Obliqua.solve_spectrum!(k, prf, ch, resp, nmk, σ, ones(5), 0.1, [1.0, 1.0], 6e6, o)
        @test k[1] ≈ 0.32 - 1.1e-3im && k[2] ≈ conj(0.28 - 0.9e-3im)
        @test k[3] ≈ 0.3 && (2, -1, 0) in calls                  # static: the non-rotating response
        @test k[4] ≈ 0.3 - 1.1e-3im && k[5] ≈ conj(k[4])         # m = 0: one group, g = 1
        @test all(sign.(σ) .* imag.(k) .<= 0)
        # discrimination: without rotation the two m = 2 modes are conjugates of one response
        k0 = zeros(ComplexF64, 5)
        Obliqua.solve_spectrum!(k0, zeros(5, 2), zeros(5, 4, 2), (n, σ) -> resp(n, σ), nmk, σ, ones(5), 0.1,
                                [1.0, 1.0], 6e6, merge(o, (rot = false,)))
        @test k0[2] ≈ conj(k0[1]) && abs(k[2] - k0[2]) > 1e-3
    end

    @testset "threaded loop" begin
        # every index visited once, results independent of the number of threads
        x = zeros(100)
        Obliqua.foreach_mode(i -> (x[i] = sqrt(i)), collect(1:100))
        @test x == sqrt.(1:100)
        y = zeros(100)
        Obliqua.foreach_mode(i -> (y[i] = 1.0), [3, 50, 99])
        @test sum(y) == 3.0 && y[50] == 1.0
        # BLAS threads restored, also when a task throws
        nb = BLAS.get_num_threads()
        Obliqua.foreach_mode(i -> nothing, collect(1:8))
        @test BLAS.get_num_threads() == nb
        @test_throws Exception Obliqua.foreach_mode(i -> i == 5 ? error("fail") : nothing, collect(1:8))
        @test BLAS.get_num_threads() == nb
        # serial when the model keeps global state
        order = Int[]
        Obliqua.foreach_mode(i -> push!(order, i), collect(1:20); threaded=false)
        @test order == collect(1:20)
        @test all(v -> v.threads, values(Obliqua.MODEL_INFO))   # every model may run its frequencies in parallel
        @info "driver test ran on $(Threads.nthreads()) thread(s)"
    end
end
