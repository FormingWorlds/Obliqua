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
