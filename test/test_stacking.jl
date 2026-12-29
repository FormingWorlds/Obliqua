const TIER = :integration

# Tests of the stacking of segments (stack_segments!, src/segments.jl): Love numbers and heating of one, neighbouring
# and loaded segments, against values worked out by hand, and the fallback for a factor out of range.

using Test
using Obliqua

# segment results for `kT`, `kL` (one mode, one layer per segment) with unit heating everywhere
stack_out(kT, kL) = (kT = reshape(ComplexF64.(kT), 1, :), kL = reshape(ComplexF64.(kL), 1, :), prf = ones(1, length(kT)),
                     mμ = ones(1, 1, 1, length(kT)), mκ = ones(1, 1, 1, length(kT)), ml = ones(1, 1, 1, length(kT)),
                     mf = ones(1, 1, 1, length(kT)), md = ones(1, 1, 1, length(kT)))
stack!(out, segs) = Obliqua.stack_segments!(out, segs, [(i, i) for i in eachindex(segs)], [(2, 2, 1)], [1e-5], 1)

@testset "stacking" begin
    k1, k2, kL = 0.3 - 0.01im, 0.5 - 0.02im, -0.2 + 0.005im

    @testset "Heating after the passivity fallback" begin
        a, b = 0.5 + 0.125im, 0.25 + 0.125im
        out = stack_out([a, b], [0., 0.])
        k = only(stack!(out, ["solid", "fluid"]))
        expected = a + (1 - 2a / 3) * b
        @test k ≈ expected
        @test vec(out.prf) ≈ fill(imag(expected) / imag(a + b), 2)
        @test vec(out.md) ≈ vec(out.prf)
    end

    @testset "one segment: unchanged" begin
        out = stack_out([k1], [kL])
        @test stack!(out, ["solid"]) == [k1]
        @test out.prf == ones(1, 1)
    end

    @testset "unloaded neighbours: Love numbers add" begin
        out = stack_out([k1, k2], [kL, 0])
        @test stack!(out, ["solid", "mush"]) ≈ [k1 + k2] rtol=1e-14
        @test out.prf == ones(1, 2)                     # heating untouched
    end

    @testset "loaded solid: k = kT + (1 + kL) k_above" begin
        out = stack_out([k1, k2], [kL, 0])
        k = stack!(out, ["solid", "fluid"])[1]
        @test k ≈ 0.7001 - 0.0235im rtol=1e-12          # by hand
        @test out.prf[1, :] ≈ fill(0.0235 / 0.03, 2) rtol=1e-12
        @test out.mμ[1, 1, 1, :] ≈ out.prf[1, :] rtol=1e-14
    end

    @testset "heating follows the dissipation of the stack" begin
        # the heating of both segments, scaled by the factor, must sum to the Im k of the planet
        for kl in (-0.2 + 0.005im, -0.4 + 0.01im, -0.1 + 0.0im)
            out = stack_out([k1, k2], [kl, 0])
            out.prf[1, :] .= -imag.([k1, k2])
            k = stack!(out, ["solid", "fluid"])[1]
            @test sum(out.prf) ≈ -imag(k) rtol=1e-12
        end
    end

    @testset "factor out of range: homogeneous load Love number" begin
        out = stack_out([k1, k2], [-0.2 + 0.1im, 0])    # factor = -0.8
        k = @test_logs (:warn, r"out of range") stack!(out, ["solid", "fluid"])
        @test k[1] ≈ k1 + (1 - 2 / 3 * k1) * k2 rtol=1e-12
        @test imag(k[1]) < 0 && all(out.prf .> 0)
    end
end

@testset "Cancellation of signed tidal work" begin
    # The unweighted work cancels, but the load leaves positive work.
    out = stack_out([0.3 - 0.01im, 0.1 + 0.01im], [-0.2, 0.])
    out.prf[1, :] .= [0.01, -0.01]
    @test_throws DomainError stack!(out, ["solid", "fluid"])
end

@testset "Heat in a loaded stack with a 0D layer" begin
    for load in (-0.2 + 0.005im, -0.2 + 0.1im)
        out = stack_out([0.3 - 0.01im, 0.5 - 0.02im, 0.1 - 0.005im], [load, 0, 0])
        out.prf[1, :] .= -imag.(out.kT[1, :])
        k = stack!(out, ["solid", "fluid", "mush"])
        @test sum(out.prf) ≈ -imag(k[1]) rtol=1e-12
        @test out.prf[1, 1] ≈ 2 * out.prf[1, 3] rtol=1e-12
    end
    for (σ, k) in ((0., 0.2 + 0im), (1e-5, 0.2 + 0.01im))
        out = stack_out([k], [0.])
        total = [k]
        Obliqua.passivity_clamp!(total, [σ], 1, out)
        @test iszero(imag(total[1]))
        @test all(iszero, out.prf) && all(iszero, out.mμ)
    end
end

# Heating of whole runs: every solid / fluid model pair, and an interp mush between two 0D layers

@testset "Integrated heat of each solid and fluid model" begin
    cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
    ob = cfg["orbit"]["obliqua"]
    ob["cap_LN"] = true
    ob["m"] = [0, 2]
    ob["s_min"], ob["s_max"] = 0, 5
    r = collect(range(3.48e6, 6.371e6, length=13))
    dv = (4π / 3) .* diff(r .^ 3)
    ρ = collect(range(5100., 3300., length=12))
    ω = 2π / 32665.897569353245
    mktempdir() do dir
        cfg["params"]["out"]["path"] = dir
        for solid in ("solid0d", "none", "solid1d", "solid1d-relax"), fluid in ("fluid0d", "none", "fluid1d")
            ob["module_solid"], ob["module_fluid"] = solid, fluid
            for ns in (12, 0, 6)
                @testset "$solid, $fluid, $ns solid layers" begin
                    liquid = (1:12) .> ns
                    ϕ = Float64.(liquid)
                    η = ifelse.(liquid, 0.1, 1e17)
                    μ = ifelse.(liquid, 1e6, 6.5e10)
                    perm = ifelse.(liquid, 1e-8, 0.)
                    for enforce in (true, false)
                        !enforce && (startswith(solid, "solid1d") || fluid == "fluid1d") && continue
                        ob["enforce_ec"] = enforce
                        H, P, _, σ, _ = Obliqua.run_tides(ω, ω, 0.05, 2.21740365e7, 7.1664e22, ρ, ρ, r, η,
                            η ./ (ϕ .+ 1e-15), μ, fill(1.8e11, 12), fill(1e11, 12), fill(1e10, 12), ϕ, perm, cfg)
                        @test minimum(σ) < 0 < maximum(σ) && any(iszero, σ)
                        q = H .* ρ
                        @test isfinite(P) && P >= 0
                        @test sum(q .* dv) ≈ P rtol=1e-10
                        for (model, cells) in ((solid, 1:ns), (fluid, ns+1:12))
                            isempty(cells) && continue
                            if model == "none"
                                @test all(iszero, q[cells])
                            elseif endswith(model, "0d")
                                @test all(>(0), q[cells])
                                @test q[cells] ≈ fill(q[first(cells)], length(cells)) rtol=1e-12
                                @test !isapprox(H[first(cells)], H[last(cells)], rtol=1e-4)
                            end
                        end
                    end
                end
            end
        end
    end
end

@testset "Interpolated mush between two 0D layers" begin
    cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
    ob = cfg["orbit"]["obliqua"]
    ob["cap_LN"] = true
    ob["module_solid"], ob["module_fluid"] = "solid0d", "fluid0d"
    ob["n"], ob["m"] = [2, 3], [0, 1, 2]
    ob["s_min"], ob["s_max"] = 0, 5
    r = collect(range(3.48e6, 6.371e6, length=13))
    dv = (4π / 3) .* diff(r .^ 3)
    ρ = fill(4500., 12)
    ϕ = repeat([0., 0.3, 1.], inner=4)
    η = repeat([1e17, 1e9, 0.1], inner=4)
    ω = 2π / 32665.897569353245
    mktempdir() do dir
        cfg["params"]["out"]["path"] = dir
        for enforce in (false, true)
            ob["enforce_ec"] = enforce
            H, P, _, _, _ = Obliqua.run_tides(ω, ω, 0.05, 2.21740365e7, 7.1664e22, ρ, ρ, r, η,
                η ./ (ϕ .+ 1e-15), fill(6.5e10, 12), fill(1.8e11, 12), fill(1e11, 12),
                fill(1e10, 12), ϕ, zeros(12), cfg)
            @test P > 0
            @test sum(H .* ρ .* dv) ≈ P rtol=1e-10
            @test H[5] > H[6] && H[8] > H[7]
        end
    end
end
