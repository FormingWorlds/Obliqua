# Tests of the stacking of segments (stack_segments!, src/segments.jl): Love numbers and heating of one, neighbouring
# and loaded segments, against values worked out by hand, and the fallback for a factor out of range.

using Test
using Obliqua

# segment results for `kT`, `kL` (one mode, one layer per segment) with unit heating everywhere
stack_out(kT, kL; heat0d=false) = (heat0d = heat0d, kT = reshape(ComplexF64.(kT), 1, :), kL = reshape(ComplexF64.(kL), 1, :), prf = ones(1, length(kT)),
                     mμ = ones(1, 1, 1, length(kT)), mκ = ones(1, 1, 1, length(kT)), ml = ones(1, 1, 1, length(kT)),
                     mf = ones(1, 1, 1, length(kT)), md = ones(1, 1, 1, length(kT)))
stack!(out, segs) = Obliqua.stack_segments!(out, segs, [(i, i) for i in eachindex(segs)], [(2, 2, 1)], [1e-5], 1)

@testset "stacking" begin
    k1, k2, kL = 0.3 - 0.01im, 0.5 - 0.02im, -0.2 + 0.005im

    @testset "Heating after the passivity fallback" begin
        a, b = 0.5 + 0.125im, 0.25 + 0.125im
        out = stack_out([a, b], [0., 0.]; heat0d=true)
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
    out = stack_out([0.3 - 0.01im, 0.1 + 0.01im], [-0.2, 0.]; heat0d=true)
    out.prf[1, :] .= [0.01, -0.01]
    @test_throws DomainError stack!(out, ["solid", "fluid"])
end

@testset "Heat in a loaded stack with a 0D layer" begin
    for load in (-0.2 + 0.005im, -0.2 + 0.1im)
        out = stack_out([0.3 - 0.01im, 0.5 - 0.02im, 0.1 - 0.005im], [load, 0, 0]; heat0d=true)
        out.prf[1, :] .= -imag.(out.kT[1, :])
        k = stack!(out, ["solid", "fluid", "mush"])
        @test sum(out.prf) ≈ -imag(k[1]) rtol=1e-12
        @test out.prf[1, 1] ≈ 2 * out.prf[1, 3] rtol=1e-12
    end
    for (σ, k) in ((0., 0.2 + 0im), (1e-5, 0.2 + 0.01im))
        out = stack_out([k], [0.]; heat0d=true)
        total = [k]
        Obliqua.passivity_clamp!(total, [σ], 1, out)
        @test iszero(imag(total[1]))
        @test all(iszero, out.prf) && all(iszero, out.mμ)
    end
end
