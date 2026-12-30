const TIER = :unit

using Test
using Obliqua

# Tests of the rational approximation used by the frequency tables (src/rational.jl): recovery of rational functions
# with known poles and residues (the form of a damped resonance), accuracy between the samples, the one-sample limit,
# exactness at the support points, and the argument checks.

const RA = Obliqua.rational

# two damped resonances above the real axis (time factor exp(+iσt)) plus a constant: a type (2, 2) rational function
const P1 = 2.0e-3 + 1.0e-4im
const P2 = 5.0e-4 + 3.0e-5im
const R1 = 3.0e-5
const R2 = 1.0e-6
rat2(σ) = R1 / (σ - P1) + R2 / (σ - P2) + 1.0

@testset "rational" begin

    @testset "exact rational function: values, poles, residues" begin
        σ = collect(range(1e-4, 4e-3; length = 40))
        r = RA.aaa(σ, rat2.(σ))
        # a type (2, 2) function needs three support points; the greedy step stops there
        @test length(r.z) == 3
        # between the samples (and outside the sampled range) the fit is the function itself
        σt = collect(range(5e-5, 5e-3; length = 501))
        @test maximum(abs(r(s) - rat2(s)) / abs(rat2(s)) for s in σt) < 1e-10
        ps, rs = RA.poles_residues(r)
        @test length(ps) == 2
        i1 = argmin(abs.(ps .- P1)); i2 = argmin(abs.(ps .- P2))
        @test abs(ps[i1] - P1) / abs(P1) < 1e-10
        @test abs(ps[i2] - P2) / abs(P2) < 1e-10
        @test abs(rs[i1] - R1) / R1 < 1e-8
        @test abs(rs[i2] - R2) / R2 < 1e-8
        # both poles above the real axis, as for a passive response
        @test all(imag.(ps) .> 0)
        # a polynomial of the same samples would not do this: linear interpolation between the two samples around the
        # narrow peak at 5e-4 misses its top by far more than the fit's error
        i = argmin(abs.(σ .- 5e-4))
        lin = 0.5 * (rat2(σ[i]) + rat2(σ[i+1]))
        @test abs(lin - rat2(0.5 * (σ[i] + σ[i+1]))) / abs(rat2(0.5 * (σ[i] + σ[i+1]))) > 1e-3
    end

    @testset "support points, one sample, scale" begin
        σ = collect(range(1e-4, 4e-3; length = 40))
        F = rat2.(σ)
        r = RA.aaa(σ, F)
        # exact at the support points (barycentric form)
        for (z, f) in zip(r.z, r.f)
            @test r(z * r.scale) == f
        end
        # one sample: the constant through it, no poles
        r1 = RA.aaa([2e-3], [0.5 - 0.1im])
        @test r1(1e-3) == 0.5 - 0.1im && r1(1.0) == 0.5 - 0.1im
        @test isempty(RA.poles_residues(r1)[1])
        # the fit does not depend on the units of σ: the same data in rad/day give the same values
        rd = RA.aaa(σ .* 86400, F)
        @test maximum(abs(rd(s * 86400) - r(s)) for s in σ[1:7:end]) < 1e-12
        # a fit of noise-free data at a loose tolerance uses fewer support points, at a larger error
        rl = RA.aaa(σ, F; tol = 1e-3)
        @test length(rl.z) <= length(r.z)
        @test maximum(abs(rl(s) - rat2(s)) for s in σ) <= 1e-3 * maximum(abs, F) * (1 + 1e-12)
    end

    @testset "argument checks" begin
        @test_throws DimensionMismatch RA.aaa([1.0, 2.0], [1.0im])
        @test_throws ArgumentError RA.aaa(Float64[], ComplexF64[])
        @test_throws ArgumentError RA.aaa([1.0, 1.0], [1.0, 2.0])
        @test_throws ArgumentError RA.aaa([0.0], [1.0])
    end
end
