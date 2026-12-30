const TIER = :unit

# Tests of the tidal spectrum (src/spectrum.jl): symmetry factors, forcing amplitudes, Hansen symmetry of the m = 0
# modes that the folding relies on, and the classical eccentricity-tide heating of a synchronous body.

using Test
using Obliqua
using Obliqua.constants: G
using AssociatedLegendrePolynomials: Plm

# spectrum options as read_config returns them (only the fields build_spectrum uses)
spec_cfg(; spectrum="adaptive", n=[2], m=[0, 1, 2], tail=1e-12) =
    (spectrum=spectrum, n=n, m=m, s_min=nothing, s_max=nothing, hansen_tail_tol=tail, N_σ=nothing,
     p_min=nothing, p_max=nothing)

# total tidal power of a spectrum for a response with -Im k = q sign(σ) (constant phase lag); with `weight` the
# amplitudes are rebuilt with that symmetry factor instead of Obliqua's
function total_power(nmk, σs, X, q, R, M, a; weight=nothing)
    P = 0.0
    for (i, (n, m, s)) in enumerate(nmk)
        U = weight === nothing ? Obliqua.potential_amplitude(n, m, s, X[i], R, M, a) :
            (G*M/a) * (R/a)^n * weight(m, s) * sqrt(4π * factorial(n-m) / ((2n+1) * factorial(n+m))) *
            Plm(n, m, 0.0) * X[i]
        P += Obliqua.mode_power(n, σs[i], q * sign(σs[i]), abs2(U), R)
    end
    return P
end

@testset "spectrum" begin

    @testset "symmetry factors" begin
        # m = 0: s = 0 once, s < 0 folded into s > 0 (weight 0), s > 0 doubled; m != 0 always doubled
        @test Obliqua.mode_weight(0, 0) == 1.0
        @test Obliqua.mode_weight(0, -3) == 0.0
        @test Obliqua.mode_weight(0, 2) == 2.0
        @test Obliqua.mode_weight(2, -1) == 2.0
        @test Obliqua.mode_weight(-2, 0) == 2.0   # only |m| matters
    end

    @testset "forcing amplitudes" begin
        X = 0.37
        # P_2^2(0) = 3, P_2^0(0) = -1/2: closed forms of weight x normalisation x P_nm(0) x X
        @test Obliqua.forcing_amplitude(2, 2, 1, X) ≈ 2 * sqrt(4π / (5 * 24)) * 3 * X rtol=1e-14
        @test Obliqua.forcing_amplitude(2, 0, 1, X) ≈ -sqrt(4π / 5) * X rtol=1e-14
        # a folded mode carries no amplitude; the odd degree-2 order vanishes on the equator
        @test Obliqua.forcing_amplitude(2, 0, -1, X) == 0.0
        @test abs(Obliqua.forcing_amplitude(2, 1, 1, X)) < 1e-16
        # the potential amplitude scales as (R / a)^n
        U1 = Obliqua.potential_amplitude(2, 2, 1, X, 1.0, 1.0, 10.0)
        U2 = Obliqua.potential_amplitude(2, 2, 1, X, 2.0, 1.0, 10.0)
        @test U2 / U1 ≈ 4.0 rtol=1e-14
        # zero frequency gives no power
        @test Obliqua.mode_power(2, 0.0, 1.0, 1.0, 1.0) == 0.0
    end

    @testset "Hansen symmetry of m = 0 (folding)" begin
        # X_{-s}^{-3,0}(e) = X_s^{-3,0}(e): the s and -s terms of an m = 0 tide have equal amplitude
        s, X = Obliqua.Hansen.get_hansen(0.3, 2, 0, -5, 5)
        @test s == collect(-5:5)
        @test X[1:5] ≈ reverse(X[7:11]) rtol=1e-10
        # m = 2 has no such symmetry (X_{-1}^{-3,2} ≪ X_1^{-3,2} at small e), so it cannot be folded
        _, X2 = Obliqua.Hansen.get_hansen(0.3, 2, 2, -1, 1)
        @test abs(X2[1]) < 0.1 * abs(X2[3])
    end

    @testset "eccentricity tide of a synchronous body (reference)" begin
        # constant lag -Im k2 = q; synchronous spin; heating (21/2) q G M^2 R^5 n e^2 / a^6 at small e
        # (Peale & Cassen 1978; per mode: 9.1875 (m=2, s=3) + 0.1875 (m=2, s=1) + 1.125 (m=0, s=1) = 10.5)
        q, R, M, a, e = 0.01, 6.4e6, 2e30, 1.5e10, 1e-3
        n_orb = sqrt(G * M / a^3)
        ref = 21 / 2 * q * G * M^2 * R^5 * n_orb * e^2 / a^6

        nmk, σs, X, Nσ = Obliqua.build_spectrum(spec_cfg(), n_orb, n_orb, e)
        @test Nσ == length(nmk) == length(σs) == length(X)
        P = total_power(nmk, σs, X, q, R, M, a)
        @test P ≈ ref rtol=1e-4      # O(e^2) corrections ~1e-6 at e = 1e-3

        # guard: without folding (m = 0 weight 1) the m = 0 power drops 4x and the total by ~8 %
        unfolded(m, s) = m == 0 ? 1.0 : 2.0
        P_bad = total_power(nmk, σs, X, q, R, M, a; weight=unfolded)
        @test abs(P_bad / ref - 1) > 0.05
        @test P_bad / ref ≈ (9.1875 + 0.1875 + 1.125 / 4) / 10.5 rtol=1e-3

        # circular orbit: only (2, 2, 2) remains, at zero frequency, so no heating
        nmk0, σs0, X0, _ = Obliqua.build_spectrum(spec_cfg(), n_orb, n_orb, 0.0)
        @test total_power(nmk0, σs0, X0, q, R, M, a) ≈ 0.0 atol=1e-12 * ref
    end

    @testset "legacy spectrum" begin
        nmk, σs, X, Nσ = Obliqua.build_spectrum(spec_cfg(spectrum="legacy"), 2e-7, 2e-7, 0.1)
        @test nmk == [(2, 0, 1), (2, 2, 1), (2, 2, 3)]
        @test σs == fill(2e-7, 3)
        @test Nσ == 3
        # Hansen coefficients X_1^{-3,0}, X_1^{-3,2} and X_3^{-3,2} at e = 0.1, from their integral over the orbit
        @test all(isapprox.(X, [0.15170813, -0.04993763, 0.34235062]; rtol=1e-6))
    end
end
