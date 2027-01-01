const TIER = :unit

# Tests of the stellar heating lines (src/thermal.jl): Legendre coefficients of the day-side heating, the weights per
# degree, the heating field rebuilt from its lines on a circular and an eccentric orbit, the flux Hansen coefficients,
# and the power and torque of a line.

using Test
using Obliqua
using AssociatedLegendrePolynomials: Plm

# Legendre polynomial by its three-term recurrence
function legendre(l, x)
    l == 0 && return one(x)
    p0, p1 = one(x), x
    for k in 1:l-1
        p0, p1 = p1, ((2k + 1) * x * p1 - k * p0) / (k + 1)
    end
    return p1
end

# X_s^{-2,m}(e) by quadrature over the true anomaly v: (a/d)^2 dM = dv / sqrt(1 - e^2), so no Kepler solve and no FFT
function hansen_v(m, s, e; N = 4096)
    acc = 0.0im
    for j in 0:N-1
        v = 2π * j / N
        E = 2atan(sqrt(1 - e) * sin(v / 2), sqrt(1 + e) * cos(v / 2))
        acc += cis(m * v - s * (E - e * sin(E)))
    end
    return real(acc) / (N * sqrt(1 - e^2))
end

# true anomaly and d/a at mean anomaly M (Newton on Kepler's equation)
function orbit_at(M, e)
    E = M + e * sin(M)
    for _ in 1:50
        E -= (E - e * sin(E) - M) / (1 - e * cos(E))
    end
    return 2atan(sqrt(1 + e) * sin(E / 2), sqrt(1 - e) * cos(E / 2)), 1 - e * cos(E)
end

# orthonormal Y_lm without the longitude factor
ylm(l, m, θ) = sqrt((2l + 1) / (4π) * factorial(l - m) / factorial(l + m)) * Plm(l, m, cos(θ))

# heating of the lines (m, s) => thermal_line at colatitude θ, longitude λ and time t, for mean motion 1 and spin Ω:
# Re Σ J Y_lm e^{i(σt + mλ)} with σ = mΩ - s
function line_field(lines, θ, λ, t, Ω)
    f = 0.0
    for ((m, s), line) in lines, (l, h) in line
        f += real(h.J(0.0) * ylm(l, m, θ) * cis((m * Ω - s) * t + m * λ))
    end
    return f
end

@testset "thermal" begin

    @testset "Legendre coefficients of the day-side heating" begin
        # J_a = μ0: 1/4, 1/2, then (2l+1)/2 ∫_0^1 μ P_l (exact values), zero at odd l >= 3. An integral over [-1, 1]
        # would give zero at every l but 1; a missing (2l+1)/2 would give 1/2, 1/3, 1/8, ...
        Jmu = [1/4, 1/2, 5/16, 0, -3/32, 0, 13/256, 0, -17/512, 0, 49/2048, 0, -75/4096]
        for l in 0:12
            @test isapprox(Obliqua.legendre_heating((x, μ) -> μ, l)(0.0), Jmu[l+1]; atol = 1e-14)   # rounding 3e-15
        end
        # J_a = μ0^2 has odd degrees above 1 (the night side cuts it off): 1/6, 3/8, 1/3, 7/48
        for (l, v) in zip(0:3, (1/6, 3/8, 1/3, 7/48))
            @test Obliqua.legendre_heating((x, μ) -> μ^2, l)(0.0) ≈ v rtol = 1e-14
        end
        @test Obliqua.legendre_heating((x, μ) -> exp(-x) * μ, 2)(1.5) ≈ exp(-1.5) * 5/16 rtol = 1e-14
        # Gauss nodes on [0, 1]: ∫_0^1 μ^k = 1/(k+1) exactly up to k = 2nμ - 1, not beyond
        μ, w = Obliqua.gauss_legendre01(8)
        @test all(k -> isapprox(sum(w .* μ .^ k), 1 / (k + 1); rtol = 1e-14), 0:15)
        @test !isapprox(sum(w .* μ .^ 16), 1 / 17; rtol = 1e-14)
    end

    @testset "weights per degree" begin
        # m = 2 and m = 4 lines of a circular orbit, J_a = μ0, relative to their lowest degree: values from exact J_l
        # and scipy's P_l^m on orthonormal harmonics (the l = 4 one is √3/12)
        line2 = Obliqua.thermal_line(2, 2, 0.0, 2:12; J_a = (x, μ) -> μ)
        @test sort(collect(keys(line2))) == [2, 4, 6, 8, 10, 12]                       # l + m odd: no heating
        ref2 = Dict(4 => 0.14433756729740646, 6 => 0.05269819360637517, 8 => 0.026094510187280054,
                    10 => 0.015151683014423883, 12 => 0.009715488000635741)
        for (l, r) in ref2
            @test line2[l].J(0.0) / line2[2].J(0.0) ≈ r rtol = 1e-12
        end
        line4 = Obliqua.thermal_line(4, 4, 0.0, 4:12; J_a = (x, μ) -> μ)
        ref4 = Dict(6 => 0.3023346655611956, 8 => 0.14333329548206863, 10 => 0.0817459230485447,
                    12 => 0.05193146777670329)
        for (l, r) in ref4
            @test line4[l].J(0.0) / line4[4].J(0.0) ≈ r rtol = 1e-12
        end
        # absolute: 5/16 of the subsolar heating times the angular factor of the potential of the same mode
        @test line2[2].J(0.0) ≈ 5/16 * Obliqua.forcing_amplitude(2, 2, 2, 1.0) rtol = 1e-14
        # the ground flux takes the same weights; J_a and Q_a may be given alone
        g = Obliqua.thermal_line(2, 2, 0.0, [2, 4]; Q_a = μ -> 30μ)
        @test g[2].J === nothing
        @test g[4].Q_s / g[2].Q_s ≈ ref2[4] rtol = 1e-12
        @test g[2].Q_s ≈ 30 * 5/16 * Obliqua.forcing_amplitude(2, 2, 2, 1.0) rtol = 1e-14
        # m = 0: s < 0 is folded into s > 0 (no line), s > 0 counts twice, s = 0 once
        @test isempty(Obliqua.thermal_line(0, -1, 0.2, [2]; J_a = (x, μ) -> μ))
        J0(s) = Obliqua.thermal_line(0, s, 0.2, [2]; J_a = (x, μ) -> μ)[2].J(0.0)
        @test J0(1) / J0(0) ≈ 2 * Obliqua.flux_hansen(0.2, 0, 1) / Obliqua.flux_hansen(0.2, 0, 0) rtol = 1e-12
    end

    @testset "field of a circular orbit rebuilt from its lines" begin
        # the lines summed over m and l equal Σ_l J_l P_l(cos ψ) truncated at the same degree at every point (addition
        # theorem): this checks the factor 2 of m > 0, the normalisation and the phase. J_a is not linear in μ0, so odd
        # l and odd m enter. Degree 0 has no chain and is added from the Legendre series.
        Ja(x, μ) = μ + 0.7μ^2 + 0.2μ^5
        L = 8
        Jl = [Obliqua.legendre_heating(Ja, l)(0.0) for l in 0:L]
        lines = Dict((m, m) => Obliqua.thermal_line(m, m, 0.0, max(m, 1):L; J_a = Ja) for m in 0:L)
        err = 0.0; big = 0.0
        for θ in range(0.05, π - 0.05, length = 13), λ in range(0, 2π, length = 17)[1:end-1]
            ref = sum(Jl[l+1] * legendre(l, sin(θ) * cos(λ)) for l in 1:L)
            err = max(err, abs(line_field(lines, θ, λ, 0.0, 1.0) - ref)); big = max(big, abs(ref))
        end
        @test err < 1e-13 * big
        @test sort(collect(keys(lines[(3, 3)]))) == [3, 5, 7]                         # odd m from the μ0^2 term
    end

    @testset "eccentric orbit: lines against the time series of the flux" begin
        # at a fixed point the heating is (a/d)^2 Σ_l J_l P_l(cos ψ(t)), with the star at longitude ν(t) - Ωt; the
        # lines must give it with σ = mΩ - s n. With the potential's X_s^{-3,m} the coefficients differ by 4 to 55 %
        # at e = 0.2.
        e = 0.2; Ω = 3.0; L = 4; θ, λ = 1.1, 0.4
        Ja(x, μ) = μ + 0.3μ^2
        Jl = [Obliqua.legendre_heating(Ja, l)(0.0) for l in 0:L]
        lines = Dict((m, s) => Obliqua.thermal_line(m, s, e, max(m, 1):L; J_a = Ja) for m in 0:L for s in m-24:m+24)
        err = 0.0; big = 0.0
        for t in range(0, 2π, length = 23)
            ν, d = orbit_at(t, e)
            ref = sum(Jl[l+1] * legendre(l, sin(θ) * cos(λ - (ν - Ω * t))) for l in 1:L) / d^2
            err = max(err, abs(line_field(lines, θ, λ, t, Ω) - ref)); big = max(big, abs(ref))
        end
        @test err < 1e-12 * big
    end

    @testset "flux Hansen coefficients" begin
        # against a quadrature over the true anomaly (independent of the FFT over the mean anomaly), and the limits
        # X_s^{-2,m}(0) = δ_sm and X_0^{-2,0} = (1 - e^2)^(-1/2), the orbit-mean flux factor of the background
        for e in (0.1, 0.3, 0.6), m in 0:3, s in -2:6
            @test isapprox(Obliqua.flux_hansen(e, m, s), hansen_v(m, s, e); atol = 1e-13)
        end
        @test all(isapprox(Obliqua.flux_hansen(0.0, m, s), Float64(s == m); atol = 1e-14) for m in 0:3, s in -2:6)
        for e in (0.0167, 0.3, 0.6)
            @test Obliqua.flux_hansen(e, 0, 0) ≈ (1 - e^2)^-0.5 rtol = 1e-13
        end
    end

    @testset "power and torque of a line" begin
        # without heating, Phi = k U: the power is mode_power and the torque PROTEUS's spin torque of the planar model,
        # C dΩ/dt = -(3/2) G M^2 R^5 / a^6 X^2 (-Im k) for n = m = 2 (orbit.py), braking for σ > 0
        G = Obliqua.constants.G
        R, M, a, X, k, σ = 6.4e6, 2e30, 1.5e11, 0.86, 0.3 - 0.02im, 1.4e-4
        U = Obliqua.potential_amplitude(2, 2, 2, X, R, M, a)
        @test Obliqua.line_power(2, σ, R, U, k * U) ≈ Obliqua.mode_power(2, σ, -imag(k), abs2(U), R) rtol = 1e-14
        T = Obliqua.line_torque(2, 2, R, U, k * U)
        @test T ≈ -1.5 * G * M^2 * R^5 / a^6 * X^2 * (-imag(k)) rtol = 1e-12
        @test T < 0
        # T = -(m/σ) P for any induced potential, the thermal part included
        Φ = k * U + (0.1 + 0.4im) * abs(U)
        @test Obliqua.line_torque(2, 2, R, U, Φ) ≈ -(2 / σ) * Obliqua.line_power(2, σ, R, U, Φ) rtol = 1e-14
    end

    @testset "modes of the spectrum and the thermal Love number" begin
        # a recording response: Φ_J = (the degree-n heating at x = 1) x (1 + 0.1i) x (1 + 0.01 g), which shows the
        # frequency, the spin sign g and the heating (its degrees and weight) passed to it
        calls = Any[]
        function resp(n, σ; m = -1, g = 1, heating)
            h = heating(m < 0 ? [n] : [l for l in max(m, 1):8 if iseven(l - n)])
            push!(calls, (n = n, σ = σ, m = m, g = g, degrees = sort(collect(keys(h)))))
            return haskey(h, n) ? h[n].J(1.0) * (1 + 0.1im) * (1 + 0.01g) : 0.0im
        end
        J_a(x, μ) = exp(-x) * μ * (1 + μ)
        heat = (J_a = J_a, Q_a = nothing)
        e = 0.3; Ω = 3e-5; n_orb = 2e-5
        nmk = [(2, 2, 2), (2, 2, 4), (2, 0, 1), (2, 0, -1), (2, 0, 0), (3, 2, 2), (2, 2, 7)]
        σs = [m * Ω - s * n_orb for (_, m, s) in nmk]
        σs[end] = 0.0                                                # a static line (synchronous)
        Φ = Obliqua.thermal_modes(resp, nmk, σs, e, heat; rot = true)
        # the line (m, s) of thermal_line with the flux Hansen coefficient X^{-2,m}_s (not the potential's X^{-3,m}_s)
        J2 = Obliqua.legendre_heating(J_a, 2)(1.0)
        line(m, s) = Obliqua.forcing_amplitude(2, m, s, Obliqua.flux_hansen(e, m, s)) * J2
        @test Φ[1] ≈ line(2, 2) * (1 + 0.1im) * 1.01 rtol = 1e-14
        @test Φ[3] ≈ conj(line(0, 1) * (1 + 0.1im) * 1.01) rtol = 1e-14       # σ = -n_orb, m = 0: g = 1
        X2, X3 = Obliqua.flux_hansen(e, 2, 2), only(Obliqua.Hansen.get_hansen(e, 2, 2, 2, 2)[2])
        @test abs(X2 / X3 - 1) > 0.05                                 # the two coefficients differ at e = 0.3
        # m Ω < s n_orb (σ < 0): solved at |σ| with the spin reversed and conjugated; m = 0 keeps g = 1
        @test σs[1] > 0 && σs[2] < 0
        @test Φ[2] ≈ conj(line(2, 4) * (1 + 0.1im) * 0.99) rtol = 1e-14
        c2 = only(filter(c -> c.m == 2 && c.σ == abs(σs[2]), calls)); @test c2.g == -1
        # no call and zero for a line of weight zero (m = 0, s < 0), a static mode and l + m odd
        @test Φ[4] == 0 && Φ[5] == 0 && Φ[6] == 0 && Φ[7] == 0
        @test length(calls) == 3
        # the chain's heated degrees: l + m even only
        @test all(c -> all(l -> iseven(l + c.m), c.degrees), calls)
        # k_J = Φ_J / U of the same mode: twice the perturber mass halves it, and U carries the potential's Hansen
        R, M, a = 6.4e6, 2e30, 1.5e11
        X = [only(Obliqua.Hansen.get_hansen(e, n, m, s, s)[2]) for (n, m, s) in nmk]
        kJ = Obliqua.thermal_love(Φ, nmk, X, R, M, a)
        @test kJ[1] == Φ[1] / Obliqua.potential_amplitude(2, 2, 2, X[1], R, M, a)
        @test Obliqua.thermal_love(Φ, nmk, X, R, 2M, a) ≈ kJ ./ 2 rtol = 1e-14
        @test kJ[4] == 0
    end

    @testset "argument checks" begin
        @test_throws ArgumentError Obliqua.thermal_line(2, 2, 0.0, [2])                 # no heating given
        @test_throws ArgumentError Obliqua.thermal_line(0, 1, 0.1, [0, 2]; J_a = (x, μ) -> μ)  # degree 0
        @test_throws ArgumentError Obliqua.thermal_line(2, 2, 0.0, [1, 2]; J_a = (x, μ) -> μ)  # l < m
        @test_throws ArgumentError Obliqua.legendre_heating((x, μ) -> μ, -1)
        @test_throws ArgumentError Obliqua.gauss_legendre01(0)
    end
end
