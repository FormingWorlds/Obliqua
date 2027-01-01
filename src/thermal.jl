# Stellar heating of a gas column on an eccentric orbit at zero obliquity (included in module Obliqua): the lines (m, s)
# of the thermal forcing as the `heating` of Veitchii's face_solve, and the power and torque of a line.


"""
    gauss_legendre01(nμ) -> (μ, w)

Gauss-Legendre nodes and weights on [0, 1] (Golub-Welsch: the eigenvalues of the Jacobi matrix of the Legendre
polynomials are the nodes, the squared first components of its eigenvectors the weights).
"""
function gauss_legendre01(nμ::Int)
    check_arg(nμ >= 1, "gauss_legendre01: need nμ >= 1, got $nμ")
    β = [k / sqrt(4k^2 - 1) for k in 1:nμ-1]
    F = eigen(SymTridiagonal(zeros(nμ), β))
    return (F.values .+ 1) ./ 2, F.vectors[1, :] .^ 2
end


"""
    legendre_heating(f, l; nμ=64) -> Function

Degree-l Legendre coefficient of a heating that vanishes on the night side, x -> f_l(x) = (2l+1)/2 ∫_0^1 f(x, μ0)
P_l(μ0) dμ0, so that f = Σ_l f_l P_l(cos ψ) with μ0 = cos ψ the cosine of the stellar zenith angle. f(x, μ0) is the
heating on the day side (μ0 > 0); Gauss-Legendre with nμ nodes on [0, 1], exact for f polynomial in μ0 up to degree
2nμ - 1 - l.
"""
function legendre_heating(f, l::Int; nμ::Int = 64)
    check_arg(l >= 0, "legendre_heating: need l >= 0, got $l")
    μ, w = gauss_legendre01(nμ)
    c = (2l + 1) / 2 .* w .* Plm.(l, 0, μ)
    return x -> sum(c[k] * f(x, μ[k]) for k in eachindex(μ))
end


"""
    flux_hansen(e, m, s) -> Float64

Hansen coefficient X_s^{-2,m}(e) of the stellar flux, (a/d)^2 e^{imν} = Σ_s X_s^{-2,m} e^{isM}: `Hansen.get_hansen`
of the degree-1 tide, whose exponent -(n+1) is -2. The flux carries -2 at every degree, the potential -(n+1).
"""
flux_hansen(e::Real, m::Int, s::Int) = only(Hansen.get_hansen(e, 1, m, s, s)[2])


"""
    thermal_line(m, s, e, degrees; J_a=nothing, Q_a=nothing, nμ=64) -> Dict{Int,NamedTuple}

Thermal forcing of the line (m, s), at σ = m Ω - s n_orb, by a star at zero obliquity on an orbit of eccentricity e,
per degree l of `degrees`, as the `heating` of `face_solve`: J = x -> w J_l(x) [W kg^-1] and Q_s = w Q_l [W m^-2].

- J_l and Q_l are the Legendre coefficients (`legendre_heating`) of J_a(x, μ0), the heating at x = ln(p_s/p) for the
  flux at the distance a and the zenith angle arccos μ0, and of Q_a(μ0), the flux absorbed at the ground. At fixed
  T(p) both are linear in the incident flux, so the distance enters through (a/d)^2 alone.
- w = `forcing_amplitude`(l, m, s, `flux_hansen`(e, m, s)): the angular factor and symmetry weight of the potential
  of the same mode, with the Hansen exponent of the flux. The potential of the line (degree n, X_s^{-(n+1),m}) and its
  heating are then amplitudes of the same harmonic and can be solved together.
- Degrees with l + m odd (no heating at zero obliquity) and lines of weight zero (m = 0, s < 0, folded into s > 0 as
  for the potential) are left out. m = 0, s = 0 is the time-mean heating, a static line. Degree 0, the breathing of
  the m = 0 lines of an eccentric orbit, has no chain (degrees >= 1) and is refused.
"""
function thermal_line(m::Int, s::Int, e::Real, degrees; J_a = nothing, Q_a = nothing, nμ::Int = 64)
    check_arg(J_a !== nothing || Q_a !== nothing, "thermal_line: give the heating J_a and/or the ground flux Q_a")
    check_arg(m >= 0, "thermal_line: need m >= 0, got $m")
    check_arg(all(l -> l >= max(m, 1), degrees), "thermal_line: degrees $(collect(degrees)) must be >= max(m, 1)")
    X = flux_hansen(e, m, s)
    out = Dict{Int,NamedTuple}()
    for l in degrees
        w = forcing_amplitude(l, m, s, X)
        (isodd(l + m) || iszero(w)) && continue
        J = J_a === nothing ? nothing : (Jl = legendre_heating(J_a, l; nμ = nμ); x -> w * Jl(x))
        Q = Q_a === nothing ? 0.0 : w * legendre_heating((x, μ) -> Q_a(μ), l; nμ = nμ)(0.0)
        out[l] = (J = J, Q_s = Q)
    end
    return out
end


"""
    line_power(n, σ, R, U, Φ) -> Float64

Work [W] of the degree-n tidal potential of amplitude U [m^2 s^-2] at the radius R [m], at forcing frequency σ
[rad s^-1], on a body whose induced potential at R is Φ [m^2 s^-2]: (2n+1) R σ / (8πG) (-Im[conj(U) Φ]). With Φ = k U
it is `mode_power`. Under heating Φ = k U + Φ_J holds the thermal response too; the power is then the work of the
potential alone, which with the work of the heating balances the dissipation and the energy leaving the top.
"""
line_power(n::Integer, σ::Real, R::Real, U::Number, Φ::Number) = (2n + 1) * R * σ / (8π * G) * (-imag(conj(U) * Φ))


"""
    line_torque(n, m, R, U, Φ) -> Float64

Axial torque [N m] on the planet of the degree-n, order-m tidal potential U acting on the induced potential Φ at R (as
`line_power`): (2n+1) R m / (8πG) Im[conj(U) Φ] = -(m/σ) `line_power`. With Φ = k U and n = m = 2 it is the spin torque
of PROTEUS's planar model, -(3/2) G M^2 R^5 / a^6 X^2 (-Im k), which brakes a dissipative planet spinning faster than
the pattern (σ > 0). With Φ = k U + Φ_J the thermal part m Im[conj(U) Φ_J] is included; it need not have the sign of σ.
"""
line_torque(n::Integer, m::Integer, R::Real, U::Number, Φ::Number) = (2n + 1) * R * m / (8π * G) * imag(conj(U) * Φ)


"""
    thermal_modes(resp, nmk, σ_range, ecc, heat; rot) -> Vector{ComplexF64}

Potential Φ_J [m^2 s^-2] of degree n at the ground for every mode (n, m, s) of the spectrum at σ = m Ω - s n_orb
[rad s^-1], from the stellar heating `heat` (J_a, Q_a of `gas_setup`) of the line (m, s) (`thermal_line` on the
degrees of the chain). `resp(n, σ; m, g, heating)` is the Veitchii response (`veitchii_response`), with rotation
(`rot`) the chain of order m with the spin times g. A mode at σ < 0 is the mirror of |σ|: Φ_J(σ; Ω) =
conj Φ_J(-σ; -Ω) for a real heating (g = -1; m = 0 is even in Ω). Static modes, l + m odd (no heating at zero
obliquity) and lines of weight zero give zero.
"""
function thermal_modes(resp, nmk, σ_range, ecc::Real, heat; rot::Bool)
    Φ = zeros(ComplexF64, length(σ_range))
    for i in eachindex(σ_range)
        n, m, s = nmk[i]
        σ = σ_range[i]
        (abs(σ) < STATIC_SIGMA || isodd(n + m) || iszero(mode_weight(m, s))) && continue
        line(degrees) = thermal_line(m, s, ecc, degrees; J_a = heat.J_a, Q_a = heat.Q_a)
        g = rot && m != 0 && σ < 0 ? -1 : 1
        r = rot ? resp(n, abs(σ); m = m, g = g, heating = line) : resp(n, abs(σ); heating = line)
        Φ[i] = σ > 0 ? r : conj(r)
    end
    return Φ
end


"""
    thermal_love(Φ, nmk, X_hansen, R, S_mass, sma) -> Vector{ComplexF64}

Thermal Love number k_J = Φ_J / U of every mode: the potential of the thermal tide at the ground radius R [m] over the
tidal potential U of the same mode (`potential_amplitude`, the Hansen coefficients of the potential `X_hansen`, the
perturber mass S_mass [kg] at the semi-major axis sma [m]). The torque and the orbital power of a mode are then those
of k + k_J in the formulas of the Love number (`line_torque`, `line_power`); the heating of the interior is not.
"""
function thermal_love(Φ::AbstractVector, nmk, X_hansen, R::Real, S_mass::Real, sma::Real)
    kJ = zeros(ComplexF64, length(Φ))
    for i in eachindex(Φ)
        iszero(Φ[i]) && continue
        n, m, s = nmk[i]
        kJ[i] = Φ[i] / potential_amplitude(n, m, s, X_hansen[i], R, S_mass, sma)
    end
    return kJ
end
