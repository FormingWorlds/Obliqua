# Tidal spectrum (included in module Obliqua): the modes (n, m, s) of the tidal potential of an eccentric orbit, their
# forcing frequencies and Hansen coefficients, and the factors that turn a Love number into tidal power.
#
# The potential of degree n is a sum over orders m >= 0 and Fourier indices s of the mean anomaly. Only m >= 0 is kept:
# the -m term is the complex conjugate of the m term (the potential is real), so every m > 0 term counts twice. For
# m = 0 the terms s and -s are conjugates for a body whose response obeys k(-σ) = conj k(σ) (no rotation), so s < 0 is
# folded into s > 0 with weight 2 and s = 0 counts once (`mode_weight`).


"""
    mode_weight(m, s) -> Float64

Symmetry factor of mode (m, s): 1 for m = 0, s = 0; 0 for m = 0, s < 0 (folded into s > 0); 2 otherwise.
"""
function mode_weight(m::Integer, s::Integer)
    a = (abs(m) == 0 && s == 0) ? 1.0 : 0.0
    b = (abs(m) == 0 && s < 0)  ? 1.0 : 0.0
    return (2. - a) * (1. - b)
end


"""
    forcing_amplitude(n, m, s, X) -> Float64

Amplitude of mode (n, m, s) without the factor (G M / a) (R / a)^n: weight x Y_nm normalisation x P_nm(0) x X, with
X the Hansen coefficient X_s^{-(n+1), m}(e).
"""
forcing_amplitude(n::Integer, m::Integer, s::Integer, X::Real) =
    mode_weight(m, s) * sqrt(4π * factorial(n-m) / ((2*n+1) * factorial(n+m))) * Plm(n, m, 0.) * X


"""
    potential_amplitude(n, m, s, X, R, S_mass, sma) -> Float64

Tidal potential amplitude U [m^2 s^-2] of mode (n, m, s) at the surface R of a body orbiting a mass S_mass [kg] at
semi-major axis sma [m].
"""
potential_amplitude(n::Integer, m::Integer, s::Integer, X::Real, R::Real, S_mass::Real, sma::Real) =
    Float64.( (G*S_mass/sma) * (R/sma)^n * forcing_amplitude(n, m, s, X) )


"""
    mode_power(n, σ, imk, U2, R) -> Float64

Tidal power [W] of a degree-n mode at forcing frequency σ [rad s^-1], with imk = -Im k_n and U2 = |U|^2.
"""
function mode_power(n::Integer, σ::Real, imk::Real, U2::Real, R::Real)
    prefactor = Float64.( (2*n+1) * R * σ / (8π*G) )
    return prefactor * imk * U2
end


"""
    build_spectrum(c, omega, axial, ecc) -> (nmk, σ_range, X_hansen, N_σ)

Tidal modes (n, m, s), forcing frequencies σ = m Ω - s n_orb and Hansen coefficients (S3):
- "adaptive": the Hansen mode range of each (n, m), optionally cut by s_min / s_max;
- "full": N_sigma log-spaced periods for the first (n, m), labelled s = 1 (plotting);
- "legacy": the three LovePy modes, all at the orbital frequency.
"""
function build_spectrum(c, omega, axial, ecc)
    nm  = [(n_i, m_i) for n_i in c.n, m_i in c.m if n_i >= m_i]
    nmk = Vector{Tuple{Int,Int,Int}}()
    σ_range  = Vector{Float64}()
    X_hansen = Vector{Float64}()
    N_σ = c.N_σ

    if c.spectrum == "adaptive"
        for (n_i, m_i) in nm
            # mode range holding all but hansen_tail_tol of the spectral weight, valid for any e < 1
            s_auto, X_auto = Hansen.hansen_modes(ecc, n_i, m_i; tail_tol=c.hansen_tail_tol)

            # a configured s_min / s_max replaces the automatic end; warn if it cuts into the range
            s_min_i = c.s_min === nothing ? s_auto[1] : Int(c.s_min)
            s_max_i = c.s_max === nothing ? s_auto[end] : Int(c.s_max)
            s_min_i > s_auto[1] &&
                @warn "Provided s_min=$s_min_i is larger than estimated s_min=$(s_auto[1]) for eccentricity $(round(ecc, digits=2))."
            s_max_i < s_auto[end] &&
                @warn "Provided s_max=$s_max_i is smaller than estimated s_max=$(s_auto[end]) for eccentricity $(round(ecc, digits=2))."

            @info "Using adaptive spectrum with s range [$s_min_i, $s_max_i] for eccentricity $(round(ecc, digits = 2)) and tide (n, m) = ($n_i, $m_i)."

            # Hansen coefficients of the mode range (reuse the automatic ones when the range is unchanged)
            s_range, X_hansen_i = (s_min_i, s_max_i) == (s_auto[1], s_auto[end]) ? (s_auto, X_auto) :
                                  Hansen.get_hansen(ecc, n_i, m_i, s_min_i, s_max_i)

            σ_range_i = Float64.(m_i .* axial .- s_range .* omega)
            for i in 1:length(s_range)
                push!(nmk, (n_i, m_i, s_range[i]))
                push!(X_hansen, X_hansen_i[i])
                push!(σ_range, σ_range_i[i])
            end
        end
        N_σ = length(σ_range)

    elseif c.spectrum == "full"
        # log-spaced periods [kyr] for the plotting spectrum
        t_range = 10 .^ range(c.p_min, stop=c.p_max, length=N_σ)
        σ_range_i = reshape(2π ./ (t_range .* 1e3 .* 365.25 .* 24 .* 3600), :)
        for i in 1:N_σ
            push!(nmk, (nm[1][1], nm[1][2], 1))
            push!(σ_range, σ_range_i[i])
        end
        @info "Using (n, m, k) = ($(nm[1][1]), $(nm[1][2]), 1) for full spectrum."

    elseif c.spectrum == "legacy"
        # the three dominant low-eccentricity modes of LovePy, all forced at the orbital frequency
        nmk = [(2, 0, 1), (2, 2, 1), (2, 2, 3)]
        if !isapprox(axial, omega; rtol=1e-3)
            @warn "Legacy spectrum assumes spin-orbit synchronisation (axial == omega), but axial=$axial rad/s and omega=$omega rad/s differ by more than 0.1%. Forcing frequency is still hardcoded to omega; results will not match a self-consistent tidal calculation for this rotation state."
        end
        _, X_02 = Hansen.get_hansen(ecc, 2, 0, 1, 1)
        _, X_22 = Hansen.get_hansen(ecc, 2, 2, 1, 3)
        X_hansen = [X_02[1], X_22[1], X_22[3]]
        # the sign of the forcing frequency is dropped, as in LovePy (only Im k2 is used)
        σ_range = fill(Float64(omega), 3)
        N_σ = length(σ_range)
        @info "Using legacy (LovePy-compatible) spectrum: (n, m, k) = (2, 0, 1), (2, 2, 1), (2, 2, 3), all evaluated at ω = $omega."
    end
    return nmk, σ_range, X_hansen, N_σ
end


"""
    sum_coefficients(modes, σ_range, nmk, X_hansen, ecc) -> Matrix

Weights of Im k of each mode in the sums PROTEUS forms from the Love numbers (absolute values; rows: modes, columns:
heating, spin torque, da and de of the planar orbit model, and the plain mean). m = 0 modes with s > 0 stand for s and
-s. Used as the tolerance target of the frequency tables (`response.build_table`).
"""
function sum_coefficients(modes, σ_range, nmk, X_hansen, ecc)
    r = sqrt(max(1 - ecc^2, 0.0))
    C = zeros(Float64, length(modes), 5)
    for (j, i) in enumerate(modes)
        n, m, s = nmk[i]; X = X_hansen[i]
        C[j, 1] = abs(σ_range[i]) * forcing_amplitude(n, m, s, X)^2
        if m == 0
            C[j, 3] = 2 * abs(s) * X^2; C[j, 4] = 2 * X^2 * abs(s) * r
        else
            C[j, 2] = X^2; C[j, 3] = 3 * abs(s) * X^2; C[j, 4] = 3 * X^2 * abs(2 - s * r)
        end
        C[j, 5] = 1.0
    end
    return C
end
