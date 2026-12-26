# Rheology (included in module Obliqua): complex moduli of the interior layers at the forcing frequencies, from the
# elastic moduli and viscosities of the profiles and the configured material law (`MATERIALS`, config.jl).

"""
    complex_modulus(σ_range, x_profile, η_profile; material="andrade", α=0.3, Δ=0.2, ηK_ratio=0.02)

Return the complex modulus x̃(σ) (shear or bulk) of every layer at every forcing frequency, for the time
dependence exp(iσt). With the unrelaxed modulus x, the viscosity η and s = iσ τ_M (Maxwell time τ_M = η / x):

- `"elastic"` (alias `"none"`): x̃ = x, no dissipation.
- `"maxwell"`: x̃ = x s / (1 + s), spring and dashpot in series.
- `"andrade"`: x̃ = x s / (1 + s + Γ(1+α) s^(1-α)), Maxwell plus Andrade transient creep (Andrade time = τ_M).
- `"burgers"`: Maxwell plus a Kelvin-Voigt element in series, with compliance Δ / x and viscosity ηK = ηK_ratio η.
- `"sundberg-cooper"`: Andrade plus the same Kelvin-Voigt element (Sundberg & Cooper 2010).
- `"voigt"`: x̃ = x + iσ η, spring and dashpot in parallel (Kelvin-Voigt solid).
- `"newton"`: x̃ = iσ η, Newtonian fluid (x is not used).

The models in series (Maxwell, Andrade, Burgers, Sundberg-Cooper) are fully relaxed at σ = 0, for x = 0 and for
η = 0 (x̃ = 0), and elastic for η = Inf, also at σ = 0. Voigt and Newton have no finite modulus for η = Inf: `solid0d`
then takes the planet as rigid (k = 0) at σ ≠ 0 and stops at σ = 0, and `solid1d` and `solid1d-relax` stop at σ ≠ 0. All
models satisfy x̃(-σ) = conj(x̃(σ)), and Im x̃ ≥ 0 for σ > 0 (no negative dissipation).

# Arguments
- `σ_range::AbstractVector`         : Forcing frequencies [rad/s].
- `x_profile::Array{precc,1}`       : Unrelaxed shear or bulk modulus of every layer [Pa].
- `η_profile::Array{prec,1}`        : Shear or bulk viscosity of every layer [Pa s].

# Keyword Arguments
- `material::String="andrade"`      : Rheology, one of `MATERIALS` (config.jl).
- `α::Float64=0.3`                  : Andrade creep exponent, 0 < α < 1 ("andrade", "sundberg-cooper").
- `Δ::Float64=0.2`                  : Kelvin-Voigt compliance relative to the unrelaxed one, Δ ≥ 0 ("burgers",
                                      "sundberg-cooper").
- `ηK_ratio::Float64=0.02`          : Kelvin-Voigt viscosity relative to η, > 0 ("burgers", "sundberg-cooper").

# Returns
- `xc::Matrix{precc}`               : Complex modulus of every layer (rows) at every frequency (columns).
"""
function complex_modulus(σ_range::AbstractVector,
                    x_profile::Array{precc,1},
                    η_profile::Array{prec,1};
                    material::String="andrade",
                    α::Float64=0.3,
                    Δ::Float64=0.2,
                    ηK_ratio::Float64=0.02
                    )::Matrix{precc}

    check_option("complex_modulus", "material", material, MATERIALS)
    if material in ("andrade", "sundberg-cooper")
        check_arg(0 < α < 1, "complex_modulus: the Andrade exponent α must lie in (0, 1), got $α")
    end
    if material in ("burgers", "sundberg-cooper")
        check_arg(isfinite(Δ) && Δ >= 0, "complex_modulus: the Kelvin-Voigt compliance ratio Δ must be finite and ≥ 0, got $Δ")
        check_arg(isfinite(ηK_ratio) && ηK_ratio > 0,
                  "complex_modulus: the Kelvin-Voigt viscosity ratio must be finite and > 0, got $ηK_ratio")
    end

    nlayer = length(x_profile)
    nfreq  = length(σ_range)

    # initialize output array
    xc = zeros(precc, nlayer, nfreq)

    if material == "maxwell"
        @inbounds for i in 1:nlayer
            x = x_profile[i]
            # no unrelaxed modulus: nothing to relax (x̃ = 0)
            iszero(x) && continue

            η = η_profile[i]
            # no viscosity: fully relaxed (x̃ = 0); x / η = Inf would give a NaN imaginary part
            iszero(η) && continue
            # no creep: elastic; at σ = 0 the expression below would be 0/0
            if isinf(η)
                xc[i, :] .= x
                continue
            end
            μ_over_η = x / η
            for j in 1:nfreq
                σ = σ_range[j]
                im_σ = 1im * σ
                xc[i,j] = im_σ * x / (im_σ + μ_over_η)
            end
        end
    elseif material == "andrade"
        gamma_factor = gamma(1 + α)

        @inbounds for i in 1:nlayer
            x = x_profile[i]
            # no unrelaxed modulus: nothing to relax (x̃ = 0)
            iszero(x) && continue

            η = η_profile[i]
            # no creep: elastic (Inf / Inf below would be NaN)
            if isinf(η)
                xc[i, :] .= x
                continue
            end
            τM = η / x  # Maxwell time

            for j in 1:nfreq
                σ = σ_range[j]

                if iszero(σ)
                    xc[i,j] = zero(precc)
                else
                    im_σ_τM = 1im * σ * τM

                    # Rewritten fraction to avoid division by zero
                    denom = 1 + im_σ_τM + gamma_factor * (im_σ_τM)^(1 - α)
                    xc[i,j] = x * im_σ_τM / denom
                end
            end
        end

    elseif material == "burgers" || material == "sundberg-cooper"
        # Andrade term only for Sundberg-Cooper
        gamma_factor = material == "sundberg-cooper" ? gamma(1 + α) : 0.0

        @inbounds for i in 1:nlayer
            x = x_profile[i]
            # no unrelaxed modulus: nothing to relax (x̃ = 0, as for Maxwell)
            iszero(x) && continue

            η = η_profile[i]
            # no viscosity: fully relaxed (x̃ = 0); 1 / sM would be non-finite
            iszero(η) && continue
            # no creep at all: elastic (the limit of every term below)
            if isinf(η)
                xc[i, :] .= x
                continue
            end
            τM = η / x                       # Maxwell time
            τK = ηK_ratio * η * Δ / x        # Kelvin-Voigt time (spring x / Δ, dashpot ηK)

            for j in 1:nfreq
                σ = σ_range[j]
                # fully relaxed at zero frequency
                iszero(σ) && continue
                sM, sK = 1im * σ * τM, 1im * σ * τK
                # compliance relative to 1/x: elastic + Maxwell dashpot + Kelvin-Voigt (+ Andrade creep)
                J = 1 + 1 / sM + Δ / (1 + sK)
                iszero(gamma_factor) || (J += gamma_factor * sM^(-α))
                xc[i,j] = x / J
            end
        end

    elseif material == "voigt"
        @inbounds for i in 1:nlayer, j in 1:nfreq
            xc[i,j] = x_profile[i] + 1im * σ_range[j] * η_profile[i]
        end

    elseif material == "newton"
        @inbounds for i in 1:nlayer, j in 1:nfreq
            xc[i,j] = 1im * σ_range[j] * η_profile[i]
        end

    else  # "elastic" or "none"
        @inbounds for i in 1:nlayer
            x = x_profile[i]
            for j in 1:nfreq
                xc[i,j] = x
            end
        end
    end

    return xc
end


"""
    layer_moduli(σs, p, c) -> NamedTuple

Complex shear, bulk and drained bulk moduli and Biot coefficient (layer x frequency) at the frequencies `σs`. With a
two-phase model configured the grain modulus is elastic and the drained frame viscoelastic.
"""
function layer_moduli(σs, p, c)
    # Andrade exponent (set when a material uses it) and the Kelvin-Voigt element
    kv = (Δ = c.kelvin_delta, ηK_ratio = c.kelvin_eta_ratio)
    ak = c.alpha === nothing ? kv : (; α = c.alpha, kv...)
    μc = complex_modulus(σs, p.μ, p.η; material=c.material_μ, ak...)
    if uses_two_phase(c)
        κc = complex_modulus(σs, p.κ, p.ζ; material="elastic")
        κdc = complex_modulus(σs, p.κd, p.ζ; material=c.material_κ, ak...)
        α  = precc(1.0) .- (κdc ./ κc)                 # Biot coefficient
    else
        κc = complex_modulus(σs, p.κ, p.ζ; material=c.material_κ, ak...)
        κdc = complex_modulus(σs, p.κd, p.ζ; material="elastic")
        α = fill!(similar(κc, precc), 1)
    end
    return (μc = μc, κc = κc, κdc = κdc, α = α)
end


"""
    layer_drag(σs, p, c) -> (σt, σr)

Rayleigh drag rates [s^-1] of every layer (rows) at the frequencies σs (columns), on the tangential (`σt`) and radial
(`σr`) motion. Drag law `c.drag_law`: "uniform" gives `c.sigma_R` on the tangential motion and none on the radial.
Veitchii applies them from the top fluid-like layer down while fluid-like.
"""
function layer_drag(σs, p, c)
    check_option("layer_drag", "drag_law", c.drag_law, DRAG_LAWS)
    Nl, Nσ = length(p.η), length(σs)
    return (σt = fill(Float64(c.sigma_R), Nl, Nσ), σr = zeros(Nl, Nσ))
end


"""
    moduli_at(ω, p, c, mod) -> NamedTuple

Moduli and drag rates (`layer_drag`) of every layer at one frequency ω (vectors), with the core moduli: those of
`[struct]` (from `mod`) or of the lowest layer. The tables solve at frequencies outside `σ_range`. The moduli are the
same per-element formulas.
"""
function moduli_at(ω, p, c, mod)
    L = layer_moduli([ω], p, c)
    μc, κc, κdc, α = L.μc[:, 1], L.κc[:, 1], L.κdc[:, 1], L.α[:, 1]
    fixed = c.core_props == "core"
    μ_core = fixed ? (isempty(mod.μ_core) ? zero(precc) : mod.μ_core[1]) : μc[1]
    κ_core = fixed ? (isempty(mod.κ_core) ? zero(precc) : mod.κ_core[1]) : κc[1]
    D = layer_drag([ω], p, c)
    return (μc = μc, κc = κc, κdc = κdc, α = α, μ_core = μ_core, κ_core = κ_core, σt = D.σt[:, 1], σr = D.σr[:, 1])
end


"""
    complex_moduli(σ_range, p, c, N_σ) -> NamedTuple

Complex shear, grain and drained bulk moduli per layer (rows) and frequency (columns), the Biot coefficient, and the
core moduli per frequency. With a two-phase model configured (solid1d-mush*, fluid1d-relax, veitchii) the grain modulus is
elastic and the drained frame viscoelastic; otherwise the bulk modulus is viscoelastic.
"""
function complex_moduli(σ_range, p, c, N_σ)
    μc, κc, κdc, α = layer_moduli(σ_range, p, c)

    if c.core_props == "core"
        μ_core = fill(convert(precc, c.core_shear), N_σ)
        κ_core = fill(convert(precc, c.core_bulk), N_σ)
    elseif c.core_props == "mantle"
        μ_core = μc[1, :]
        κ_core = κc[1, :]
    else
        throw("Invalid core_props value: $(c.core_props). Must be 'core' or 'mantle'.")
    end
    return (μc = μc, κc = κc, κdc = κdc, α = α, μ_core = μ_core, κ_core = κ_core)
end
