# Rheology (included in module Obliqua): complex moduli of the interior layers at the forcing frequencies, from the
# elastic moduli and viscosities of the profiles and the configured material law (elastic, Maxwell, Andrade).

"""
    complex_modulus(σ_range, x_profile, η_profile; material="andrade", α=0.3)

Return the complex shear modulus μ̃(σ) and complex bulk modulus κ̃(σ) for Elastic, Maxwell, or Andrade rheology.

# Arguments
- `σ_range::AbstractVector`         : Forcing frequency range.
- `x_profile::Array{precc,1}`       : Shear or Bulk profile of the planet (aka unrelaxed rigidity, unrelaxed bulk).
- `η_profile::Array{prec,1}`        : Viscosity profile of the planet.

# Keyword Arguments
- `material::String="andrade"`      : Material for which to find complex shear modulus.
- `α::Float64=0.3"`                 : Power-law exponent (free parameter).

# Returns
- `xc::Matrix{precc}`               : Complex shear modulus profile at all forcing frequencies.
"""
function complex_modulus(σ_range::AbstractVector,
                    x_profile::Array{precc,1},
                    η_profile::Array{prec,1};
                    material::String="andrade", 
                    α::Float64=0.3
                    )::Matrix{precc}

    nlayer = length(x_profile)
    nfreq  = length(σ_range)

    # initialize output array
    xc = zeros(precc, nlayer, nfreq)

    if material == "maxwell"
        @inbounds for i in 1:nlayer
            x = x_profile[i]
            if iszero(x)
                for j in 1:nfreq
                    xc[i,j] = zero(precc)
                end
                continue
            end

            η = η_profile[i]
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
            if iszero(x)
                for j in 1:nfreq
                    xc[i,j] = zero(precc)
                end
                continue
            end

            η = η_profile[i]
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
    
    elseif material == "elastic" || material == "none"
        @inbounds for i in 1:nlayer
            x = x_profile[i]
            for j in 1:nfreq
                xc[i,j] = x
            end
        end

    else
        throw(ArgumentError("Material type for complex shear modulus not defined; options: 'maxwell' or 'andrade'"))
    end

    return xc
end


"""
    layer_moduli(σs, p, c) -> NamedTuple

Complex shear, bulk and drained bulk moduli and Biot coefficient (layer x frequency) at the frequencies `σs`. With a
two-phase model configured the grain modulus is elastic and the drained frame viscoelastic.
"""
function layer_moduli(σs, p, c)
    ak = c.alpha === nothing ? (;) : (α = c.alpha,)   # Andrade exponent, set when a material is andrade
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
    moduli_at(ω, p, c, mod) -> NamedTuple

Moduli of every layer at one frequency ω (vectors), with the core moduli: those of `[struct]` (from `mod`) or of the
lowest layer. The tables solve at frequencies outside `σ_range`. The moduli are the same per-element formulas.
"""
function moduli_at(ω, p, c, mod)
    L = layer_moduli([ω], p, c)
    μc, κc, κdc, α = L.μc[:, 1], L.κc[:, 1], L.κdc[:, 1], L.α[:, 1]
    fixed = c.core_props == "core"
    μ_core = fixed ? (isempty(mod.μ_core) ? zero(precc) : mod.μ_core[1]) : μc[1]
    κ_core = fixed ? (isempty(mod.κ_core) ? zero(precc) : mod.κ_core[1]) : κc[1]
    return (μc = μc, κc = κc, κdc = κdc, α = α, μ_core = μ_core, κ_core = κ_core)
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
