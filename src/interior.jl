


module interior

    using ..constants
    using ..common: check_permeability, melt_densities

    export get_permeability, limit_porosity, get_drained_bulk
    export Interface, interfaces_from_config, classify_layers
    export prepare_profiles, planet_structure


    """
        get_permeability(phi, cfg; ϕ0_width=0.02, ϕcrit_width=0.05)

    Calculate permeability profile based on the porosity (melt volume fraction) and configuration parameters.
    Uses continuous tanh smoothing between the Blake-Kozeny-Carman, Rumpf-Gupte, and Stokes regimes.

    # Arguments
    - `phi::Array{prec,1}`              : Porosity (melt volume fraction) profile of the planet.
    - `cfg::Dict`                       : Configuration dictionary containing interior energetics parameters.

    # Keyword Arguments
    - `ϕ0_width::Float64=0.02`          : Width of the smoothing transition around the Blake-Kozeny-Carman to Rumpf-Gupte regime
    - `ϕcrit_width::Float64=0.05`       : Width of the smoothing transition around the Rumpf-Gupte to Stokes regime

    # Returns
    - `perm::Array{prec,1}`             : Darcy permeability in m².
    """
    function get_permeability(phi, cfg; ϕ0_width=0.02, ϕcrit_width=0.05)

        # extract grain size from config
        Rgrain = cfg["interior_energetics"]["grain_size"] # grain size in m

        # get native precision type from input arrays
        T = eltype(phi)

        # equality points and smoothing widths
        ϕ0_thresh    = 0.0769452
        ϕcrit_thresh = 0.771462
                
        # calculate permeability element-wise using tanh smoothing
        perm = ((p) -> begin
            # guard against division by zero at limits
            por = max(p, 1e-20)
            one_m_por = max(1.0 - p, 1e-20)

            # Blake-Kozeny-Carman (low porosity)
            F_bkc = (1.0 / 1000.0) * Rgrain^2 * por^2 / one_m_por^2
            
            # Rumpf-Gupte (intermediate porosity)
            F_rg = (5.0 / 7.0) * Rgrain^2 * por^4.5
            
            # Stokes settling (high porosity)
            F_stokes = (2.0 / 9.0) * Rgrain^2

            # smooth transition weights
            w_rg = 0.5 * (1.0 + tanh((por - ϕ0_thresh) / ϕ0_width))
            w_stokes = 0.5 * (1.0 + tanh((por - ϕcrit_thresh) / ϕcrit_width))

            # blend the three regimes
            F = (1.0 - w_rg) * F_bkc + (w_rg - w_stokes) * F_rg + w_stokes * F_stokes
            
            # McKenzie (1984), equations 4.3 and 4.4, give Darcy permeability.
            # The velocity factor F needs the melt volume fraction to give a volume flux.
            max(p * F, 0.0)
        end).(phi)

        return T.(perm)
    end


    """
        limit_porosity(perm, phi, cfg)

    Zero the permeability where the porosity (melt volume fraction) is below the percolation threshold `porosity_thresh` (isolated melt
    does not flow).

    # Arguments
    - `perm::Array{prec,1}`             : Darcy permeability in m².
    - `phi::Array{prec,1}`              : Porosity (melt volume fraction) profile of the planet.
    - `cfg::Dict`                       : Configuration dictionary containing interior energetics parameters.

    # Returns
    - `perm::Array{prec,1}`             : Permeability profile, zero below the threshold.
    - `phi::Array{prec,1}`              : Porosity (melt volume fraction) profile, unchanged.
    """
    function limit_porosity(perm, phi, cfg)

        # extract porosity threshold from config
        porosity_thresh = cfg["orbit"]["obliqua"]["solid"]["porosity_thresh"]

        # get native precision type from input arrays
        T = eltype(perm)

        # no melt flow below the threshold
        perm[phi .< porosity_thresh] .= T(0.0)

        return perm, phi
    end


    """
        get_drained_bulk(bulk, phi, cfg)

    Calculate the drained (compaction) bulk modulus for each layer from its porosity and grain bulk modulus K_s,
    following the power law of Hay et al. (2025, Eq. 48):

        K_d = K_s                     for phi < phi_0
        K_d = K_s (phi_0 / phi)^b     for phi_0 <= phi < phi_crit
        K_d = 0                       for phi >= phi_crit   (no coherent skeleton; Biot alpha = 1 - K_d/K_s = 1)

    phi_0 = 0.0769 and b = `orbit.obliqua.solid.dbulk_power`. phi_crit = `orbit.obliqua.solid.dbulk_phi_crit` (default
    0.7715) is the melt volume fraction above which the solid skeleton no longer resists isotropic stress. The values 0.0769 and
    0.7715 are the crossover melt volume fractions of the Blake-Kozeny-Carman, Rumpf-Gupte and Stokes permeability laws in
    `get_permeability`. Hay et al. (2025) place phi_crit at the disaggregation limit (~0.3), where the Kervazo et al. (2021)
    moduli also lose their shear rigidity. With K_d = 0 and a liquid-like shear modulus the radial stiffness K_d + 4 mu/3
    becomes very small, and the porous solver then loses passivity and energy closure for 0.3 < phi < ~0.7; the default
    therefore keeps a compaction stiffness up to the Stokes crossover.

    # Arguments
    - `bulk::Array{prec,1}`            : Bulk modulus profile of the planet.
    - `phi::Array{prec,1}`             : Porosity (melt volume fraction) profile of the planet.
    - `cfg::Dict`                      : Configuration dictionary containing interior energetics parameters.

    # Returns
    - `bulkd::Array{prec,1}`           : Drained bulk modulus profile of the planet.
    """
    function get_drained_bulk(bulk, phi, cfg)

        # extract porosity threshold from config
        b = cfg["orbit"]["obliqua"]["solid"]["dbulk_power"] # power law exponent for drained bulk modulus

        # get native precision type from input arrays
        T  = eltype(bulk)
        cT = complex(T)

        # melt volume fraction below which the skeleton behaves like a coherent solid
        ϕ0    = 0.0769
        # melt volume fraction above which there is no coherent solid skeleton to resist isotropic stresses
        ϕcrit = Float64(get(cfg["orbit"]["obliqua"]["solid"], "dbulk_phi_crit", 0.7715))
        if !(ϕ0 < ϕcrit <= 1.0)
            throw(ArgumentError("dbulk_phi_crit = $ϕcrit must lie in ($ϕ0, 1]"))
        end
        
        # calculate drained bulk modulus
        bulkd = @. ((p, k) -> p < ϕ0 ? cT(k) : (p < ϕcrit ? cT(k * (ϕ0 / p)^b) : cT(0.0)))(phi, bulk)
        
        return T.(bulkd)
    end


    # ---- phase interfaces -------------------------------------------------------------------------------------------
    # The phases of the interior layers (solid, mush, fluid) follow from a list of interfaces. Each names the phase
    # below and above it and a criterion on one layer quantity. Labels are per layer and need not be contiguous; the
    # segment smoothing (get_layers) and the models decide what to do with isolated layers.

    # phase codes of the layer labels, as in get_layers
    const PHASE_CODE = Dict("mush" => 0, "solid" => 1, "fluid" => 2)
    const PHASE_RANK = Dict("solid" => 1, "mush" => 2, "fluid" => 3)   # bottom-to-top order of the phases

    # +1: the upper phase has the larger value; -1: the smaller (less viscous above)
    const INTERFACE_SIGN = Dict("viscosity" => -1, "porosity" => 1, "permeability" => 1, "radius" => 1)

    """
        Interface(lower, upper, variable, value)

    Phase interface: layers strictly on the `upper` side of `value` (smaller viscosity; larger porosity, permeability
    or radius) belong to phase `upper`, layers strictly on the other side to `lower`. Phases: solid, mush, fluid, with
    lower below upper in that order. `variable`: viscosity [Pa s], porosity, permeability [m^2] or radius [m] (of the
    layer centre).
    """
    struct Interface
        lower::String
        upper::String
        variable::String
        value::Float64

        function Interface(lower, upper, variable, value)
            (haskey(PHASE_RANK, lower) && haskey(PHASE_RANK, upper)) ||
                throw(ArgumentError("Interface: phases are solid, mush and fluid, got $lower | $upper"))
            PHASE_RANK[lower] < PHASE_RANK[upper] ||
                throw(ArgumentError("Interface: $lower must lie below $upper (order solid, mush, fluid)"))
            haskey(INTERFACE_SIGN, variable) ||
                throw(ArgumentError("Interface: variable must be one of $(sort(collect(keys(INTERFACE_SIGN)))), got $variable"))
            isnan(value) && throw(ArgumentError("Interface: value is NaN"))
            return new(String(lower), String(upper), String(variable), Float64(value))
        end
    end

    """
        interfaces_from_config(list) -> Vector{Interface}

    Phase interfaces of the `orbit.obliqua.interfaces` list (tables with lower, upper, variable and value). At most one
    interface may start from each phase and one may end at each phase.
    """
    function interfaces_from_config(list::AbstractVector)
        ifs = [Interface(d["lower"], d["upper"], d["variable"], d["value"]) for d in list]
        lows, ups = [i.lower for i in ifs], [i.upper for i in ifs]
        (allunique(lows) && allunique(ups)) ||
            throw(ArgumentError("interfaces: at most one interface per lower and per upper phase, got $(lows) | $(ups)"))
        return ifs
    end

    """
        classify_layers(r, ifs; η=nothing, ϕ=nothing, K=nothing) -> Vector{Int}

    Phase code of every layer (1 solid, 0 mush, 2 fluid) from the interfaces `ifs`, with layer boundaries `r` and the
    layer viscosity `η`, porosity `ϕ` and permeability `K` (only those the interfaces use are needed). A layer is solid
    if it lies strictly below an interface whose lower phase is solid, else fluid if strictly above one whose upper
    phase is fluid, else mush.
    """
    function classify_layers(r::AbstractVector, ifs::AbstractVector{Interface}; η=nothing, ϕ=nothing, K=nothing)
        N = length(r) - 1
        rc = 0.5 .* (r[1:end-1] .+ r[2:end])
        prof = Dict("viscosity" => η, "porosity" => ϕ, "permeability" => K, "radius" => rc)
        for i in ifs
            x = prof[i.variable]
            x === nothing && throw(ArgumentError("classify_layers: interface on $(i.variable) needs that profile"))
            length(x) == N || throw(ArgumentError("classify_layers: $(i.variable) has $(length(x)) values for $N layers"))
        end
        # strictly on the upper / lower side of an interface
        above(i, k) = INTERFACE_SIGN[i.variable] * (prof[i.variable][k] - i.value) > 0
        below(i, k) = INTERFACE_SIGN[i.variable] * (prof[i.variable][k] - i.value) < 0

        code = zeros(Int, N)
        for k in 1:N
            if any(i -> i.lower == "solid" && below(i, k), ifs)
                code[k] = PHASE_CODE["solid"]
            elseif any(i -> i.upper == "fluid" && above(i, k), ifs)
                code[k] = PHASE_CODE["fluid"]
            end
        end
        return code
    end


    """
        prepare_profiles(rho, rho_liq, radius, visc, bulk_visc, shear, bulk, bulkd, bulk_liq, phi, perm;
                         two_phase=false, porosity_thresh=0.0) -> NamedTuple

    Interior profiles in solver precision. The bulk density `rho` includes both phases. The melt density `rho_liq`
    and melt bulk modulus `bulk_liq` are read by the two-phase models only: they need a valid value in every layer
    (`common.melt_densities`, a positive finite modulus in Pa), while a one-phase model may pass zeros.
    For a missing bulk viscosity use visc / phi, with phi = 0 below `porosity_thresh`.
    Offset a zero inner radius to avoid the singularity of the 1D models.
    """
    function prepare_profiles(rho, rho_liq, radius, visc, bulk_visc, shear, bulk, bulkd, bulk_liq, phi, perm;
                              two_phase::Bool = false, porosity_thresh::Real = 0.0)
        ρ = convert(Vector{prec}, rho)
        r = copy(convert(Vector{prec}, radius))     # copy: r[1] is offset below
        η = convert(Vector{prec}, visc)
        μ = convert(Vector{precc}, shear)
        κ = convert(Vector{precc}, bulk)
        κd = convert(Vector{precc}, bulkd)
        ϕ = convert(Vector{prec}, phi)
        two_phase && check_permeability(perm, length(ρ))
        K = convert(Vector{prec}, perm)
        ζ = copy(convert(Vector{prec}, bulk_visc))
        κl_prf = convert(Vector{prec}, bulk_liq)

        # melt density and bulk modulus: read by the two-phase models only, so a one-phase rheology may pass zeros
        rho_liq isa AbstractVector && length(rho_liq) == length(ρ) ||
            throw(ArgumentError("rho_liq requires one melt density in kg/m³ per layer, for $(length(ρ)) layers"))
        ρl = two_phase ? melt_densities(ρ, ϕ, rho_liq) : convert(Vector{prec}, rho_liq)
        length(κl_prf) == length(ρ) || throw(ArgumentError("bulk_liq has length $(length(κl_prf)) for $(length(ρ)) layers"))
        if two_phase && !all(x -> isfinite(x) && x > 0, κl_prf)
            throw(ArgumentError("bulk_liq must be positive and finite in every layer for the two-phase models"))
        end
        length(ζ) == length(ρ) || throw(ArgumentError("bulk_visc has length $(length(ζ)) for $(length(ρ)) layers"))

        # layers without a usable bulk viscosity keep eta / phi, with phi = 0 below the threshold
        no_ζ = .!(isfinite.(ζ) .& (ζ .> 0))
        if any(no_ζ)
            @warn "bulk_visc not positive in $(count(no_ζ)) of $(length(ζ)) layers; using visc / phi there" maxlog=1
            ϕp = ifelse.(ϕ .< porosity_thresh, zero(prec), ϕ)
            ζ[no_ζ] .= η[no_ζ] ./ (ϕp[no_ζ] .+ 1e-15)
        end

        # 1D models are singular at r = 0 (0D models only use r[end])
        iszero(r[1]) && (r[1] = 1e-6 * r[2])

        return (ρ = ρ, ρl = ρl, r = r, η = η, μ = μ, κ = κ, κd = κd, ϕ = ϕ, K = K, ζ = ζ, κl_prf = κl_prf, N_layers = length(r) - 1)
    end


    """
        planet_structure(p, c) -> NamedTuple

    Core density and mass, planet radius, shell volumes, enclosed mass and gravity at the layer tops. The core
    density is `struct.core_density` (core_props = "core") or that of the lowest layer ("mantle").
    """
    function planet_structure(p, c)
        r, ρ = p.r, p.ρ
        any(r[1] .>= r[2:end]) &&
            throw("CMB radius not at bottom of mantle, did you properly order the interior arrays?")

        if c.core_props == "core"
            ρ_core = convert(prec, c.core_density)
        elseif c.core_props == "mantle"
            ρ_core = ρ[1]
        else
            throw("Invalid core_props value: $(c.core_props). Must be 'core' or 'mantle'.")
        end
        m_core = (4/3)*π*r[1]^3*ρ_core

        R = maximum(r)
        dv = 4/3 * π * (r[2:end].^3 .- r[1:end-1].^3)   # shell volumes
        dm = dv .* ρ
        M_enc = cumsum(dm) .+ m_core                     # enclosed mass at the layer tops
        g = G .* M_enc ./ r[2:end].^2                    # gravity at the layer tops
        return (ρ_core = ρ_core, m_core = m_core, R = R, dv = dv, M_enc = M_enc, g = g)
    end

end
