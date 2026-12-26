# Core file containing functions for running the model

# Not for direct execution
if (abspath(PROGRAM_FILE) == @__FILE__)
    thisfile = @__FILE__
    error("The file '$thisfile' is not for direct execution")
end

module Obliqua

    # Include system libraries
    using LoggingExtras
    using Printf
    import TOML:parsefile
    using Interpolations
    using LinearAlgebra
    using SpecialFunctions
    using AssociatedLegendrePolynomials
    using NCDatasets
    
    # Include local jl files
    include("constants.jl")
    include("common.jl")
    include("column.jl")
    include("models/solid0d.jl")
    include("models/solid1d.jl")
    include("models/solid1d_mush.jl")
    include("models/solid1d_relax.jl")
    include("models/solid1d_mush_relax.jl")
    include("models/solid1d_equil_relax.jl")
    include("models/fluid0d.jl")
    include("models/fluid1d_relax.jl")
    include("models/melt_above.jl")
    include("hansen.jl")
    include("load.jl")
    include("plotting.jl")
    include("rational.jl")
    include("response.jl")

    # Import submodules
    using  .constants
    import .common: cell_average, cell_average_map
    import .common.helper: check_arg, check_option, config_real
    import .solid0d
    import .solid1d
    import .solid1d_mush
    import .solid1d_relax
    import .solid1d_mush_relax
    import .solid1d_equil_relax
    import .fluid0d
    import .fluid1d_relax
    import .melt_above
    import .Hansen
    import .load
    import .plotting
    import .rational
    import .response

    # Include the stages of run_tides (in module Obliqua, after the submodule imports they use)
    include("config.jl")      # S1: configuration keys and read_config
    include("interior.jl")    # S2: interior profiles, structure and layer phases (module interior)
    include("spectrum.jl")    # S3: tidal modes, forcing frequencies
    include("rheology.jl")    # S3: complex moduli at the forcing frequencies
    include("segments.jl")    # S4-S5: models per segment, solving, stacking
    include("driver.jl")      #        threads and frequency tables of the segment solves
    include("output.jl")      # S6: heating, netCDF

    # Export submodules (mostly for autodoc purposes)
    export solid0d
    export solid1d
    export solid1d_mush
    export solid1d_relax
    export solid1d_mush_relax
    export solid1d_equil_relax
    export fluid0d
    export fluid1d_relax
    export melt_above
    export Hansen
    export load
    export interior
    export plotting

    export run_tides


    """
        Create a logger object and return it.

    Arguments:
    - `outpath::String`                 : Output file (empty to disable file logging).

    Optional arguments:
    - `to_term::Bool`                   : Log to terminal?

    Returns:
    - `logger_both`                     : Logger object.
    """
    function make_logger(outpath::String; to_term::Bool=true)

        # Formatting
        color::Int = 39
        level::String = "UNSET"
        term_io::IO = stdout

        # Setup file logger
        to_file::Bool = !isempty(outpath)
        if to_file
            # remove old file
            if isfile(outpath)
                rm(outpath)
            end

            # configure
            logger_file = FormatLogger(outpath; append=false) do io, args
                if args.level == LoggingExtras.Info
                    level = "INFO"
                elseif args.level == LoggingExtras.Warn
                    level = "WARN"
                elseif args.level == LoggingExtras.Debug
                    level = "DEBUG"
                elseif args.level == LoggingExtras.Error
                    level = "ERROR"
                end
                @printf(io, "[ %-5s ] %s \n", level, args.message)
            end;
        end

        # Setup terminal logger
        if to_term
            logger_term = FormatLogger() do io, args
                if args.level == LoggingExtras.Info
                    color = 32
                    level = "INFO"
                elseif args.level == LoggingExtras.Warn
                    color = 93
                    level = "WARN"
                elseif args.level == LoggingExtras.Debug
                    color = 96
                    level = "DEBUG"
                elseif args.level == LoggingExtras.Error
                    color = 91
                    term_io = stderr
                    level = "ERROR"
                end
                # Set color, set bold, print level, unset bold, unset color, message
                @printf(term_io, "[\033[%dm\033[1m %-5s \033[21m\033[0m] %s\n",
                                    color, level, args.message)
            end;
        end

        # Return logger object
        if to_file && to_term
            return TeeLogger(logger_file, logger_term)
        elseif to_term
            return logger_term
        elseif to_file
            return logger_file
        else
            println(stderr, "Warning: using NullLogger to log all messages")
            return NullLogger()
        end
    end


    """
        Setup terminal logging and file logging.

    Arguments:
    - `outpath::String`                 : Output file (empty to disable file logging)
    - `verbosity::Int`                  : Verbosity (0: silent, 1: normal, 2: debug)
    """
    function setup_logging(outpath::String, verbosity::Int)

        # If silent
        if verbosity==0
            global_logger(MinLevelLogger(current_logger(), Logging.Error))
            return nothing
        end

        # Make the logger
        logger_both = make_logger(outpath)
        global_logger(logger_both)

        # Disable debug
        if verbosity == 1
            disable_logging(Logging.Debug)
        end

        return nothing
    end


    """
        Open and validate config file.

    Arguments:
    - `cfg_path::String`                : Path to configuration file

    Returns:
    - `cfg_dict::Dict`                  : Dictionary containing the configuration
    """
    function open_config(cfg_path::String)::Dict

        # open file
        cfg_dict = parsefile(cfg_path)

        # check headers
        headers = ["params", "orbit", "struct", "interior_energetics", "title", "version"]
        for h in headers
            if !haskey(cfg_dict, h)
                error("Key $h is missing from configuration file at '$cfg_path'")
            end
        end

        # check that output dir is named
        if !haskey(cfg_dict["params"]["out"],"path") || (cfg_dict["params"]["out"]=="")
            error("Output directory is missing from configuration file at '$cfg_path'")
        end
        out_path = abspath(cfg_dict["params"]["out"]["path"])

        # check if this is a dangerous path
        if ispath(joinpath(out_path, ".git")) || (joinpath(out_path) == pwd()) || samefile(out_path, ROOT_DIR)
            error("Output directory is unsafe")
        end

        # looks good
        return cfg_dict
    end


    """
        run_tides(omega, axial, ecc, sma, S_mass, rho, rho_liq, radius, visc, bulk_visc, shear, bulk, bulkd, bulk_liq, phi, perm, cfg)

    Compute the tidal heating profile of a planetary interior considering solid and fluid layers.

    All profiles are per interior layer (length N, from the core outwards) except `radius` (N + 1 layer boundaries).

    # Arguments
    - `omega::prec`                 : Orbital frequency of the body [rad s^-1].
    - `axial::prec`                 : Axial (spin) frequency of the body [rad s^-1].
    - `ecc::Float64`                : Orbital eccentricity.
    - `sma::Float64`                : Semi-major axis of the orbit [m].
    - `S_mass::Float64`             : Mass of the central body (e.g., star) inducing tides [kg].
    - `rho::Array{prec,1}`          : Bulk density from core to surface [kg/m³].
    - `rho_liq::Array{prec,1}`      : Intrinsic melt density [kg/m³], used in the two-phase (mush) solvers and in fluid1d-relax.
    - `radius::Array{prec,1}`       : Radial positions of layers, from core to surface [m].
    - `visc::Array{prec,1}`         : Shear viscosity profile [Pa s]; sets the complex shear modulus.
    - `bulk_visc::Array{prec,1}`    : Bulk viscosity profile [Pa s]; sets the complex grain and drained bulk moduli.
    - `shear::Array{prec,1}`        : Shear modulus profile [Pa].
    - `bulk::Array{prec,1}`         : Grain (solid) bulk modulus profile [Pa].
    - `bulkd::Array{prec,1}`        : Drained bulk modulus profile [Pa].
    - `bulk_liq::Array{prec,1}`     : Melt bulk modulus profile [Pa], used in the two-phase (mush) solvers and in fluid1d-relax.
    - `phi::Array{prec,1}`          : Porosity: melt volume fraction [-].
    - `perm::Array{prec,1}`         : Darcy permeability [m²].
    - `cfg::Dict`                   : Configuration parameters from dictionary.

    # Returns
    - `power_prf::Array{Float64,1}`      : Specific tidal power (W/kg).
    - `power_blk::Float64`               : Total tidal power integrated over the interior (W).
    - `nmk::Array{Tuple{Int,Int,Int},1}` : List of tidal modes (n, m, k) considered in the calculation.
    - `σ_range::Array{Float64,1}`        : Frequencies at which the Love number `k_n` was evaluated.
    - `knms_total::Array{ComplexF64,1}`  : Complex Love number `k_n` for the planet.
    """
    function run_tides(omega::prec,
                        axial::prec,
                        ecc::Float64,
                        sma::Float64,
                        S_mass::Float64,
                        rho::Array{prec,1},
                        rho_liq::Array{prec,1},
                        radius::Array{prec,1},
                        visc::Array{prec,1},
                        bulk_visc::Array{prec,1},
                        shear::Array{prec,1},
                        bulk::Array{prec,1},
                        bulkd::Array{prec,1},
                        bulk_liq::Array{prec,1},
                        phi::Array{prec,1},
                        perm::Array{prec,1},
                        cfg::Dict
                        )::Tuple{Vector{Float64}, Float64, Vector{Tuple{Int,Int,Int}}, Vector{Float64}, Vector{ComplexF64}}

        # S1: configuration (config.jl)
        c = read_config(cfg)

        # S2: interior profiles in solver precision; core, radius, shell volumes, gravity (interior.jl)
        p = interior.prepare_profiles(rho, rho_liq, radius, visc, bulk_visc, shear, bulk, bulkd, bulk_liq, phi, perm;
                                      two_phase=uses_two_phase(c), porosity_thresh=c.porosity_thresh)
        b = interior.planet_structure(p, c)
        labels = interior.classify_layers(p.r, c.interfaces; η=p.η, ϕ=p.ϕ, K=p.K)    # solid / mush / fluid per layer

        # S3: tidal modes and forcing frequencies (spectrum.jl); complex moduli at those frequencies (rheology.jl)
        nmk, σ_range, X_hansen, N_σ = build_spectrum(c, omega, axial, ecc)
        mod = complex_moduli(σ_range, p, c, N_σ)

        # S4: segments from the layer phases, a model per segment, and the Love numbers and heating of every segment at
        # every frequency (segments.jl, driver.jl)
        _, _, _, is_seg, segments = get_layers(p.r, labels; min_frac=c.min_frac)
        is_seg, segments, models = assign_segments(is_seg, segments, c)
        spec = (nmk = nmk, σ_range = σ_range, X_hansen = X_hansen, ecc = Float64(ecc))
        out = solve_segments(segments, is_seg, models, spec, N_σ, p, b, mod, c)

        # S5: total Love number from the parts of the segments, then the finite and passivity checks (segments.jl)
        knms_total = stack_segments(out.kT)
        check_lovenumbers(knms_total, nmk, σ_range)
        passivity_clamp!(knms_total, σ_range, N_σ, out)

        # S6: heating, netCDF output, return values (output.jl)
        if c.spectrum == "full"
            return output_full_spectrum(out, knms_total, nmk, σ_range, N_σ, segments, is_seg, p, b, c, ecc, S_mass,
                                        sma)
        end
        return output_spectrum(out, knms_total, nmk, σ_range, X_hansen, N_σ, segments, is_seg, p, b, c, S_mass, sma)
    end


    """
        cap_lovenumber(k_val::precc, n::Int)

    Clamp a single mode's Love number to a fixed multiple of the classical
    fluid (zero-rigidity) Love number limit for degree `n`.
    """
    function cap_lovenumber(k_val::precc, n::Int)::precc
        n = max(2, n)
        fluid_limit = 3.0 / (2.0 * (n - 1))
        re_max = 3.0 * fluid_limit
        im_max = 2.0 * fluid_limit
        return precc(clamp(real(k_val), -re_max, re_max), clamp(imag(k_val), -im_max, im_max))
    end


    """
        nonnegative_heating(E, r_fine)

    Return the total heating density `E` on the solver grid with negative values set to zero.

    Every dissipation channel (shear, compaction, Darcy) is non-negative for passive moduli, so negative values can only come
    from non-passive input moduli or round-off. They are reported (once the negative part exceeds 1e-6 of the integrated
    magnitude) instead of being flipped in sign, which would add heat that the Love number does not dissipate.
    """
    function nonnegative_heating(E::AbstractVector, r_fine::AbstractVector)::Vector{Float64}
        Ef = Float64.(E)
        dv = Float64.(r_fine[2:end]).^3 .- Float64.(r_fine[1:end-1]).^3
        neg = -sum(min.(Ef, 0.0) .* dv)
        tot = sum(abs.(Ef) .* dv)
        if tot > 0 && neg > 1e-6 * tot
            @warn "Negative tidal heating density on the solver grid ($(round(100 * neg / tot, sigdigits=3)) % of the integrated magnitude); set to zero." maxlog=10
        end
        return max.(Ef, 0.0)
    end


    """
        uniform_heating(omega, kn_T, radius, R, n) -> Vector{Float64}

    Heating profile of a 0D segment [W m^-3 per unit forcing, |U|^2 = 1]: the tidal work of its Love number `kn_T` at
    forcing frequency `omega`, spread uniformly per volume over the shells `radius` (from bottom to top of the segment).
    A 0D model does not resolve where in the segment the energy is dissipated; uniform per volume is its assumption.
    `R` is the planet radius at which `kn_T` is defined. Zero at zero frequency.
    """
    function uniform_heating(omega::Real, kn_T::Number, radius::AbstractVector, R::Real, n::Integer)::Vector{Float64}
        r = Float64.(radius)
        V = 4/3 * π * (r[end]^3 - r[1]^3)
        P = mode_power(n, omega, -imag(kn_T), 1.0, Float64(R))
        return fill(P / V, length(r) - 1)
    end


    """
        enforce_energy_conservation!(prf_slice, knms_T_slice, ω, R, dv_slice, nmk, map_μ_slice, map_κ_slice, map_l_slice, map_f_slice, map_d_slice)

    Enforce energy conservation by scaling the heating profile and global maps to match the expected bulk heating from the k Lovenumber.

    # Arguments
    - `prf_slice::Array{Float64,2}`         : Heating profile slice for the current segment.
    - `knms_T_slice::Array{ComplexF64,1}`   : Complex Tidal k2 Lovenumber slice for the current segment.
    - `ω::Array{Float64,1}`                 : Forcing frequency range.
    - `R::Float64`                          : Planet radius.
    - `dv_slice::Array{Float64,1}`          : Volume elements for the current segment.
    - `nmk::Vector{Tuple{Int, Int, Int}}`   : Vector of (n, m, k) tuples for each harmonnic mode.
    - `map_μ_slice::Array{Float64,4}`       : Global map slice for shear heating.
    - `map_κ_slice::Array{Float64,4}`       : Global map slice for bulk heating.
    - `map_l_slice::Array{Float64,4}`       : Global map slice for darcy heating.
    - `map_f_slice::Array{Float64,4}`       : Global map slice for frictional heating.
    - `map_d_slice::Array{Float64,4}`       : Global map slice for drag heating.
    """
    function enforce_energy_conservation!(prf_slice::SubArray{Float64,2}, knms_T_slice::SubArray{ComplexF64,1}, ω::Array{Float64,1}, R::Float64, dv_slice::Array{Float64,1}, nmk::Vector{Tuple{Int,Int,Int}}, map_μ_slice::SubArray{Float64,4}, map_κ_slice::SubArray{Float64,4}, map_l_slice::SubArray{Float64,4}, map_f_slice::SubArray{Float64,4}, map_d_slice::SubArray{Float64,4})
        # extract the first element (n_i) from each tuple in the nmk vector
        n_elements = getindex.(nmk, 1)

        # compute the prefactor
        prefactor = (2 .* reshape(n_elements, :, 1) .+ 1) .* R ./ (8π * G) .* ω
        
        # knms_T_slice is a 1D vector across frequencies
        norm_blk = - prefactor .* imag.(knms_T_slice)

        # compute the sum of the heating profile slice weighted by the volume elements
        slice_sum = sum(prf_slice .* dv_slice'; dims=2)
        
        # calculate ratio vector for all frequencies; a frequency without heating (e.g. a zero-frequency mode) stays zero
        ratio = ifelse.(slice_sum .> 0, norm_blk ./ slice_sum, 1.0)
        ratio_4d = reshape(ratio, :, 1, 1, 1)

        # apply updates directly to the views
        prf_slice    .*= ratio
        map_μ_slice  .*= ratio_4d
        map_κ_slice  .*= ratio_4d
        map_l_slice  .*= ratio_4d
        map_f_slice  .*= ratio_4d
        map_d_slice  .*= ratio_4d
    end


    """
        with_melt(above, y_T, y_L, k_T, h_T, k_L, h_L, ratio) -> (y, k_T, amplitude)

    Solution of a solid that its heat is computed from. Without a melt above (`above` is nothing) this is the tidal
    solution `y_T`, and the heat gets the factor `ratio` (planet radius over radius of the solid). With a melt,
    `above((k_T, h_T, k_L, h_L))` gives the amplitudes E of the tide and L of the load on the solid and its part in the
    Love number of the planet: the solution is E y_T + L y_L, and its heat needs no factor. h is the gravity at the top of
    the solid times the radial displacement for a unit potential.
    """
    function with_melt(above, y_T, y_L, k_T, h_T, k_L, h_L, ratio)
        above === nothing && return y_T, k_T, ratio
        E, L, k_part = above(ComplexF64.((k_T, h_T, k_L, h_L)))
        return E .* y_T .+ L .* y_L, k_part, 1.0
    end


    """
        run_solid0d(omega, μc, radius, mass_tot, R; n=2, above=nothing)

    Calculate kn Lovenumbers in the 0D solid, and its heating profile, uniform per volume (`uniform_heating`).

    # Arguments
    - `omega::Float64`                  : Forcing frequency [rad s^-1].
    - `μc::Array{precc,1}`              : Complex shear modulus profile of the segment at `omega` [Pa].
    - `radius::Array{prec,1}`           : Radial positions of layers, from core to surface.
    - `mass_tot::Float64`               : Mass enclosed by the top of the segment [kg].
    - `R_planet::prec`                  : Planet radius [m].
    
    # Keyword Arguments
    - `n::Int=2`                        : Power of the radial factor (goes with (r/a)^{n}, since r<<a only n=2 contributes significantly).
    - `above=nothing`                   : A melt above the solid (`with_melt`), or nothing.

    # Returns
    - `power_prf::Array{Float64,1}`     : Heating profile (W m^-3 per unit forcing), uniform per volume.
    - `kn_T::ComplexF64`                : Complex Tidal kn Lovenumber.
    - `kn_L::ComplexF64`                : Complex Load kn Lovenumber.
    """
    function run_solid0d( omega::Float64,
                        μc::Array{precc,1},
                        radius::Array{prec,1},
                        mass_tot::prec,
                        R_planet::prec;
                        n::Int64=2,
                        above=nothing
                        )::Tuple{Vector{Float64},ComplexF64,ComplexF64}

        # internal structure arrays
        μc = convert(Vector{precc}, μc)
        r  = convert(Vector{prec}, radius)

        # get mean complex shear modulus in segment
        μc_mean = solid0d.mean_cmu(μc, r)

        # surface properties
        R = maximum(r)  # Segment outer radius (m)

        # get kn Lovenumbers
        kn_T, kn_L, h_T, h_L = solid0d.compute_solid_lovenumbers(μc_mean, mass_tot, R, n)
        above === nothing || ((_, _, kn_T) = above((kn_T, h_T, kn_L, h_L)))

        return uniform_heating(omega, kn_T, r, R_planet, n), ComplexF64(kn_T), ComplexF64(kn_L)

    end


    """
        run_solid1d(omega, rho, radius, visc, shear, bulk, R, m_core, ρ_core, μ_core, κ_core; ncalc=2000, n=2, m=2, core="liquid", inertial_terms=false, optimize_scales=false, above=nothing)

    Use 1D solid tides model to calculate kn Lovenumbers, and compute 1D heating profile from strain tensor.
    This method ignores inertia effects, since they break the numerical stability.

    # Arguments
    - `omega::prec`                     : Forcing frequency range.
    - `rho::Array{prec,1}`              : Density profile of the planet.
    - `radius::Array{prec,1}`           : Radial positions of layers, from core to surface.
    - `visc::Array{prec,1}`             : Viscosity profile of the planet.
    - `μ_profile::Array{precc,1}`       : Complex shear modulus profile of the planet.
    - `bulk::Array{precc,1}`            : Complex bulk modulus profile of the planet.
    - `R::prec`                         : Planet radius.
    - `m_core::prec`                    : Core mass.
    - `ρ_core::prec`                    : Core density.
    - `μ_core::precc`                   : Core shear modulus.
    - `κ_core::precc`                   : Core bulk modulus.
    
    # Keyword Arguments
    - `ncalc::Int=2000`                 : Number of sublayers.
    - `n::Int=2`                        : Power of the radial factor (goes with (r/a)^{n}, since r<<a only n=2 contributes significantly).
    - `m::Int=2`                        : Harmonic of the true anomaly. m=2 corresponds to the semidiurnal tide, m=1 diurnal tide.
    - `core::String="liquid"`           : Core state, either "liquid" or "solid".
    - `inertial_terms::Bool=false`      : Whether to include inertial terms in the motion matrix. This is not recommended for the shooting method, as it can break numerical stability.
    - `optimize_scales::Bool=false`     : Whether to optimize non-dimensionalization scales.
    - `above=nothing`                   : A melt above the solid (`with_melt`), or nothing.

    # Returns
    - `power_prf::Array{Float64,1}`     : Heating profile.
    - `kn_T::ComplexF64`                : Complex Tidal kn Lovenumber.
    - `kn_L::ComplexF64`                : Complex Load kn Lovenumber.
    """
    function run_solid1d( omega::Float64,
                        rho::Array{prec,1},
                        radius::Array{prec,1},
                        visc::Array{prec,1},
                        shear::Array{precc,1},
                        bulk::Array{precc,1},
                        R::prec,
                        m_core::prec,
                        ρ_core::prec,
                        μ_core::precc,
                        κ_core::precc;
                        ncalc::Int=2000,
                        n::Int=2,
                        m::Int=2,
                        core::String="liquid",
                        inertial_terms::Bool=false,
                        optimize_scales::Bool=false,
                        above=nothing
                        )::Tuple{Array{Float64,1},ComplexF64,ComplexF64}

        # internal structure arrays.
        # first element is the innermost layer, last element is the outermost layer
        omega = prec(omega)
        ρ = convert(Vector{prec}, rho)
        r = convert(Vector{prec}, radius)
        η = convert(Vector{prec}, visc)
        μc = convert(Vector{precc},shear)
        κc = convert(Vector{precc},bulk)

        # subdivide input layers such that we have ~ncalc in total
        rr = solid1d.expand_layers(r, nr=convert(Int,div(ncalc,length(η))))

        # check for zero values in the expanded radius array
        if iszero.(rr) |> any
            throw(ArgumentError("Expanded radius array contains zero values. Check input radius and ncalc."))
        end

        # get gravity at each layer
        g = solid1d.get_g(rr, ρ, m_core)

        # total mass of the planet, as in the relaxation solvers: the mass scale of the non-dimensional equations
        _, M_tot = solid1d.common.get_g(r, ρ, m_core)

        # get non-dimensionalization scales
        if optimize_scales
            # values at the top of every layer; g holds one column of sub-layer radii per layer
            scales = solid1d.common.optimize_scales(r[2:end], ρ, g[end, :], μc, κc, omega, n, [r[end], M_tot, G])
        else
            scales = [r[end], M_tot, G] # default scales if not optimizing
        end

        # create grid
        grid = solid1d.define_spherical_grid(res, n, m)

        # get y-functions
        M, y1_4, S, scale = solid1d.compute_M(omega, rr, ρ, g, μc, κc, n, ρ_core, μ_core, κ_core, scales; core=core, inertial_terms=inertial_terms)
        # Tidal
        tidal_solution_T = solid1d.compute_y(rr, g, M, y1_4, n, S, scale; load=false)
        # Load
        tidal_solution_L = solid1d.compute_y(rr, g, M, y1_4, n, S, scale; load=true)
        
        # get kn tidal Love Number (complex-valued)
        kn_T = tidal_solution_T[5, end, end] - 1
        kn_L = tidal_solution_L[5, end, end] - 1
        
        g_top = g[end, end]
        y, kn_T, amplitude = with_melt(above, tidal_solution_T, tidal_solution_L, kn_T, g_top * tidal_solution_T[1, end, end],
                                       kn_L, g_top * tidal_solution_L[1, end, end], R / maximum(r))

        # Get profile power output (W m-3), converted to W/kg
        Eμ, Eκ = solid1d.get_heating_profile(y, rr, ρ, g, μc, κc, n, omega; grid=grid, lay=nothing)

        Eμ_tot, _ = Eμ   # shear       (W), (W/m3)
        Eκ_tot, _ = Eκ   # compaction  (W), (W/m3)

        # Renormalization factor
        power_prf = (Eμ_tot .+ Eκ_tot) .* amplitude # Compute total volumetric heating (W/m3)

        return Float64.(power_prf), ComplexF64(kn_T), ComplexF64(kn_L)
    end
    

    """
        run_solid1d_relax(omega, rho, radius, gravity, visc, shear, bulk, R, m_core, ρ_core, μ_core, κ_core; dr_min=300, dr_max=3000, n=2, m=2, core="liquid", inertial_terms=true, optimize_scales=false, patch=false, above=nothing)

    Use 1D solid tides model with relaxation method to calculate kn Lovenumbers, and compute 1D heating profile from strain tensor.
    This method includes inertia effects, but is more computationally expensive. 
    
    # Arguments
    - `omega::prec`                     : Forcing frequency range.
    - `rho::Array{prec,1}`              : Density profile of the planet.
    - `radius::Array{prec,1}`           : Radial positions of layers, from core to surface.
    - `gravity::Array{prec,1}`          : Gravity profile of the planet.
    - `visc::Array{prec,1}`             : Viscosity profile of the planet.
    - `shear::Array{precc,1}`           : Complex shear modulus profile of the planet.
    - `bulk::Array{precc,1}`            : Complex bulk modulus profile of the planet.
    - `R::prec`                         : Planet radius.
    - `m_core::prec`                    : Core mass.
    - `ρ_core::prec`                    : Core density.
    - `μ_core::precc`                   : Core shear modulus.
    - `κ_core::precc`                   : Core bulk modulus.

    # Keyword Arguments
    - `dr_min::Int=300`                 : Minimum layer thickness in m.
    - `dr_max::Int=3000`                : Maximum layer thickness in m.
    - `n::Int=2`                        : Power of the radial factor (goes with (r/a)^{n}, since r<<a only n=2 contributes significantly).
    - `m::Int=2`                        : Harmonic of the true anomaly. m=2 corresponds to the semidiurnal tide, m=1 diurnal tide.
    - `core::String="liquid"`           : Core state, either "liquid", "solid", or "inertial".
    - `inertial_terms::Bool=true`       : Whether to include inertial terms in the motion matrix.
    - `optimize_scales::Bool=false`     : Whether to optimize non-dimensionalization scales.
    - `patch::Bool=false`               : Whether to insert an infinitesimal solid shell around the core. This patches an issue where y2 and y4 become decoupled and cause the solution to diverge in fluid layers.
    - `above=nothing`                   : A melt above the solid (`with_melt`), or nothing.

    # Returns
    - `power_prf::Array{Float64,1}`     : Heating profile.
    - `Eμ_glb_itp::Array{prec,4}`       : Heating map (colatitude, longitude, radius).
    - `Eκ_glb_itp::Array{prec,4}`       : Heating map (colatitude, longitude, radius).
    - `kn_T::ComplexF64`                : Complex Tidal kn Lovenumber.
    - `kn_L::ComplexF64`                : Complex Load kn Lovenumber.
    """
    function run_solid1d_relax( omega::Float64,
                        rho::Array{prec,1},
                        radius::Array{prec,1},
                        gravity::Array{prec,1},
                        visc::Array{prec,1},
                        shear::Array{precc,1},
                        bulk::Array{precc,1},
                        R::prec,
                        m_core::prec,
                        ρ_core::prec,
                        μ_core::precc,
                        κ_core::precc;
                        dr_min::Int=300,
                        dr_max::Int=3000,
                        n::Int=2,
                        m::Int=2,
                        core::String="liquid",
                        inertial_terms::Bool=true,
                        optimize_scales::Bool=false,
                        patch::Bool=false,
                        above=nothing
                        )::Tuple{Array{Float64,1},Array{Float64, 3},Array{Float64, 3},ComplexF64,ComplexF64}

        # convert inputs
        ω = prec(omega)
        ρ = convert(Vector{prec}, rho)
        r = convert(Vector{prec}, radius)
        g = convert(Vector{prec}, gravity)
        η = convert(Vector{prec}, visc)
        μc = convert(Vector{precc}, shear)
        κc = convert(Vector{precc}, bulk)

        # resample profiles onto new grid
        r_grid, ρ, η, μc, κc, g_grid, M_tot = solid1d_relax.resample_profiles(r, ρ, η, μc, κc, m_core, dr_min, dr_max)

        # use cell centers
        r_centers = 0.5 .* (r_grid[1:end-1] .+ r_grid[2:end])

        # check for zero values in the expanded radius array
        if iszero.(r_centers) |> any
            throw(ArgumentError("Expanded radius array contains zero values. Check input radius and ncalc."))
        end

        # get non-dimensionalization scales
        if optimize_scales
            scales = solid1d_relax.common.optimize_scales(r[2:end], ρ, g, μc, κc, ω, n, [r[end], M_tot, G])
        else
            scales = [r[end], M_tot, G] # default scales if not optimizing
        end

        # define angular grid
        SphericalGrid = solid1d_relax.define_spherical_grid(res, n, m)

        # solve y functions across grid
        y_t, y_l = solid1d_relax.compute_y(r_centers, ρ, g_grid, μc, κc, ω, n, ρ_core, μ_core, κ_core, scales; core=core, inertial_terms=inertial_terms, patch=patch, full_load=above !== nothing,
            svd_floor=above === nothing ? 1e-8 : 0.0)      # a floor makes h, k', h' of a soft surface layer too small

        # Love numbers
        kn_T = y_t[5, end] - 1
        kn_L = y_l[5, end] - 1
        y_t, kn_T, scale_factor = with_melt(above, y_t, y_l, kn_T, g_grid[end] * y_t[1, end], kn_L, g_grid[end] * y_l[1, end],
                                            R / maximum(r))

        # heating profile
        Eμ_tot, Eκ_tot = solid1d_relax.get_heating_profile(
            y_t, r_grid, ρ, g_grid, μc, κc, n, ω, SphericalGrid
        )

        Eμ_glb, Eκ_glb = solid1d_mush_relax.get_heating_map(
            y_t, r_grid, ρ, g_grid, μc, κc, n, ω, SphericalGrid
        )

        power_prf = nonnegative_heating(Eμ_tot .+ Eκ_tot, r_grid)

        # volume-average from the solver grid back onto the original layers (conserves the integrated heating)
        power_prf = cell_average(r_grid, power_prf, r) .* scale_factor

        # same for the global maps, column by column
        Eμ_glb_itp = cell_average_map(r_grid, Eμ_glb, r) .* scale_factor
        Eκ_glb_itp = cell_average_map(r_grid, Eκ_glb, r) .* scale_factor

        return power_prf, Eμ_glb_itp, Eκ_glb_itp, kn_T, kn_L
    end
    

    """
        run_solid1d_mush(omega, rho, rho_liq, radius, visc, shear, bulk, bulkd, phi, alpha, perm, R, m_core, ρ_core, μ_core, κ_core; ncalc=2000, n=2, m=2, core="liquid", inertial_terms=false, visc_l=1e2, bulk_l=1e9, bulk_liq=nothing, porosity_thresh=1e-5, optimize_scales=false, above=nothing)

    Use 1D solid tides model with mush interface to calculate kn Lovenumbers, and compute 1D heating profile from strain tensor.

    # Arguments
    - `omega::Float64`                  : Forcing frequency range.
    - `rho::Array{prec,1}`              : Bulk density from core to surface [kg/m³].
    - `rho_liq::Array{prec,1}`          : Intrinsic melt density [kg/m³].
    - `radius::Array{prec,1}`           : Radial positions of layers, from core to surface.
    - `visc::Array{prec,1}`             : Viscosity profile of the planet.
    - `shear::Array{precc,1}`           : Complex shear modulus profile of the planet.
    - `bulk::Array{precc,1}`            : Complex bulk modulus profile of the planet.
    - `bulkd::Array{precc,1}`           : Complex drained bulk modulus profile of the planet.
    - `phi::Array{prec,1}`              : Porosity: melt volume fraction [-].
    - `alpha::Array{precc,1}`           : Biot's modulus profile of the planet.
    - `perm::Array{prec,1}`             : Darcy permeability [m²].
    - `R::prec`                         : Planet radius.
    - `m_core::prec`                    : Core mass.
    - `ρ_core::prec`                    : Core density.
    - `μ_core::precc`                   : Core shear modulus.
    - `κ_core::precc`                   : Core bulk modulus.

    # Keyword Arguments
    - `ncalc::Int=2000`                 : Number of sublayers.
    - `n::Int=2`                        : Power of the radial factor (goes with (r/a)^{n}, since r<<a only n=2 contributes significantly).
    - `m::Int=2`                        : Harmonic of the true anomaly. m=2 corresponds to the semidiurnal tide, m=1 diurnal tide.
    - `core::String="liquid"`           : Core state, either "liquid" or "solid".
    - `inertial_terms::Bool=false`      : Whether to include inertial terms in the motion matrix. This is not recommended for the shooting method, as it can break numerical stability.
    - `visc_l::Float64=1e2`             : Liquid viscosity.
    - `bulk_l::Float64=1e9`             : Liquid bulk modulus.
    - `bulk_liq=nothing`                : Liquid bulk modulus per layer [Pa]; replaces `bulk_l` when given.
    - `porosity_thresh::Float64=1e-5`   : Porosity threshold, below this value no mush.
    - `optimize_scales::Bool=false`     : Whether to optimize non-dimensionalization scales.
    - `above=nothing`                   : A melt above the solid (`with_melt`), or nothing.

    # Returns
    - `power_prf::Array{Float64,1}`     : Heating profile.
    - `kn_T::ComplexF64`                : Complex Tidal kn Lovenumber.
    - `kn_L::ComplexF64`                : Complex Load kn Lovenumber.
    """
    function run_solid1d_mush( omega::Float64,
                        rho::Array{prec,1},
                        rho_liq::Array{prec,1},
                        radius::Array{prec,1},
                        visc::Array{prec,1},
                        shear::Array{precc,1},
                        bulk::Array{precc,1},
                        bulkd::Array{precc,1},
                        phi::Array{prec,1},
                        alpha::Array{precc,1},
                        perm::Array{prec,1},
                        R::prec,
                        m_core::prec,
                        ρ_core::prec,
                        μ_core::precc,
                        κ_core::precc;
                        ncalc::Int=2000,
                        n::Int=2,
                        m::Int=2,
                        core::String="liquid",
                        visc_l::Float64=1e2,
                        bulk_l::Float64=1e9,
                        bulk_liq::Union{Nothing,AbstractVector}=nothing,
                        porosity_thresh::Float64=1e-5,
                        inertial_terms::Bool=false,
                        optimize_scales::Bool=false,
                        above=nothing
                        )::Tuple{Array{Float64,1},ComplexF64,ComplexF64}

        # internal structure arrays.
        # first element is the innermost layer, last element is the outermost layer
        omega = prec(omega)
        ρ  = copy(convert(Vector{prec}, rho))
        r  = copy(convert(Vector{prec}, radius))
        η  = copy(convert(Vector{prec}, visc))
        μc = copy(convert(Vector{precc}, shear))
        κs = copy(convert(Vector{precc}, bulk))
        κd = copy(convert(Vector{precc}, bulkd))
        ϕ  = copy(convert(Vector{prec}, phi))
        α  = copy(convert(Vector{precc}, alpha))
        k  = copy(convert(Vector{prec}, perm))
        ρl = common.melt_densities(ρ, ϕ, rho_liq)
        common.check_permeability(k, length(ρ))

        # allocate zero arrays with same length and precision as r
        κl = zeros(prec, length(r))
        ηl = zeros(prec, length(r))

        # implicitely the mush interface occurs at the top of the solid
        # the mush layer index is therefore
        ii = length(ϕ)

        # update the liquid arrays: melt bulk modulus of the mush layer from the profile, else the scalar bulk_l
        κl[ii] = bulk_liq === nothing ? prec(bulk_l) : prec(bulk_liq[ii])   # liquid bulk modulus
        ηl[ii] = prec(visc_l)   # liquid viscosity

        # mush layer below the porosity threshold: non-porous, with the undrained (Gassmann) modulus
        if ϕ[ii] < porosity_thresh || iszero(ϕ[ii]) || iszero(k[ii])
            κs[ii] = κd[ii] = solid1d_mush.common.gassmann(κd[ii], κs[ii], κl[ii], ϕ[ii]); α[ii] = 0
            ϕ[ii] = 0
        end

        # set porosity to zero outside mush region (otherwise code cannot solve system)
        ϕ[1:ii-1]   .= 0.0      # zero below ii
        # The shooting method limits the surface melt volume fraction to 0.3 for stability.
        ϕ[ii] = min(ϕ[ii], 0.3)

        # subdivide input layers such that we have ~ncalc in total
        rr = solid1d_mush.expand_layers(r, nr=convert(Int,div(ncalc,length(η))))

        # check for zero values in the expanded radius array
        if iszero.(rr) |> any
            throw(ArgumentError("Expanded radius array contains zero values. Check input radius and ncalc."))
        end

        # get gravity at each layer
        g = solid1d_mush.get_g(rr, ρ, m_core)

        # total mass of the planet, as in the relaxation solvers: the mass scale of the non-dimensional equations
        _, M_tot = solid1d_mush.common.get_g(r, ρ, m_core)

        # get non-dimensionalization scales
        if optimize_scales
            # values at the top of every layer, with the one-phase matrix: only the mush layer is two-phase here, and the
            # two-phase matrix is singular in the layers without melt
            scales = solid1d_mush.common.optimize_scales(r[2:end], ρ, g[end, :], μc, κs, omega, n, [r[end], M_tot, G])
        else
            scales = [r[end], M_tot, G] # default scales if not optimizing
        end

        # create grid
        grid = solid1d_mush.define_spherical_grid(res, n, m)

        # get y-functions
        M, y1_4, S, scale = solid1d_mush.compute_M(omega, rr, ρ, g, μc, κs, ρl, κl, κd, α, ηl, ϕ, k, n, ρ_core, μ_core, κ_core, scales; core=core, inertial_terms=inertial_terms)
        #   Tidal
        tidal_solution_T = solid1d_mush.compute_y(rr, g, M, y1_4, n, S, scale; load=false)
        #   Load
        tidal_solution_L = solid1d_mush.compute_y(rr, g, M, y1_4, n, S, scale; load=true)

        # get kn tidal Love Number (complex-valued)
        kn_T = tidal_solution_T[5, end, end] - 1
        kn_L = tidal_solution_L[5, end, end] - 1

        g_top = g[end, end]
        y, kn_T, amplitude = with_melt(above, tidal_solution_T, tidal_solution_L, kn_T, g_top * tidal_solution_T[1, end, end],
                                       kn_L, g_top * tidal_solution_L[1, end, end], R / maximum(r))

        # Get profile power output (W m-3), converted to W/kg
        Eμ, Eκ, El = solid1d_mush.get_heating_profile(y,
                               rr, ρ, g, μc, κs,
                               omega, ρl, κl, κd, 
                               α, ηl, ϕ, k, n; grid=grid)

        Eμ_tot, _ = Eμ   # shear       (W), (W/m3)
        Eκ_tot, _ = Eκ   # compaction  (W), (W/m3)
        El_tot, _ = El   # fluid       (W), (W/m3)

        # Renormalization factor
        power_prf = (Eμ_tot .+ Eκ_tot .+ El_tot) .* amplitude # Compute total volumetric heating (W/m3)

        return Float64.(power_prf), ComplexF64(kn_T), ComplexF64(kn_L)
    end


    """
        run_solid1d_mush_relax(omega, rho, rho_liq, radius, gravity, visc, shear, bulk, bulkd, phi, alpha, perm, R, m_core, ρ_core, μ_core, κ_core; dr_min=300, dr_max=3000, n=2, m=2, core="liquid", inertial_terms=true, visc_l=1e2, bulk_l=1e9, bulk_liq=nothing, porosity_thresh=1e-5, optimize_scales=false, patch=false, above=nothing)

    Use 1D solid tides model with relaxation method to calculate kn Lovenumbers, and compute 1D heating profile from strain tensor.
    This method includes inertia effects, but is more computationally expensive. 
    
    # Arguments
    - `omega::prec`                     : Forcing frequency range.
    - `rho::Array{prec,1}`              : Bulk density from core to surface [kg/m³].
    - `rho_liq::Array{prec,1}`          : Intrinsic melt density [kg/m³].
    - `radius::Array{prec,1}`           : Radial positions of layers, from core to surface.
    - `gravity::Array{prec,1}`          : Gravity profile of the planet.
    - `visc::Array{prec,1}`             : Viscosity profile of the planet.
    - `shear::Array{precc,1}`           : Complex shear modulus profile of the planet.
    - `bulk::Array{precc,1}`            : Complex bulk modulus profile of the planet.
    - `bulkd::Array{precc,1}`           : Complex drained bulk modulus profile of the planet.
    - `phi::Array{prec,1}`              : Porosity: melt volume fraction [-].
    - `alpha::Array{precc,1}`           : Biot's modulus profile of the planet.
    - `perm::Array{prec,1}`             : Darcy permeability [m²].
    - `R::prec`                         : Planet radius.
    - `m_core::prec`                    : Core mass.
    - `ρ_core::prec`                    : Core density.
    - `μ_core::precc`                   : Core shear modulus.
    - `κ_core::precc`                   : Core bulk modulus.

    # Keyword Arguments
    - `dr_min::Int=300`                 : Minimum layer thickness in m.
    - `dr_max::Int=3000`                : Maximum layer thickness in m.
    - `n::Int=2`                        : Power of the radial factor (goes with (r/a)^{n}, since r<<a only n=2 contributes significantly).
    - `m::Int=2`                        : Harmonic of the true anomaly. m=2 corresponds to the semidiurnal tide, m=1 diurnal tide.
    - `core::String="liquid"`           : Core state, either "liquid", "solid", or "inertial".
    - `inertial_terms::Bool=true`       : Whether to include inertial terms in the motion matrix.
    - `visc_l::Float64=1e2`             : Liquid viscosity.
    - `bulk_l::Float64=1e9`             : Liquid bulk modulus.
    - `bulk_liq=nothing`                : Liquid bulk modulus per layer [Pa]; replaces `bulk_l` when given.
    - `porosity_thresh::Float64=1e-5`   : Porosity threshold, below this value no mush.
    - `optimize_scales::Bool=false`     : Whether to optimize non-dimensionalization scales.
    - `patch::Bool=false`               : Whether to insert an infinitesimal solid shell around the core. This patches an issue where y2 and y4 become decoupled and cause the solution to diverge in fluid layers.
    - `above=nothing`                   : A melt above the solid (`with_melt`), or nothing.

    # Returns
    - `power_prf::Array{prec,1}`        : Heating profile.
    - `Eμ_glb_itp::Array{prec,4}`       : Heating map (colatitude, longitude, radius).
    - `Eκ_glb_itp::Array{prec,4}`       : Heating map (colatitude, longitude, radius).
    - `El_glb_itp::Array{prec,4}`       : Heating map (colatitude, longitude, radius).
    - `kn_T::precc`                     : Complex Tidal kn Lovenumber.
    - `kn_L::precc`                     : Complex Load kn Lovenumber.
    """
    function run_solid1d_mush_relax( omega::Float64,
                        rho::Array{prec,1},
                        rho_liq::Array{prec,1},
                        radius::Array{prec,1},
                        gravity::Array{prec,1},
                        visc::Array{prec,1},
                        shear::Array{precc,1},
                        bulk::Array{precc,1},
                        bulkd::Array{precc,1},
                        phi::Array{prec,1},
                        alpha::Array{precc,1},
                        perm::Array{prec,1},
                        R::prec,
                        m_core::prec,
                        ρ_core::prec,
                        μ_core::precc,
                        κ_core::precc;
                        dr_min::Int=300,
                        dr_max::Int=3000,
                        n::Int=2,
                        m::Int=2,
                        core::String="liquid",
                        inertial_terms::Bool=true,
                        visc_l::Float64=1e2,
                        bulk_l::Float64=1e9,
                        bulk_liq::Union{Nothing,AbstractVector}=nothing,
                        porosity_thresh::Float64=1e-5,
                        optimize_scales::Bool=false,
                        patch::Bool=false,
                        above=nothing
                        )::Tuple{Array{Float64,1},Array{Float64, 3},Array{Float64, 3},Array{Float64, 3},ComplexF64,ComplexF64}

        # internal structure arrays.
        # first element is the innermost layer, last element is the outermost layer
        ω  = prec(omega)
        ρ  = copy(convert(Vector{prec}, rho))
        r  = copy(convert(Vector{prec}, radius))
        g  = convert(Vector{prec}, gravity)
        η  = copy(convert(Vector{prec}, visc))
        μc = copy(convert(Vector{precc}, shear))
        κs = copy(convert(Vector{precc}, bulk))
        κd = copy(convert(Vector{precc}, bulkd))
        ϕ  = copy(convert(Vector{prec}, phi))
        α  = copy(convert(Vector{precc}, alpha))
        k  = copy(convert(Vector{prec}, perm))
        ρl = common.melt_densities(ρ, ϕ, rho_liq)
        common.check_permeability(k, length(ρ))
        
        # allocate and fill arrays: melt bulk modulus per layer from the profile, else the scalar bulk_l
        κl = bulk_liq === nothing ? fill(prec(bulk_l), length(r)) : prec.(vcat(bulk_liq, bulk_liq[end]))

        # porosity threshold: a layer below it is solved as non-porous, with the undrained (Gassmann) modulus 
        nopore = (ϕ .< porosity_thresh) .| iszero.(ϕ) .| iszero.(k)
        for i in findall(nopore)
            Ku = solid1d_mush_relax.common.gassmann(κd[i], κs[i], κl[i], ϕ[i])
            κs[i] = Ku; κd[i] = Ku; α[i] = 0.0
        end
        ϕ[nopore] .= 0.0
        k[nopore] .= 0.0
        ηl = fill(prec(visc_l), length(r))
        
        # resample profiles onto new grid
        r_grid, ρ, ρl, η, μc, κs, κl, κd, α, ηl, ϕ, k, g_grid, M_tot = solid1d_mush_relax.resample_profiles(r, ρ, ρl, η, μc, κs, κl, κd, α, ηl, ϕ, k, m_core, dr_min, dr_max)

        # use cell centers
        r_centers = 0.5 .* (r_grid[1:end-1] .+ r_grid[2:end])

        if any(iszero, r_centers)
            throw(ArgumentError("Expanded radius array contains zero values. Check input radius and ncalc."))
        end

        if optimize_scales
            # the end cells of each layer are enough: all cells cost 100 times more and give the same k
            lay = [clamp(searchsortedfirst(r, x) - 1, 1, length(rho)) for x in r_centers]   # input layer of each cell
            q = findall(i -> i in (1, length(lay)) || lay[i-1] != lay[i+1], eachindex(lay))
            scales = common.optimize_scales(getindex.((r_centers, ρ, ρl, g_grid, μc, κs, κl, κd, α, ηl, ϕ, k), Ref(q))..., ω, n, [r[end], M_tot, G]; inertial_terms)
        else
            scales = [r[end], M_tot, G] # default scales if not optimizing
        end

        # define angular grid
        SphericalGrid = solid1d_mush_relax.define_spherical_grid(res, n, m)
        
        # solve y functions across grid
        y_t, y_l = solid1d_mush_relax.compute_y(r_centers, ρ, g_grid, μc, κs, ω, ρl, κl, κd, α, ηl, ϕ, k, n, ρ_core, μ_core, κ_core, scales; core=core, inertial_terms=inertial_terms, patch=patch, full_load=above !== nothing,
            svd_floor=above === nothing ? 1e-8 : 0.0)      # a floor makes h, k', h' of a soft surface layer too small

        # Love numbers
        kn_T = y_t[5, end] - 1
        kn_L = y_l[5, end] - 1
        y_t, kn_T, scale_factor = with_melt(above, y_t, y_l, kn_T, g_grid[end] * y_t[1, end], kn_L, g_grid[end] * y_l[1, end],
                                            R / maximum(r))

        # heating profile
        Eμ_tot, Eκ_tot, El_tot = solid1d_mush_relax.get_heating_profile(
            y_t, r_grid, ρ, g_grid, μc, κs, ω, ρl, κl, κd, α, ηl, ϕ, k, n, SphericalGrid
        )

        Eμ_glb, Eκ_glb, El_glb = solid1d_mush_relax.get_heating_map(
            y_t, r_grid, ρ, g_grid, μc, κs, ω, ρl, κl, κd, α, ηl, ϕ, k, n, SphericalGrid
        )

        power_prf = nonnegative_heating(Eμ_tot .+ Eκ_tot .+ El_tot, r_grid)

        # volume-average from the solver grid back onto the original layers (conserves the integrated heating)
        power_prf = cell_average(r_grid, power_prf, radius) .* scale_factor

        # same for the global maps, column by column
        Eμ_glb_itp = cell_average_map(r_grid, Eμ_glb, radius) .* scale_factor
        Eκ_glb_itp = cell_average_map(r_grid, Eκ_glb, radius) .* scale_factor
        El_glb_itp = cell_average_map(r_grid, El_glb, radius) .* scale_factor

        return power_prf, Eμ_glb_itp, Eκ_glb_itp, El_glb_itp, kn_T, kn_L
    end


    """
        run_solid1d_relax(omega, rho, radius, gravity, visc, shear, bulk, R, m_core, ρ_core, μ_core, κ_core; dr_min=300, dr_max=3000, n=2, m=2, core="liquid", optimize_scales=false, patch=false, above=nothing)

    Use 1D solid tides model with relaxation method to calculate kn Lovenumbers, and compute 1D heating profile from strain tensor.
    This method includes inertia effects, but is more computationally expensive. 
    
    # Arguments
    - `omega::prec`                     : Forcing frequency range.
    - `rho::Array{prec,1}`              : Density profile of the planet.
    - `radius::Array{prec,1}`           : Radial positions of layers, from core to surface.
    - `gravity::Array{prec,1}`          : Gravity profile of the planet.
    - `visc::Array{prec,1}`             : Viscosity profile of the planet.
    - `shear::Array{precc,1}`           : Complex shear modulus profile of the planet.
    - `bulk::Array{precc,1}`            : Complex bulk modulus profile of the planet.
    - `R::prec`                         : Planet radius.
    - `m_core::prec`                    : Core mass.
    - `ρ_core::prec`                    : Core density.
    - `μ_core::precc`                   : Core shear modulus.
    - `κ_core::precc`                   : Core bulk modulus.

    # Keyword Arguments
    - `dr_min::Int=300`                 : Minimum layer thickness in m.
    - `dr_max::Int=3000`                : Maximum layer thickness in m.
    - `n::Int=2`                        : Power of the radial factor (goes with (r/a)^{n}, since r<<a only n=2 contributes significantly).
    - `m::Int=2`                        : Harmonic of the true anomaly. m=2 corresponds to the semidiurnal tide, m=1 diurnal tide.
    - `core::String="liquid"`           : Core state, either "liquid", "solid", or "inertial".
    - `optimize_scales::Bool=false`     : Accepted as by the other models, without effect: the default scales are used.
    - `patch::Bool=false`               : Whether to insert an infinitesimal solid shell around the core. This patches an issue where y2 and y4 become decoupled and cause the solution to diverge in fluid layers.
    - `above=nothing`                   : A melt above the solid (`with_melt`), or nothing.

    # Returns
    - `kn_T::ComplexF64`                : Complex Tidal kn Lovenumber.
    - `kn_L::ComplexF64`                : Complex Load kn Lovenumber.
    """
    function run_solid1d_equil_relax( omega::Float64,
                        rho::Array{prec,1},
                        radius::Array{prec,1},
                        gravity::Array{prec,1},
                        visc::Array{prec,1},
                        shear::Array{precc,1},
                        bulk::Array{precc,1},
                        R::prec,
                        m_core::prec,
                        ρ_core::prec,
                        μ_core::precc,
                        κ_core::precc;
                        dr_min::Int=300,
                        dr_max::Int=3000,
                        n::Int=2,
                        m::Int=2,
                        core::String="liquid",
                        optimize_scales::Bool=false,
                        patch::Bool=false,
                        above=nothing
                        )::Tuple{ComplexF64,ComplexF64}

        # convert inputs
        ω = prec(omega)
        ρ = convert(Vector{prec}, rho)
        r = convert(Vector{prec}, radius)
        g = convert(Vector{prec}, gravity)
        η = convert(Vector{prec}, visc)
        μc = convert(Vector{precc}, shear)
        κc = convert(Vector{precc}, bulk)

        # resample profiles onto new grid
        r_grid, ρ, η, μc, κc, g_grid, M_tot = solid1d_equil_relax.resample_profiles(r, ρ, η, μc, κc, m_core, dr_min, dr_max)

        # use cell centers
        r_centers = 0.5 .* (r_grid[1:end-1] .+ r_grid[2:end])

        # check for zero values in the expanded radius array
        if iszero.(r_centers) |> any
            throw(ArgumentError("Expanded radius array contains zero values. Check input radius and ncalc."))
        end
        
        # default scales, also with optimize_scales: that minimises the condition number of the 6x6 matrix of the
        # viscoelastic problem, which this model does not use and which is singular here (zero relaxed shear modulus)
        scales = [r[end], M_tot, G]

        # solve y functions across grid
        y_t, y_l = solid1d_equil_relax.compute_y(r_centers, ρ, g_grid, μc, κc, ω, n, ρ_core, μ_core, κ_core, scales; core=core, patch=patch)

        # Love numbers
        kn_T = y_t[5, end] - 1
        kn_L = y_l[5, 1]   - 1
        above === nothing || ((_, _, kn_T) = above((kn_T, g_grid[end] * y_t[1, end], kn_L, g_grid[end] * y_l[1, 1])))

        return kn_T, kn_L
    end


    """
        run_fluid0d(omega, rho, radius, ρ_ratio, R; n=2, sigma_R=1e-3, g_top=nothing, below=nothing)

    Calculate kn Lovenumbers in the 0D fluid, and its heating profile, uniform per volume (`uniform_heating`).

    # Arguments
    - `omega::Float64`                  : Forcing frequency.
    - `rho::Array{prec,1}`              : Density profile of the planet.
    - `radius::Array{prec,1}`           : Radial positions of layers, from core to surface.
    - `ρ_ratio::prec`                   : Mean density of the fluid layer over the mean density enclosed by its outer radius (1 for a homogeneous body).
    - `R_planet::prec`                  : Planet radius [m].
    
    # Keyword Arguments
    - `n::Int=2`                        : Power of the radial factor (goes with (r/a)^{n}, since r<<a only n=2 contributes significantly).
    - `sigma_R::Float64=1e-3`           : Rayleigh drag coefficient.
    - `g_top::Union{Nothing,Float64}=nothing` : Gravitational acceleration at the top of the fluid segment (m/s^2), 
    - `below=nothing`                   : A solid below the melt: gives the part of the melt in the tidal Love number for a friction rate, or nothing.

    # Returns
    - `power_prf::Array{Float64,1}`     : Heating profile (W m^-3 per unit forcing), uniform per volume.
    - `kn_T::ComplexF64`                : Complex Tidal kn Lovenumber.
    - `kn_L::ComplexF64`                : Complex Load kn Lovenumber.
    """
    function run_fluid0d( omega::Float64,
                        rho::Array{prec,1},
                        radius::Array{prec,1},
                        ρ_ratio::prec,
                        R_planet::prec;
                        n::Int64=2,
                        sigma_R::Float64=1e-3,
                        g_top::Union{Nothing,Float64}=nothing,
                        below=nothing
                        )::Tuple{Vector{Float64},ComplexF64,ComplexF64}

        # internal structure arrays
        ρ = convert(Vector{prec}, rho)
        r = convert(Vector{prec}, radius)

        # surface properties
        R = maximum(r)  # Segment outer radius (m)
        # Surface gravity (m/s^2): the shallow-water wave speed sqrt(g H) needs the
        # gravity at the ocean surface, set by all mass below it, not only the
        # segment's own shells (legacy fallback when g_top is not supplied).
        g = g_top === nothing ? G * sum(4/3 * π * (r[2:end].^3 .- r[1:end-1].^3) .* ρ[1:end]) / R^2 : prec(g_top)

        # fluid magma ocean bottom and height
        r_b = r[1]
        H_magma = r[end] - r_b
             
        # get kn Lovenumbers
        kn_T, kn_L = below === nothing ? fluid0d.compute_fluid_lovenumbers(omega, R, H_magma, g, ρ_ratio, n, sigma_R) :
                                         (below(sigma_R), 0.)

        return uniform_heating(omega, kn_T, r, R_planet, n), ComplexF64(kn_T), ComplexF64(kn_L)

    end


    """
        run_fluid1d(omega, rho, radius, visc, ρ_ratio, P_b, R; n=2, sigma_R=1e-3, sigma_inf=1e-7, sigma_R_prf="uniform", H_R=1e3, efficiency=0.3, visc_l=1e2, g_top=nothing, below=nothing)

    Compute tidal heating profile and Love numbers for a 1D fluid model. The radial structure is defined by the density and 
    viscosity profiles, and the heating at the lower interface. The model includes Rayleigh drag at the interface and in the
    fluid interior. The users can specify the drag profile type and scale height. The function returns the heating profile,
    heating maps for different heating mechanisms, and the tidal and load Love numbers.

    # Arguments
    - `omega::Float64`                  : Forcing frequency
    - `rho::Vector{prec}`               : Density profile
    - `radius::Vector{prec}`            : Radial grid (core → surface)
    - `visc::Vector{prec}`              : Viscosity profile
    - `ρ_ratio::prec`                   : Mean density of the fluid layer over the mean density enclosed by its outer radius (1 for a homogeneous body).
    - `P_b::Vector{<:AbstractMatrix{Float64}}`: Heating at lower interface
    - `R::prec`                         : Planet radius

    # Keyword Arguments
    - `n::Int=2`                        : Radial power (dominant term n=2)
    - `sigma_R::Float64=1e-3`           : Rayleigh drag at interface
    - `sigma_inf::Float64=1e-7`         : Drag in fluid interior
    - `sigma_R_prf::String="uniform"`   : Drag profile type
    - `H_R::Float64=1e3`                : Drag scale height
    - `efficiency::Float64=0.3`         : Interface efficiency factor
    - `visc_l::Float64=1e2`             : Liquid viscosity
    - `g_top::Union{Nothing,Float64}=nothing` : Gravity at the top of the fluid segment, forwarded to `run_fluid0d`.
    - `below=nothing`                   : A solid below the melt: gives the part of the melt in the tidal Love number for a friction rate, or nothing.

    # Returns
    - `power_prf::Vector{Float64}`      : Heating profile
    - `map_μ::Array{Float64,3}`         : Shear heating map (colatitude, longitude, radius)
    - `map_κ::Array{Float64,3}`         : Compaction heating map (colatitude, longitude, radius)
    - `map_l::Array{Float64,3}`         : Darcy heating map (colatitude, longitude, radius)
    - `map_f::Array{Float64,3}`         : Friction heating map (colatitude, longitude, radius)
    - `map_d::Array{Float64,3}`         : Drag heating map (colatitude, longitude, radius)
    - `kn_T::ComplexF64`                : Tidal Love number
    - `kn_L::ComplexF64`                : Load Love number
    """
    function run_fluid1d(   omega::Float64,
                            rho::Vector{prec},
                            radius::Vector{prec},
                            visc::Vector{prec},
                            ρ_ratio::prec,
                            P_b::Vector{<:AbstractMatrix{Float64}},
                            R::prec;
                            n::Int = 2,
                            sigma_R::Float64 = 1e-3,
                            sigma_inf::Float64 = 1e-7,
                            sigma_R_prf::String = "uniform",
                            H_R::Float64 = 1e3,
                            efficiency::Float64 = 0.3,
                            visc_l::Float64 = 1e2,
                            g_top::Union{Nothing,Float64} = nothing,
                            below = nothing
                        )::Tuple{Vector{Float64},Array{Float64,3},Array{Float64,3},Array{Float64,3},Array{Float64,3},Array{Float64,3}, ComplexF64, ComplexF64}

        r = convert(Vector{prec}, radius)
        
        Nz = length(r) - 1
        
        # determine angular mean of a lat/lon map (for anisotropic maps)
        weight = reshape(sin.(lat_vals), :, 1)
        angular_mean(M::AbstractMatrix) = sum(weight .* M .* dres^2)

        # build isotropic map (for `fluid1d` output) from a 1D radial profile
        function isotropic_map(target::Vector{Float64})
            out = zeros(Float64, nlats, nlons, Nz)
            for i in 1:Nz
                out[:, :, i] .= target[i] ./ Ω_total
            end
            return out
        end

        # build anisotropic map with optional depth weight profile
        function propagate_map(base::AbstractMatrix{Float64}, profile::Vector{Float64} = ones(Nz))
            out = zeros(Float64, nlats, nlons, Nz)
            for i in 1:Nz
                out[:, :, i] .= base .* profile[i]
            end
            return out
        end

        # determine shell volumes (explicitly cast geometric dimensions derived from `r` to Float64)
        Vs  = Float64((4/3) * π * (r[end]^3 - r[1]^3))
        dVs = Float64.((4/3) * π .* (r[2:end].^3 .- r[1:end-1].^3))

        # compute kn Lovenumbers for the fluid layer with Rayleigh drag at the interface and in the interior
        _, kn_T, kn_L  = run_fluid0d(omega, rho, r, ρ_ratio, R; n=n, sigma_R=efficiency * sigma_R, g_top=g_top, below=below)    # total
        _, kn_T_inf, _ = run_fluid0d(omega, rho, r, ρ_ratio, R; n=n, sigma_R=sigma_inf, g_top=g_top, below=below)               # fluid baseline (no friction)

        # compute dimensionless volumetric heating from the imaginary part of the tidal Love number
        prefactor = Float64((2n + 1) * R * omega / (8π * G))
        E_total = Float64(prefactor * -imag(kn_T))     
        E_inf   = Float64(prefactor * -imag(kn_T_inf))
        below === nothing || (E_inf = min(E_inf, E_total))      # a strong friction can lose less than sigma_inf
        
        # compute shell centers and height for depth-dependent drag profile
        r_mid = 0.5 .* (r[1:end-1] .+ r[2:end])
        z     = Float64.(abs.(r_mid .- r[1]))

        # extract shear, bulk, and darcy contributions to the total heating (for smooth transition from solid-mush to fluid)
        μ_ini, κ_ini, l_ini = P_b
        # obtain 1D equivalent of the 3D heating map by angular averaging
        shear_bulk_darcy = Float64(angular_mean(μ_ini) + angular_mean(κ_ini) + angular_mean(l_ini))

        # initiate depth-dependent decay factor for shear, bulk, and darcy heating profiles
        decay_factor = ones(Float64, Nz)

        # `dynamic_interp` profile: Gaussian shoulder for shear/bulk/darcy, Gaussian for friction, and sigmoid for drag       
        if sigma_R_prf == "dynamic_interp"
            # power coefficient for Gaussian shoulder profile
            p_decay = 1.5       # kept as 1.5 for smooth shoulder

            # build baseline Gaussian shoulder profile using reference scale height H_R
            decay_factor = @. exp(-((z / H_R)^p_decay))
            E_sbd_base = sum(shear_bulk_darcy .* decay_factor .* dVs)
            E_sbd_max  = 0.25 * E_inf       # limit shear/bulk/darcy to 25% of total energy

            # check if the shear/bulk/darcy energy is below the cap
            if E_sbd_base <= E_sbd_max || shear_bulk_darcy == 0.0
                # below cap: keep Gaussian shoulder with reference scale height H_R
                E_sbd = E_sbd_base
            else
                # above cap: bisect H_decay (< H_R) so integrated shear/bulk/darcy energy hits E_sbd_max
                V_target = E_sbd_max / shear_bulk_darcy
                H_low  = 1e-12
                H_high = H_R        # H_R is guaranteed upper bound since E_sbd_base > E_sbd_max

                # bisect to find H_decay such that the integrated shear/bulk/darcy energy equals E_sbd_max
                for _ in 1:60
                    H_mid = 0.5 * (H_low + H_high)
                    if sum(exp.(-((z ./ H_mid).^p_decay)) .* dVs) < V_target
                        H_low = H_mid
                    else
                        H_high = H_mid
                    end
                end

                # compute final decay factor with the bisected H_decay
                H_decay = 0.5 * (H_low + H_high)
                decay_factor = @. exp(-((z / H_decay)^p_decay))
                E_sbd = E_sbd_max
            end

            # shear/bulk/darcy component: dedicated budget (E_sbd)
            sbd_prf = shear_bulk_darcy .* decay_factor

            # friction component: dedicated budget (E_total - E_inf)
            E_gauss = max(E_total - E_inf, 0.0)

            # define mean and standard deviation for Gaussian profile
            σg = H_R / 4
            μg = 2 * H_R

            # compute Gaussian profile for friction, ensuring it is zero at the surface (z=0)
            f_at_zero = exp(-0.5 * (μg / σg)^2)

            # compute raw Gaussian profile and normalize to match the energy budget E_gauss
            friction_raw = @. max(0.0, exp(-0.5 * ((z - μg) / σg)^2) - f_at_zero)
            norm_g = sum(friction_raw .* dVs)
            friction = friction_raw .* (norm_g > 0 ? E_gauss / norm_g : 0.0)

            # drag component: dedicated budget (E_inf - E_sbd)
            E_drag = max(E_inf - E_sbd, 0.0)

            # determine the depth where the viscosity drops below the liquid viscosity threshold (visc_l)
            idx = findfirst(visc .<= visc_l)

            if isnothing(idx)
                # if no viscosity is below the threshold, set z_visc to the maximum depth
                z_visc = maximum(z)
            elseif idx == 1
                # if the first layer is below the threshold, set z_visc to the depth of the first layer
                z_visc = z[1]
            else
                # interpolate to find the depth where viscosity equals visc_l
                μ1, μ2 = Float64(visc[idx-1]), Float64(visc[idx])
                f = clamp((visc_l - μ1)/(μ2 - μ1), 0.0, 1.0)
                z_visc = z[idx-1] + f*(z[idx]-z[idx-1])
            end

            # define a smooth transition for the drag profile using a hyperbolic tangent function
            width = max(z_visc / 8, H_R / 10)
            
            # compute the drag profile, ensuring it is zero at the surface (z=0) and transitions to 1 at z_visc
            d_at_zero = 0.5 * (1 + tanh((-z_visc / 2) / width))
            drag_raw = @. 0.5 * (1 + tanh((z - z_visc / 2) / width))
            drag_raw[z .>= z_visc] .= 1.0
            drag_raw .= max.(0.0, drag_raw .- d_at_zero)

            # normalize the drag profile to match the energy budget E_drag
            norm_d = sum(drag_raw .* dVs)
            drag = drag_raw .* (norm_d > 0 ? E_drag / norm_d : 0.0)
            
            # combine all components to form the total power profile
            power_prf = sbd_prf .+ drag .+ friction

            # create isotropic maps for friction and drag components
            map_f = isotropic_map(friction)
            map_d = isotropic_map(drag)

        # `uniform`, `exp`, `linear`, or `quadratic` profile: simple depth-dependent drag profile
        else
            # compute the dedicated budget for the depth-dependent profile
            D_power_blk   = max((E_total - E_inf) / Vs, 0.0)

            # compute the depth-dependent shape factor based on the specified profile type
            shape = ones(Float64, length(z))

            if sigma_R_prf == "exp"
                # exponential decay profile
                shape .= exp.(-z ./ H_R)

            elseif sigma_R_prf == "linear"
                # linear decay profile
                shape .= max.(0.0, 1.0 .- z ./ H_R)

            elseif sigma_R_prf == "quadratic"
                # quadratic decay profile
                shape .= max.(0.0, 1.0 .- z ./ H_R).^2

            elseif sigma_R_prf == "dynamic"
                # dynamic profile: exponential decay with a minimum cutoff to avoid numerical issues
                l_mix = max.(min.(z, H_R), 1e-12)
                shape .= exp.(-z ./ l_mix)

            elseif sigma_R_prf != "uniform"
                # unknown profile type: throw an error
                error("Unknown sigma_R_prf: $sigma_R_prf")
            end

            # compute the final power profile by combining the baseline and depth-dependent components
            power_prf = E_inf / Vs .+ D_power_blk .* shape

            # normalize the power profile to match the total energy budget
            unorm = sum(power_prf .* dVs) / Vs
            if unorm > 0
                power_prf .*= (E_total / Vs) / unorm
            end

            # compute the shear/bulk/darcy component for the depth-dependent profile
            drag_component = max.(power_prf .- shear_bulk_darcy, 0.0)

            # create isotropic maps for friction and drag components
            map_f = zeros(Float64, nlats, nlons, Nz)        # friction is not explicitly computed in this case
            map_d = isotropic_map(drag_component)
        end     

        # propagate anisotropic maps with potential depth decay applied
        map_μ = propagate_map(μ_ini, decay_factor)
        map_κ = propagate_map(κ_ini, decay_factor)
        map_l = propagate_map(l_ini, decay_factor)

        return Vector{Float64}(power_prf), map_μ, map_κ, map_l, map_f, map_d, ComplexF64(kn_T), ComplexF64(kn_L)
    end


    """
        check_finite(sol, omega, core) -> true

    Stop on a non-finite column solution `sol` (from `fluid1d_relax.solve_column`), which would otherwise pass the
    passivity and closure checks and reach the Love numbers and the heating.
    """
    function check_finite(sol, omega::Real, core)
        sol.sol.finite || error("fluid1d_relax: non-finite solution at ω = $omega rad/s (core $core)")
        return true
    end

    """
        run_fluid1d_relax(omega, rho, rho_liq, radius, visc, shear, bulk, bulkd, alpha, phi, perm, bulk_liq, R, m_core, ρ_core, μ_core, κ_core; dr_min=300, dr_max=3000, n=2, m=2, core="liquid", inertial_terms=true, visc_l=1e2, porosity_thresh=1e-5, sigma_R=1e-4, visc_fluid=1e8, n_sub=1, fluid_criterion=:viscosity, slip=:freeslip, pores=:open, closure_tol=1e-2)

    Use the 1D column model (`fluid1d_relax.jl`) to calculate kn Lovenumbers and the heating profile of the whole interior:
    one Henyey recursion from the CMB to the surface through solid, mush and fluid layers, the tidal Love number read at
    R, and the heating of the same solution (shear, bulk, Darcy and Rayleigh drag). The layers from the surface down with
    a viscosity below `visc_fluid` are fluid at every frequency (`common.fluid_mask`); they keep their own shear
    modulus and get the undrained bulk modulus and the drag sigma_R.

    The moduli are those at `omega`, of either sign (at -omega they are the conjugates, and so are k and the solution;
    the heating is the same). `omega` must be nonzero: `run_tides` sends a zero-frequency mode to the equilibrium tide
    (`run_solid1d_equil_relax`).

    # Arguments
    - `omega::Float64`                  : Forcing frequency [rad s^-1].
    - `rho::Array{prec,1}`              : Bulk density from core to surface [kg/m³].
    - `rho_liq::Array{prec,1}`          : Intrinsic melt density [kg/m³].
    - `radius::Array{prec,1}`           : Radial positions of layers, from core to surface [m].
    - `visc::Array{prec,1}`             : Viscosity profile of the planet [Pa s].
    - `shear::Array{precc,1}`           : Complex shear modulus profile of the planet [Pa].
    - `bulk::Array{precc,1}`            : Complex (grain) bulk modulus profile of the planet [Pa].
    - `bulkd::Array{precc,1}`           : Complex drained bulk modulus profile of the planet [Pa].
    - `alpha::Array{precc,1}`           : Biot coefficient 1 - K_d/K_s.
    - `phi::Array{prec,1}`              : Porosity: melt volume fraction [-].
    - `perm::Array{prec,1}`             : Darcy permeability [m²].
    - `bulk_liq::Array{prec,1}`         : Melt bulk modulus profile of the planet [Pa].
    - `R::prec`                         : Planet radius [m].
    - `m_core::prec`                    : Core mass [kg].
    - `ρ_core::prec`                    : Core density [kg m^-3].
    - `μ_core::precc`                   : Core shear modulus [Pa].
    - `κ_core::precc`                   : Core bulk modulus [Pa].

    # Keyword Arguments
    - `dr_min::Int=300`                 : Minimum layer thickness in m.
    - `dr_max::Int=3000`                : Maximum layer thickness in m.
    - `n::Int=2`                        : Power of the radial factor (goes with (r/a)^{n}, since r<<a only n=2 contributes significantly).
    - `m::Int=2`                        : Harmonic of the true anomaly. m=2 corresponds to the semidiurnal tide, m=1 diurnal tide.
    - `core::String="liquid"`           : Core state; a "liquid" core is solved as "inertial-liquid" where that is finite.
    - `inertial_terms::Bool=true`       : Inertia in the motion matrices.
    - `visc_l::Float64=1e2`             : Melt viscosity in the Darcy terms of the mush [Pa s].
    - `porosity_thresh::Float64=1e-5`   : Porosity below which a layer is non-porous.
    - `sigma_R::Float64=1e-4`           : Rayleigh drag rate in the fluid layers [s^-1].
    - `visc_fluid::Float64=1e8`         : Viscosity below which the layers connected to the surface are fluid [Pa s].
    - `n_sub::Int=1`                    : Sub-layers per input layer (`common.refine_layers`).
    - `fluid_criterion::Symbol=:viscosity` : `:viscosity` or `:skeleton`.
    - `slip::Symbol=:freeslip`          : `:freeslip` or `:noslip` at solid/mush <-> fluid faces.
    - `pores::Symbol=:open`             : `:open` or `:closed` pores at mush <-> fluid faces.
    - `closure_tol::Float64=1e-2`       : |P_heating / P_tide - 1| above which a warning is logged.

    # Returns
    - `power_prf::Array{Float64,1}`     : Heating profile on the input layers (W m^-3 per unit forcing), volume-averaged from the solver cells.
    - `Eμ_glb::Array{Float64,3}`        : Shear heating map (colatitude, longitude, layer).
    - `Eκ_glb::Array{Float64,3}`        : Bulk heating map.
    - `El_glb::Array{Float64,3}`        : Darcy heating map.
    - `Ed_glb::Array{Float64,3}`        : Rayleigh drag heating map.
    - `kn_T::ComplexF64`                : Complex Tidal kn Lovenumber.
    - `kn_L::ComplexF64`                : Load Lovenumber; the column model needs none (0).
    """
    function run_fluid1d_relax(omega::Float64,
                               rho::AbstractVector,
                               rho_liq::AbstractVector,
                               radius::AbstractVector,
                               visc::AbstractVector,
                               shear::AbstractVector,
                               bulk::AbstractVector,
                               bulkd::AbstractVector,
                               alpha::AbstractVector,
                               phi::AbstractVector,
                               perm::AbstractVector,
                               bulk_liq::AbstractVector,
                               R::Real,
                               m_core::Real,
                               ρ_core::Real,
                               μ_core::Number,
                               κ_core::Number;
                               dr_min::Integer=300,
                               dr_max::Integer=3000,
                               n::Int=2,
                               m::Int=2,
                               core::String="liquid",
                               inertial_terms::Bool=true,
                               visc_l::Float64=1e2,
                               porosity_thresh::Float64=1e-5,
                               sigma_R::Float64=1e-4,
                               visc_fluid::Float64=1e8,
                               n_sub::Int=1,
                               fluid_criterion::Symbol=:viscosity,
                               slip::Symbol=:freeslip,
                               pores::Symbol=:open,
                               closure_tol::Float64=1e-2)

        # column on Obliqua's grid (fluid1d_relax.column_spec)
        cs = fluid1d_relax.column_spec(omega, radius, rho, rho_liq, visc, shear, bulk, bulkd, alpha, bulk_liq, visc_l, phi,
                                       perm, m_core, ρ_core, μ_core, κ_core;
                                       σ_R=sigma_R, dr_min=dr_min, dr_max=dr_max, core=core,
                                       inertial_terms=inertial_terms, porosity_thresh=porosity_thresh,
                                       slip=slip, pores=pores, visc_fluid=visc_fluid,
                                       n_sub=n_sub,
                                       fluid_criterion=fluid_criterion)

        # one recursion, Love number at R, heating with the strain recovery chosen by the energy closure
        sol = fluid1d_relax.solve_column(cs; n=n)
        k = ComplexF64(sol.k)
        check_finite(sol, omega, cs.core)

        # acceptance checks of the solution: passivity and the energy theorem
        sol.passive || @warn "fluid1d_relax: -sign(omega) Im k = $(-sign(omega) * imag(k)) < 0 at ω = $omega rad/s (not passive)" maxlog=10
        if !(abs(sol.closure - 1) <= closure_tol)
            @warn "fluid1d_relax: energy closure $(sol.closure) at ω = $omega rad/s (heating / tidal work, expected 1)" maxlog=10
        end
        # poroelastic boundary layers thinner than the cells are not resolved (energy closure drifts with dr)
        bl = fluid1d_relax.boundary_layer_resolution(cs)
        if bl.n_under > 0
            @warn @sprintf("fluid1d_relax ω=%.3e: poroelastic boundary layer under-resolved in %d mush cells (min delta/dr = %.2g); refine dr_min/dr_max", omega, bl.n_under, bl.min_ratio) maxlog=5
        end

        # heating profile on the solver cells, volume-averaged back onto the original layers (conserves the integrated heating)
        h = sol.heating
        power_prf = nonnegative_heating(h.shear .+ h.bulk .+ h.darcy .+ h.drag, cs.r_grid)
        power_prf = cell_average(cs.r_grid, power_prf, radius)

        # global maps of the same strain recovery; each cell is rescaled to the analytic angular integral of its channel,
        # which the angular grid (res) under-integrates by a few per cent
        SphericalGrid = fluid1d_relax.define_spherical_grid(res, n, m)
        maps = fluid1d_relax.column_heating_map(cs, sol.sol.y, n, omega, SphericalGrid; solid=h.solid_method)
        weight = sin.(SphericalGrid.clats) .* deg2rad(res)^2
        for (E_map, E_prf) in zip(maps, (h.shear, h.bulk, h.darcy, h.drag))
            E_int = dropdims(sum(E_map .* weight, dims=(1, 2)), dims=(1, 2))
            E_map .*= reshape(ifelse.(E_int .> 0, E_prf ./ E_int, 0.0), 1, 1, :)
        end
        Eμ_glb, Eκ_glb, El_glb, Ed_glb = (cell_average_map(cs.r_grid, E_map, radius) for E_map in maps)

        @debug @sprintf("fluid1d_relax ω=%.3e: k=%.6f%+.3ei, closure %.5f, %d nodes, core %s", omega, real(k), imag(k),
                        sol.closure, length(cs.r_c), cs.core)

        return power_prf, Eμ_glb, Eκ_glb, El_glb, Ed_glb, k, ComplexF64(0.0)
    end


    """
        run_interp(omega, radius, R, P_t, P_b; n=2, t_width=0.1, b_width=0.1)

    Interpolate dissipation and kn Lovenumbers in a 1D region without active tides.

    # Arguments
    - `omega::Float64`                  : Forcing frequency.
    - `radius::Array{prec,1}`           : Radial positions of layers, from core to surface.
    - `R::prec`                         : Planet Radius.
    - `P_t::prec`                       : Heating at upper interface.
    - `P_b::prec`                       : Heating at lower interface.
    
    # Keyword Arguments
    - `n::Int=2`                        : Tidal degree.
    - `t_width::Float64=0.1`            : Fraction of segment height as standard deviation for upper dissipation peak.
    - `b_width::Float64=0.1`            : Fraction of segment height as standard deviation for lower dissipation peak.

    # Returns
    - `power_prf::Array{Float64,1}`     : Heating profile.
    - `kn_T::ComplexF64`                : Complex Tidal kn Lovenumber.
    - `kn_L::ComplexF64`                : Complex Load kn Lovenumber.
    """
    function run_interp(omega::Float64,
                        radius::Vector{prec},
                        R::prec,
                        P_t::Real,
                        P_b::Real;
                        n::Int = 2,
                        t_width::Real = 0.1,
                        b_width::Real = 0.1
                    )::Tuple{Vector{Float64}, ComplexF64, ComplexF64}

        iszero(omega) && return zeros(length(radius)-1), 0im, 0im

        # radial grid
        r = convert(Vector{prec}, radius)
        r_mid = 0.5 .* (r[1:end-1] .+ r[2:end])

        # shell volumes
        Vs = 4/3 * π * (r[2:end].^3 .- r[1:end-1].^3)

        # interface locations
        r_top = r[end]
        r_bot = r[1]

        # decay lengths
        l_t = t_width * (r[end] - r[1])
        l_b = b_width * (r[end] - r[1])

        # exponential decay profiles
        G_top = exp.(-abs.(r_mid .- r_top) ./ l_t)
        G_bot = exp.(-abs.(r_mid .- r_bot) ./ l_b)

        # normalize peaks to unity
        if maximum(G_top) > 0
            G_top ./= maximum(G_top)
        end
        if maximum(G_bot) > 0
            G_bot ./= maximum(G_bot)
        end

        # total power profile
        power_prf = P_t .* G_top .+ P_b .* G_bot

        # allocate Love numbers
        kn_T = zeros(precc, length(r_mid))
        kn_L = zeros(precc, length(r_mid))

        # tidal prefactor
        prefactor = (2n + 1) * R * omega / (8π * G)

        # infer complex kn from dissipation
        @inbounds for is in eachindex(r_mid)
            kn_T[is] = -im * power_prf[is] * Vs[is] / prefactor
        end

        return Float64.(power_prf), ComplexF64(sum(kn_T)), ComplexF64(sum(kn_L))
    end

end