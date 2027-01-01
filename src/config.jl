# Registry of the configuration keys Obliqua reads (included in module Obliqua). One entry per key: table, name,
# default (a `Required` marker when the key has none), allowed values, unit, the models or stages that use it, and a
# short description. `read_config` takes its values and defaults from here; the tests check the example configurations
# against it; the documentation and a configuration generator can be built from it.

"""
    Required(when)

Marker for a key without a default. `when(ctx)` (`ctx` from `config_context`) is true when the configuration needs the
key; `when = nothing` marks keys read by the caller's interior functions, not by `run_tides`.
"""
struct Required
    when::Union{Function,Nothing}
end
const REQUIRED = Required(_ -> true)
needs_model(models...) = Required(ctx -> any(in(ctx.models), models))

"""
    ConfigKey

One configuration key: 
- `section` (dotted table path),
- `name`,
- `default` (`REQUIRED` if none),
- `allowed` (tuple of allowed values, or `nothing`),
- `unit`,
- `used_by` (models or stages that read it),
- `doc` (one line).
"""
struct ConfigKey
    section::String
    name::String
    default::Any
    allowed::Any
    unit::String
    used_by::String
    doc::String
end

# configuration sections
const SEC_OB  = "orbit.obliqua"
const SEC_SO  = "orbit.obliqua.solid"
const SEC_MU  = "orbit.obliqua.mushy"
const SEC_FL  = "orbit.obliqua.fluid"
const SEC_VE  = "orbit.obliqua.veitchii"
const SEC_GA  = "orbit.obliqua.veitchii.gas"
const SEC_OUT = "params.out"
const SEC_ST  = "struct"
const SEC_IE  = "interior_energetics"
# models per phase (segments.jl: MODEL_INFO)
const SOLID_MODULES = ("none", "solid0d", "solid1d", "solid1d-relax", "solid1d-mush", "solid1d-mush-relax", "solid1d-equil-relax", "fluid1d-relax", "veitchii")
const MUSH_MODULES  = ("none", "interp", "solid1d-mush", "solid1d-mush-relax", "fluid1d-relax", "veitchii")
const FLUID_MODULES = ("none", "fluid0d", "fluid1d", "fluid1d-relax", "veitchii")
# conditional requirements: the models, spectrum, materials or core that read a key
const RELAX_1D   = ("solid1d-relax", "solid1d-mush-relax", "solid1d-equil-relax")
const REQ_SHOOT  = needs_model("solid1d", "solid1d-mush")
const REQ_GRID   = needs_model("solid1d", "solid1d-mush", RELAX_1D..., "fluid1d-relax", "veitchii")  # the shooting models at zero frequency
# Veitchii reads `core` only on a core: with core_props = "mantle" it starts on a seed sphere of the first node's class
const REQ_CORE   = Required(ctx -> any(in(ctx.models), ("solid1d", "solid1d-mush", RELAX_1D..., "fluid1d-relax")) ||
                                    ("veitchii" in ctx.models && ctx.core_props != "mantle"))
const REQ_INERT  = needs_model("solid1d", "solid1d-mush", "solid1d-relax", "solid1d-mush-relax", "fluid1d-relax", "veitchii")
const REQ_SCALES = needs_model("solid1d", "solid1d-mush", RELAX_1D..., "fluid1d-relax")
const REQ_SHELL  = needs_model("solid1d-relax", "solid1d-mush-relax")
const REQ_MELT   = needs_model("solid1d-mush", "solid1d-mush-relax", "fluid1d", "fluid1d-relax", "veitchii")
const REQ_DRAG   = needs_model("fluid0d", "fluid1d", "fluid1d-relax", "veitchii")
const REQ_F1D    = needs_model("fluid1d")
const REQ_INTERP = needs_model("interp")
const REQ_ADAPT  = Required(ctx -> ctx.spectrum == "adaptive")
const REQ_FULL   = Required(ctx -> ctx.spectrum == "full")
const REQ_ANDR   = Required(ctx -> any(in(ctx.materials), ("andrade", "sundberg-cooper")))
const REQ_CORE_T = Required(ctx -> ctx.core_props == "core")
const REQ_CALLER = Required(nothing)
const REQ_GAS    = Required(ctx -> ctx.gas)
# allowed values
const BOOLS        = (true, false)
const MATERIALS    = ("elastic", "none", "maxwell", "andrade", "burgers", "sundberg-cooper", "voigt", "newton")
const SPECTRA      = ("adaptive", "full", "legacy")
const CORES        = ("liquid", "solid", "inertial-liquid", "inertial")
const CORE_PROPS   = ("core", "mantle")
const SIGMA_R_PRFS = ("uniform", "exp", "linear", "quadratic", "dynamic", "dynamic_interp")
const CRITERIA     = ("viscosity", "skeleton")
const SLIPS        = ("freeslip", "noslip")
const PORES        = ("open", "closed")
const DRAG_LAWS    = ("uniform",)
const PROFILES     = ("limited", "layers")
const TABLES       = ("auto", true, false)
const CORIOLIS     = ("none", "full", "traditional")
const FLUID_CLASS  = ("fluid", "inviscid", "auto")
const BURIED_CLASS = ("off", "fluid", "inviscid", "auto")
const GAS_LAWS     = ("fixed_p", "eulerian")

const CONFIG_KEYS = ConfigKey[
    ###       section, name,              default,     allowed,       unit,         used by,                             description
    # output
    ConfigKey(SEC_OUT, "path",            REQUIRED,    nothing,       "",           "output",                            "Output directory; \"out\" uses Obliqua's OUT_DIR"),
    ConfigKey(SEC_OUT, "time",            REQUIRED,    nothing,       "yr",         "output",                            "Simulation time, names the netCDF file"),
    # switches
    ConfigKey(SEC_OB,  "store_3D",        REQUIRED,    BOOLS,         "",           "output",                            "Store angular heating maps instead of radial profiles"),
    ConfigKey(SEC_OB,  "enforce_ec",      REQUIRED,    BOOLS,         "",           "segments",                          "Rescale each segment's heating to the tidal work of its Love numbers"),
    ConfigKey(SEC_OB,  "optimize_scales", REQ_SCALES,  BOOLS,         "",           "solid1d models",                    "Optimise the non-dimensional scales (no effect at zero frequency, nor on fluid1d-relax)"),
    ConfigKey(SEC_OB,  "solid_shell",     REQ_SHELL,   BOOLS,         "",           "solid1d-relax, solid1d-mush-relax", "Infinitesimal solid shell around the core in fluid-like segments"),
    ConfigKey(SEC_OB,  "cap_LN",          false,       BOOLS,         "",           "segments",                          "Clamp Re k / Im k of each mode to 3x / 2x the fluid limit"),
    # segmentation
    ConfigKey(SEC_OB,  "min_frac",        REQUIRED,    nothing,       "",           "segments",                          "Thinnest segment, as a fraction of the mantle thickness, kept by the smoothing"),
    ConfigKey(SEC_OB,  "interfaces",      REQUIRED,    nothing,       "",           "segments",                          "Phase interfaces: tables of lower, upper, variable and value"),
    # spectrum
    ConfigKey(SEC_OB,  "n",               REQUIRED,    nothing,       "",           "spectrum",                          "Tidal degrees"),
    ConfigKey(SEC_OB,  "m",               REQUIRED,    nothing,       "",           "spectrum",                          "Tidal orders (m >= 0)"),
    ConfigKey(SEC_OB,  "spectrum",        REQUIRED,    SPECTRA,       "",           "spectrum",                          "Hansen modes of the orbit, a log-spaced plotting spectrum, or the three LovePy modes"),
    ConfigKey(SEC_OB,  "N_sigma",         REQ_FULL,    nothing,       "",           "spectrum = full",                   "Number of frequencies"),
    ConfigKey(SEC_OB,  "p_min",           REQ_FULL,    nothing,       "log10(kyr)", "spectrum = full",                   "Shortest forcing period"),
    ConfigKey(SEC_OB,  "p_max",           REQ_FULL,    nothing,       "log10(kyr)", "spectrum = full",                   "Longest forcing period"),
    ConfigKey(SEC_OB,  "s_min",           REQ_ADAPT,   nothing,       "",           "spectrum = adaptive",               "Lowest Fourier index s of the mean anomaly, \"none\" for the Hansen range"),
    ConfigKey(SEC_OB,  "s_max",           REQ_ADAPT,   nothing,       "",           "spectrum = adaptive",               "Highest Fourier index s of the mean anomaly, \"none\" for the Hansen range"),
    ConfigKey(SEC_OB,  "hansen_tail_tol", 1e-6,        nothing,       "",           "spectrum = adaptive",               "Spectral weight (1 + |s|) X_s^2 left outside the mode range on each side"),
    # frequency tables
    ConfigKey(SEC_OB,  "tables",          "auto",      TABLES,        "",           "veitchii, fluid1d-relax",           "Interpolate the response over frequency: \"auto\" (Veitchii only), true (every model that allows it) or false"),
    ConfigKey(SEC_OB,  "table_rtol_k",    1e-3,        nothing,       "",           "tables",                            "Table tolerance on the sums of Im k PROTEUS forms"),
    ConfigKey(SEC_OB,  "table_rtol_h",    1e-2,        nothing,       "",           "tables",                            "Table tolerance on the heating distribution"),
    ConfigKey(SEC_OB,  "table_dx0",       0.5,         nothing,       "",           "tables",                            "Initial table spacing in ln(sigma)"),
    ConfigKey(SEC_OB,  "table_prior",     false,       BOOLS,         "",           "tables",                            "Start from the previous call's table (same output folder), results then depend on earlier calls"),
    # rheology
    ConfigKey(SEC_OB,  "material_mu",     REQUIRED,    MATERIALS,     "",           "moduli",                            "Rheology of the shear modulus"),
    ConfigKey(SEC_OB,  "material_k",      REQUIRED,    MATERIALS,     "",           "moduli",                            "Rheology of the bulk (two-phase models: drained) modulus"),
    ConfigKey(SEC_OB,  "alpha",           REQ_ANDR,    nothing,       "",           "moduli",                            "Andrade creep exponent, 0 < alpha < 1 (andrade, sundberg-cooper)"),
    ConfigKey(SEC_OB,  "kelvin_delta",    0.2,         nothing,       "",           "moduli",                            "Kelvin-Voigt compliance over the unrelaxed one, >= 0 (burgers, sundberg-cooper)"),
    ConfigKey(SEC_OB,  "kelvin_eta_ratio", 0.02,       nothing,       "",           "moduli",                            "Kelvin-Voigt viscosity over the viscosity, > 0 (burgers, sundberg-cooper)"),
    ConfigKey(SEC_OB,  "visc_l",          REQ_MELT,    nothing,       "Pa s",       "mush and fluid models",             "Melt viscosity"),
    # models
    ConfigKey(SEC_OB,  "module_solid",    REQUIRED,    SOLID_MODULES, "",           "segments",                          "Model of the solid segments"),
    ConfigKey(SEC_OB,  "module_mushy",    REQUIRED,    MUSH_MODULES,  "",           "segments",                          "Model of the mush segments"),
    ConfigKey(SEC_OB,  "module_fluid",    REQUIRED,    FLUID_MODULES, "",           "segments",                          "Model of the fluid segments"),
    # solid models
    ConfigKey(SEC_SO,  "ncalc",           REQ_SHOOT,   nothing,       "",           "solid1d, solid1d-mush",             "Sub-layers of the shooting method"),
    ConfigKey(SEC_SO,  "dr_min",          REQ_GRID,    nothing,       "m",          "1D models",                         "Smallest grid spacing"),
    ConfigKey(SEC_SO,  "dr_max",          REQ_GRID,    nothing,       "m",          "1D models",                         "Largest grid spacing"),
    ConfigKey(SEC_SO,  "core",            REQ_CORE,    CORES,         "",           "1D models",                         "Core solution at the CMB"),
    ConfigKey(SEC_SO,  "core_props",      REQUIRED,    CORE_PROPS,    "",           "1D models",                         "Core moduli and density from [struct] or the lowest layer"),
    ConfigKey(SEC_SO,  "inertial_terms",  REQ_INERT,   BOOLS,         "",           "1D models",                         "Inertial terms in the equations of motion"),
    ConfigKey(SEC_SO,  "dbulk_power",     REQ_CALLER,  nothing,       "",           "interior",                          "Exponent of the drained bulk modulus law"),
    ConfigKey(SEC_SO,  "dbulk_phi_crit",  0.7715,      nothing,       "",           "interior",                          "Melt volume fraction above which the drained bulk modulus is zero"),
    ConfigKey(SEC_SO,  "porosity_thresh", REQUIRED,    nothing,       "",           "two-phase models, interior",        "Percolation threshold of the pore space"),
    # mush model
    ConfigKey(SEC_MU,  "b_width",         REQ_INTERP,  nothing,       "",           "interp",                            "Width of the lower heating peak, fraction of the segment"),
    ConfigKey(SEC_MU,  "t_width",         REQ_INTERP,  nothing,       "",           "interp",                            "Width of the upper heating peak, fraction of the segment"),
    # fluid models
    ConfigKey(SEC_FL,  "sigma_R",         REQ_DRAG,    nothing,       "s^-1",       "fluid models",                      "Rayleigh drag rate"),
    ConfigKey(SEC_FL,  "sigma_R_inf",     REQ_F1D,     nothing,       "s^-1",       "fluid1d",                           "Rayleigh drag rate in the pure fluid"),
    ConfigKey(SEC_FL,  "sigma_R_prf",     REQ_F1D,     SIGMA_R_PRFS,  "",           "fluid1d",                           "Depth shape of the fluid1d heating"),
    ConfigKey(SEC_FL,  "H_R",             REQ_F1D,     nothing,       "m",          "fluid1d",                           "Scale height of the fluid1d heating shape"),
    ConfigKey(SEC_FL,  "efficiency",      REQ_F1D,     nothing,       "",           "fluid1d",                           "Drag efficiency at the core"),
    ConfigKey(SEC_FL,  "visc_fluid",      1e8,         nothing,       "Pa s",       "fluid1d-relax, veitchii",           "Surface-connected layers below this viscosity are fluid"),
    ConfigKey(SEC_FL,  "n_sub",           1,           nothing,       "",           "fluid1d-relax",                     "Sub-layers per interior layer"),
    ConfigKey(SEC_FL,  "fluid_criterion", "viscosity", CRITERIA,      "",           "fluid1d-relax, veitchii",           "Fluid where viscous (visc_fluid) or where the drained frame has failed"),
    ConfigKey(SEC_FL,  "slip",            "freeslip",  SLIPS,         "",           "fluid1d-relax, veitchii",           "Tangential condition at solid/mush-fluid faces"),
    ConfigKey(SEC_FL,  "pores",           "open",      PORES,         "",           "fluid1d-relax, veitchii",           "Pore condition at mush-fluid faces"),
    ConfigKey(SEC_FL,  "drag_law",        "uniform",   DRAG_LAWS,     "",           "veitchii",                          "Drag profile: sigma_R from the top fluid-like layer down while fluid-like"),
    # Veitchii
    ConfigKey(SEC_VE,  "profile",         "limited",   PROFILES,      "",           "veitchii",                          "Limited profile through the layer centres, or constant per layer"),
    ConfigKey(SEC_VE,  "grid_tol",        1e-3,        nothing,       "",           "veitchii",                          "Tolerance of the adapted grid on Im k and the heating"),
    ConfigKey(SEC_VE,  "grid_edges",      false,       BOOLS,         "",           "veitchii",                          "Keep the interior layer edges as grid nodes"),
    ConfigKey(SEC_VE,  "coriolis",        "none",      CORIOLIS,      "",           "veitchii",                          "Coriolis force of the spin: none, full, or traditional (no radial part)"),
    ConfigKey(SEC_VE,  "n_max",           12,          nothing,       "",           "veitchii",                          "Highest degree coupled by the Coriolis force, or auto (per frequency, 12 to 60)"),
    ConfigKey(SEC_VE,  "fluid_class",     "auto",      FLUID_CLASS,   "",           "veitchii",                          "Surface-connected fluid: fluid (viscous), inviscid (no shear stress) or auto (inviscid where the shear stress is below 0.1 grid_tol, per piece)"),
    ConfigKey(SEC_VE,  "buried_class",    "off",       BURIED_CLASS,  "",           "veitchii",                          "Fluid-like regions below a solid: off (mush or solid), fluid, inviscid or auto"),
    ConfigKey(SEC_VE,  "coriolis_off",    Any[],       nothing,       "",           "veitchii",                          "Regions without the Coriolis force: surface_fluid, buried_fluid, mush, solid"),
    # gas piece above the ground (Veitchii); the profiles come from run_tides' `atmosphere` argument
    ConfigKey(SEC_GA,  "enabled",         false,       BOOLS,         "",           "veitchii",                          "Put the atmosphere of run_tides' `atmosphere` argument on top of the column"),
    ConfigKey(SEC_GA,  "cooling",         REQ_GAS,     nothing,       "s^-1",       "veitchii gas",                      "Newtonian cooling rate of the gas, or \"input\" for the profile atmosphere[\"cooling\"]"),
    ConfigKey(SEC_GA,  "drag",            REQ_GAS,     nothing,       "s^-1",       "veitchii gas",                      "Rayleigh drag rate of the horizontal gas motion"),
    ConfigKey(SEC_GA,  "drag_radial",     REQ_GAS,     nothing,       "s^-1",       "veitchii gas",                      "Rayleigh drag rate of the radial gas motion"),
    ConfigKey(SEC_GA,  "x_top",           15.0,        nothing,       "",           "veitchii gas",                      "Top of the gas piece in x = ln(p_s / p), or \"profile\" for the top level of the atmosphere"),
    ConfigKey(SEC_GA,  "per_H",           20,          nothing,       "",           "veitchii gas",                      "Gas nodes per pressure scale height"),
    ConfigKey(SEC_GA,  "law",             "fixed_p",   GAS_LAWS,      "",           "veitchii gas",                      "Cooling at fixed pressure (fixed_p) or at a fixed point (eulerian)"),
    ConfigKey(SEC_GA,  "thermal",         false,       BOOLS,         "",           "veitchii gas",                      "Solve the thermal tide of the stellar heating atmosphere[\"heating\"] too (run_tides returns k_J)"),
    # structure and interior
    ConfigKey(SEC_ST,  "core_density",    REQ_CORE_T,  nothing,       "kg m^-3",    "core (core_props = core)",          "Core density"),
    ConfigKey(SEC_ST,  "core_shear",      REQ_CORE_T,  nothing,       "Pa",         "core (core_props = core)",          "Core shear modulus"),
    ConfigKey(SEC_ST,  "core_bulk",       REQ_CORE_T,  nothing,       "Pa",         "core (core_props = core)",          "Core bulk modulus"),
    ConfigKey(SEC_IE,  "grain_size",      REQ_CALLER,  nothing,       "m",          "interior",                          "Grain size of the permeability law"),
]

# keys of earlier versions, with what replaced them (added to the warning on an unknown key)
const REPLACED_KEYS = Dict(
    "$SEC_OB.visc_sus" => "; replaced by the interface from solid to mush in [[$SEC_OB.interfaces]]",
    "$SEC_OB.visc_lus" => "; replaced by the interface from mush to fluid in [[$SEC_OB.interfaces]]",
    "$SEC_OB.visc_s"   => "; no longer needed",
    "$SEC_VE.seed"     => "; Veitchii starts on the seed sphere with `$SEC_SO.core_props = \"mantle\"`",
)

const CONFIG_INDEX = Dict((k.section, k.name) => k for k in CONFIG_KEYS)


"""
    ExperimentalOption

A configuration option that is registered in `CONFIG_KEYS` but blocked for now (`check_experimental`):
- `section` (dotted table path),
- `name`,
- `values` (tuple of the blocked values, or `nothing` to block the key whatever its value),
- `message` (why it is blocked, shown to the user).
"""
struct ExperimentalOption
    section::String
    name::String
    values::Union{Tuple,Nothing}
    message::String
end

# Blocked options. Add an entry to block an option, remove it to release the option.
const EXPERIMENTAL = ExperimentalOption[
    ###                section, name,           values,        message
]


"""
    config_table(cfg, section) -> Dict or nothing

The table at the dotted path `section` of `cfg`, or `nothing` when a level is missing.
"""
function config_table(cfg::AbstractDict, section::AbstractString)
    node = cfg
    for p in split(section, ".")
        (node isa AbstractDict && haskey(node, p)) || return nothing
        node = node[p]
    end
    return node isa AbstractDict ? node : nothing
end


"""
    config_value(cfg, section, name; ctx=nothing)

Value of a registered key: the configured one, else the registry default. A missing key without a default is
`nothing` when the context `ctx` (`config_context`) does not need it, else a `KeyError`. An unregistered key is an
`ArgumentError` (add it to `CONFIG_KEYS`).
"""
function config_value(cfg::AbstractDict, section::AbstractString, name::AbstractString; ctx=nothing)
    k = get(CONFIG_INDEX, (section, name), nothing)
    k === nothing && throw(ArgumentError("config_value: $section.$name is not in CONFIG_KEYS"))
    t = config_table(cfg, section)
    (t !== nothing && haskey(t, name)) && return t[name]
    k.default isa Required || return k.default
    (ctx === nothing || needed(k, ctx)) && throw(KeyError("$section.$name"))
    return nothing
end


"""
    config_context(cfg) -> NamedTuple

What decides which keys `cfg` needs: the configured models, the spectrum, the materials and the core properties.
"""
function config_context(cfg::AbstractDict)
    get_key(section, name) = (t = config_table(cfg, section); t === nothing ? nothing : get(t, name, nothing))
    present(xs) = Tuple(x for x in xs if x !== nothing)
    return (models = present(get_key(SEC_OB, "module_$ph") for ph in ("solid", "mushy", "fluid")),
            spectrum = get_key(SEC_OB, "spectrum"),
            materials = present((get_key(SEC_OB, "material_mu"), get_key(SEC_OB, "material_k"))),
            core_props = get_key(SEC_SO, "core_props"),
            gas = get_key(SEC_GA, "enabled") in (true, "true"))
end


"""True when key `k` has no default and the context `ctx` needs it."""
needed(k::ConfigKey, ctx) = k.default isa Required && k.default.when !== nothing && k.default.when(ctx)


"""
    check_experimental(cfg, list = EXPERIMENTAL)

Throw one `ArgumentError` with the message of every option of `list` that `cfg` sets.
"""
function check_experimental(cfg::AbstractDict, list = EXPERIMENTAL)
    errs = String[]
    for e in list
        t = config_table(cfg, e.section)
        (t === nothing || !haskey(t, e.name)) && continue
        v = t[e.name]
        (e.values === nothing || v in e.values) || continue
        push!(errs, "`$(e.section).$(e.name)` = $(repr(v)): $(e.message)")
    end
    isempty(errs) || throw(ArgumentError("Config: experimental options are blocked\n  " * join(errs, "\n  ")))
    return nothing
end


"""
    check_config(cfg) -> ctx

Reject experimental options (`check_experimental`), then throw one `ArgumentError` listing every key the configuration needs but lacks, and every value outside its allowed
set ("true" and "false" count as booleans). Return the context of `config_context`.
"""
function check_config(cfg::AbstractDict)
    check_experimental(cfg)
    ctx = config_context(cfg)
    errs = String[]
    for k in CONFIG_KEYS
        t = config_table(cfg, k.section)
        if t === nothing || !haskey(t, k.name)
            old = k.name == "interfaces" && t !== nothing && (haskey(t, "visc_sus") || haskey(t, "visc_lus"))
            needed(k, ctx) && push!(errs, "missing `$(k.section).$(k.name)` (used by $(k.used_by)$(old ? "; it replaces visc_sus and visc_lus" : ""))")
        elseif k.allowed !== nothing
            v = t[k.name]
            v in ("true", "false") && (v = v == "true")
            v in k.allowed || push!(errs, "`$(k.section).$(k.name)` = $(repr(t[k.name])) not in $(k.allowed)")
        end
    end
    isempty(errs) || throw(ArgumentError("Config:\n  " * join(errs, "\n  ")))
    return ctx
end


"""
    unknown_config_keys(cfg) -> Vector{String}

Keys under `orbit.obliqua` that are not in the registry (typos, or keys of other codes), as dotted paths.
"""
function unknown_config_keys(cfg::AbstractDict)
    out = String[]
    function walk(t, section)
        for (name, v) in t
            if v isa AbstractDict
                walk(v, "$section.$name")
            elseif !haskey(CONFIG_INDEX, (section, name))
                push!(out, "$section.$name")
            end
        end
    end
    t = config_table(cfg, SEC_OB)
    t === nothing || walk(t, SEC_OB)
    return sort(out)
end


"""Convert 'true'/'false' string into boolean literal."""
function true_if_true(val)
    if val == "true" || val == true
        return true
    elseif val == "false" || val == false
        return false
    end
end


"""Convert 'none' string into nothing literal."""
function nothing_if_none(val)
    if val == "none"
        return nothing
    else
        return val
    end
end


"""
    legacy_interfaces(cfg) -> cfg

Fallback for configurations of earlier versions: without `interfaces`, the phase viscosities `visc_sus` (layers more
viscous are solid) and `visc_lus` (layers less viscous are fluid) become the two interfaces, with a warning. The layers get
the same phases as before. Returns a changed copy, or `cfg` itself when it has `interfaces` or lacks one of the two keys.
"""
function legacy_interfaces(cfg::AbstractDict)
    t = config_table(cfg, SEC_OB)
    (t === nothing || haskey(t, "interfaces") || !(haskey(t, "visc_sus") && haskey(t, "visc_lus"))) && return cfg
    @warn "Config: visc_sus and visc_lus are deprecated; using them as the solid-mush and mush-fluid viscosities. " *
          "Set [[$SEC_OB.interfaces]] instead." maxlog=1
    o = Dict{String,Any}(t)
    o["interfaces"] = [Dict{String,Any}("lower" => lo, "upper" => up, "variable" => "viscosity", "value" => t[k])
                       for (lo, up, k) in (("solid", "mush", "visc_sus"), ("mush", "fluid", "visc_lus"))]
    foreach(k -> delete!(o, k), ("visc_sus", "visc_lus", "visc_s"))     # visc_s was read but never used
    # copy the tables on the way, so that the caller's configuration stays as it is
    orbit = Dict{String,Any}(cfg["orbit"]); orbit["obliqua"] = o
    out = Dict{String,Any}(cfg); out["orbit"] = orbit
    return out
end


"""
    veitchii_config(ve, n) -> NamedTuple

Veitchii options from the getter `ve` of its table. With the Coriolis force on, `n_max` is an integer at least every
forcing degree `n` (one chain length for all frequencies), or "auto": the chain length per frequency class
(`Veitchii.degree_class`), `n_max` then the longest rung and every degree in `n` at most `Veitchii.L_LOW`.
"""
function veitchii_config(ve, n)
    cor = Symbol(ve("coriolis")); nm = ve("n_max")
    auto = nm == "auto"
    if cor !== :none
        if auto
            maximum(n) <= Veitchii.L_LOW ||
                throw(ArgumentError("Config: `$SEC_VE.n_max` = \"auto\" needs every degree in n = $n at most $(Veitchii.L_LOW)"))
        else
            nm isa Real && isinteger(nm) && nm >= maximum(n) ||
                throw(ArgumentError("Config: `$SEC_VE.n_max` = $(repr(nm)) must be \"auto\" or an integer >= every degree in n = $n"))
        end
    end
    n_max = cor === :none ? 0 : auto ? last(Veitchii.RUNGS) : Int(nm)
    return (profile = Symbol(ve("profile")), grid_tol = Float64(ve("grid_tol")), grid_edges = true_if_true(ve("grid_edges")),
            coriolis = cor, n_max = n_max, auto_length = cor !== :none && auto, fluid_class = Symbol(ve("fluid_class")),
            buried_class = Symbol(ve("buried_class")),
            coriolis_off = coriolis_off_config(ve("coriolis_off")))
end

"""
    gas_config(ga, ctx, inertial) -> Union{Nothing,NamedTuple}

Settings of the gas piece (`$SEC_GA`), `nothing` when it is off. The gas needs Veitchii on every phase (the whole
column, with the gas on its top) and the inertial terms (`inertial`, `$SEC_SO.inertial_terms`): without them the gas
is a static load and has no Lamb wave. The rates are in s^-1, the cooling a rate or `:input` (the profile
`atmosphere["cooling"]` of `run_tides`). `thermal` solves the thermal tide as well, on the signed lines of the
"adaptive" spectrum (the "legacy" modes drop the sign of σ, which sets the sign of Im k_J; "full" has no lines).
"""
function gas_config(ga, ctx, inertial::Bool)
    ctx.gas || return nothing
    all(==("veitchii"), ctx.models) && !isempty(ctx.models) ||
        throw(ArgumentError("Config: `$SEC_GA.enabled` needs `module_solid`, `module_mushy` and " *
                            "`module_fluid` = \"veitchii\""))
    inertial || throw(ArgumentError("Config: `$SEC_GA.enabled` needs `$SEC_SO.inertial_terms = true` " *
                                    "(without inertia the gas has no Lamb wave)"))
    rate(name) = (v = ga(name); v isa Real && v >= 0 ||
                  throw(ArgumentError("Config: `$SEC_GA.$name` = $(repr(v)) must be a rate >= 0 [s^-1]")); Float64(v))
    cool = ga("cooling")
    cooling = cool == "input" ? :input : rate("cooling")
    x_top, per_H = ga("x_top"), ga("per_H")
    x_top == "profile" || x_top isa Real && x_top > 0 ||
        throw(ArgumentError("Config: `$SEC_GA.x_top` = $(repr(x_top)) must be > 0 or \"profile\""))
    per_H isa Real && per_H > 0 || throw(ArgumentError("Config: `$SEC_GA.per_H` = $(repr(per_H)) must be > 0"))
    thermal = true_if_true(ga("thermal"))
    thermal && ctx.spectrum != "adaptive" &&
        throw(ArgumentError("Config: `$SEC_GA.thermal` needs the signed lines of the spectrum \"adaptive\""))
    return (cooling = cooling, drag = rate("drag"), drag_radial = rate("drag_radial"),
            x_top = x_top == "profile" ? :profile : Float64(x_top), per_H = Float64(per_H), law = Symbol(ga("law")),
            thermal = thermal)
end


"""
    coriolis_off_config(x) -> Vector{Symbol}

Region labels of `veitchii.coriolis_off`: a list of names among `Veitchii.REGIONS`.
"""
function coriolis_off_config(x)
    names = String.(Veitchii.REGIONS)
    x isa AbstractVector && all(a -> a isa AbstractString && a in names, x) ||
        throw(ArgumentError("Config: `$SEC_VE.coriolis_off` = $(repr(x)) must be a list of region labels among $(join(names, ", "))"))
    return Veitchii.coriolis_regions(x)
end


"""
    read_config(cfg) -> NamedTuple

Convert the keys of earlier versions (`legacy_interfaces`), check `cfg` (`check_config`) and return the configuration values used by `run_tides`, with the defaults of
`CONFIG_KEYS` for optional keys. Keys that the configured spectrum, models, materials and core do not need are
`nothing`. Every unknown key under `orbit.obliqua` is reported once per session.
"""
function read_config(cfg::Dict)
    @info "Using configuration '$(cfg["title"])'"
    cfg = legacy_interfaces(cfg)
    ctx = check_config(cfg)
    for k in unknown_config_keys(cfg)
        # one id per key: maxlog counts per id, and one id for the whole loop would report the first key only
        @warn "Config: unknown key `$k` (not used by Obliqua$(get(REPLACED_KEYS, k, "")))" _id=Symbol("unknown_key_", k) maxlog=1
    end

    ob(name) = config_value(cfg, SEC_OB, name; ctx)
    so(name) = config_value(cfg, SEC_SO, name; ctx)
    mu(name) = config_value(cfg, SEC_MU, name; ctx)
    fl(name) = config_value(cfg, SEC_FL, name; ctx)
    ve(name) = config_value(cfg, SEC_VE, name; ctx)
    st(name) = config_value(cfg, SEC_ST, name; ctx)

    # optional real keys, checked for range; the default is the registry's
    ob_real(name; kw...) = config_real(config_table(cfg, SEC_OB), name, CONFIG_INDEX[(SEC_OB, name)].default; kw...)

    outpath = config_value(cfg, "params.out", "path")
    outpath == "out" && (outpath = OUT_DIR)

    # tail tolerance of the adaptive spectrum (legacy: modes and frequency hardcoded, as in LovePy)
    spectrum = ob("spectrum")
    hansen_tail_tol = spectrum == "adaptive" ? Float64(ob("hansen_tail_tol")) : nothing

    return (
        outpath = outpath, time = config_value(cfg, "params.out", "time"),
        # switches
        store_3D = true_if_true(ob("store_3D")), enforce_ec = true_if_true(ob("enforce_ec")),
        optimize_scales = true_if_true(ob("optimize_scales")), solid_shell = true_if_true(ob("solid_shell")),
        cap_LN = true_if_true(ob("cap_LN")),
        # segmentation
        min_frac = ob("min_frac"), visc_l = ob("visc_l"), interfaces = interior.interfaces_from_config(ob("interfaces")),
        # spectrum
        n = ob("n"), m = ob("m"), spectrum = spectrum, s_min = nothing_if_none(ob("s_min")),
        s_max = nothing_if_none(ob("s_max")), hansen_tail_tol = hansen_tail_tol, N_σ = ob("N_sigma"),
        p_min = ob("p_min"), p_max = ob("p_max"),
        # rheology
        material_μ = ob("material_mu"), material_κ = ob("material_k"), alpha = ob("alpha"),
        kelvin_delta = ob_real("kelvin_delta"; allow_zero=true), kelvin_eta_ratio = ob_real("kelvin_eta_ratio"),
        # solid modules
        module_solid = nothing_if_none(ob("module_solid")),
        ncalc = so("ncalc"), dr_min = so("dr_min"), dr_max = so("dr_max"), core = so("core"),
        inertial_terms = true_if_true(so("inertial_terms")), porosity_thresh = so("porosity_thresh"),
        core_props = so("core_props"),
        # core (core_props = "core")
        core_density = st("core_density"), core_shear = st("core_shear"), core_bulk = st("core_bulk"),
        # fluid modules (sigma_R_inf, sigma_R_prf, H_R and efficiency: fluid1d only)
        module_fluid = nothing_if_none(ob("module_fluid")),
        sigma_R = fl("sigma_R"), sigma_R_inf = fl("sigma_R_inf"), sigma_R_prf = fl("sigma_R_prf"), H_R = fl("H_R"),
        efficiency = fl("efficiency"),
        # fluid1d-relax options
        visc_fluid = Float64(fl("visc_fluid")), n_sub = Int(fl("n_sub")),
        fluid_criterion = Symbol(fl("fluid_criterion")), fluid_slip = Symbol(fl("slip")),
        fluid_pores = Symbol(fl("pores")),
        # mush module
        module_mushy = nothing_if_none(ob("module_mushy")), b_width = mu("b_width"), t_width = mu("t_width"),
        # Veitchii (whole column); the drag law has one value so far ("uniform", the drag rate sigma_R)
        drag_law = fl("drag_law"),
        veitchii = veitchii_config(ve, ob("n")),
        gas = gas_config(name -> config_value(cfg, SEC_GA, name; ctx), ctx, true_if_true(so("inertial_terms"))),
        # frequency tables (segments.jl: tables_on)
        tables = ob("tables") == "auto" ? :auto : true_if_true(ob("tables")), table_rtol_k = Float64(ob("table_rtol_k")),
        table_rtol_h = Float64(ob("table_rtol_h")), table_dx0 = Float64(ob("table_dx0")),
        table_prior = true_if_true(ob("table_prior")),
    )
end

