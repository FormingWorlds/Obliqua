# Inputs of the benchmarks: the repository interiors and test/test.toml, with the changes of each case
# (bench/rules.md, "Inputs"). Included by runbench.jl.

# interiors of res/interior_data; quick mode uses the last one
const INTERIORS = ("runtests_mantle", "1d_test_earth", "test_mantle_mush_full_test")

"""Interior `name` of res/interior_data as the positional arguments of run_tides before the configuration."""
function interior_args(name::AbstractString)
    cfg = Obliqua.open_config(joinpath(ROOT, "test", "test.toml"))
    omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, _ =
        Obliqua.load.load_interior_mush_full(joinpath(ROOT, "res", "interior_data", name * ".json"), false)
    # permeability, porosity limits and drained bulk modulus as a caller of run_tides prepares them
    perm      = Obliqua.interior.get_permeability(phi, cfg)
    perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
    bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)
    z = zeros(length(rho))                     # no bulk viscosity: run_tides falls back to visc / phi where needed
    bulk_liq = fill(1e9, length(rho))          # melt bulk modulus [Pa], as in the tests
    rho_liq = copy(rho)                        # the files give no melt density: equal phase densities
    return (omega = omega, axial = axial, ecc = ecc, sma = sma, S_mass = S_mass, rho = rho, rho_liq = rho_liq, radius = radius,
            visc = visc, bulk_visc = z, shear = shear, bulk = bulk, bulkd = bulkd, bulk_liq = bulk_liq, phi = phi,
            perm = perm)
end

# model per case => (module_solid, module_mushy, module_fluid)
const MODEL_SETUPS = Dict(
    # the solid segment only (interfaces of test/test.toml): the mush and fluid layers get no model
    "solid1d"            => ("solid1d", "none", "none"),
    "solid1d-relax"      => ("solid1d-relax", "none", "none"),
    "solid1d-mush"       => ("solid1d-mush", "none", "none"),
    "solid1d-mush-relax" => ("solid1d-mush-relax", "none", "none"),
    # the whole column: one model on every phase, so run_tides merges the segments into one
    "fluid1d-relax"      => ("fluid1d-relax", "fluid1d-relax", "fluid1d-relax"),
    # "veitchii"         => ("veitchii", "veitchii", "veitchii"),    # blocked for now (EXPERIMENTAL, src/config.jl)
)

"""
    case_config(model; spectrum = :one, out = mktempdir(), top = Dict(), sections...)

test/test.toml with the modules of `model` (`MODEL_SETUPS`), one mode (2, 2, 1) or the adaptive spectrum of
degree 2 with orders 0 and 2 (`spectrum = :all`), the output folder `out`, and the keys of `top` in
`[orbit.obliqua]` and of `sections` (e.g. `solid = Dict("dr_min" => 30)`) in its sub-tables.
"""
function case_config(model; spectrum = :one, out = mktempdir(), top = Dict{String,Any}(), sections...)
    c = Obliqua.open_config(joinpath(ROOT, "test", "test.toml"))
    o = c["orbit"]["obliqua"]
    # modes: one (2, 2, 1), or every mode the Hansen spectrum keeps
    if spectrum === :one
        o["s_min"] = o["s_max"] = 1; o["m"] = [2]
    else
        o["s_min"] = o["s_max"] = "none"; o["m"] = [0, 2]
    end
    o["module_solid"], o["module_mushy"], o["module_fluid"] = MODEL_SETUPS[model]
    # changes of the case: keys of [orbit.obliqua], then of its sub-tables
    for (k, x) in top; o[k] = x; end
    for (sec, d) in sections, (k, x) in d
        get!(o, String(sec), Dict{String,Any}())[k] = x
    end
    isdefined(Obliqua, :CONFIG_KEYS) || legacy_keys!(o)
    c["params"]["out"]["path"] = out            # a new folder by default, so the case starts cold
    return c
end

"""
Old phase viscosities for `o`, so that an A/B comparison can run a version of Obliqua from before the interfaces. The opposite
direction, old keys read by the present code, is `Obliqua.legacy_interfaces`.
"""
function legacy_keys!(o)
    o["visc_sus"], o["visc_lus"] = (i["value"] for i in o["interfaces"])
    o["visc_s"] = 1e22
    if o["module_fluid"] == "fluid1d-relax"     # the whole column as one fluid segment
        o["module_solid"] = o["module_mushy"] = "none"
        o["visc_sus"] = o["visc_lus"] = 1e30
    end
    return o
end

"""
The profiles of interior `a` in the order run_tides and prepare_profiles take them, from the density to the
permeability. A version of Obliqua from before the melt density argument (run_tides with 16 arguments) gets them
without `rho_liq`, so an A/B comparison can run it.
"""
profiles(a) = (a.rho, (any(m -> m.nargs == 18, methods(Obliqua.run_tides)) ? (a.rho_liq,) : ())..., copy(a.radius),
               a.visc, a.bulk_visc, a.shear, a.bulk, a.bulkd, a.bulk_liq, a.phi, a.perm)

"""run_tides on interior `a` (`interior_args`) with eccentricity `ecc` (the stored one by default) and `cfg`."""
run_case(a, cfg; ecc = a.ecc) = Obliqua.run_tides(a.omega, a.axial, Float64(ecc), a.sma, a.S_mass, profiles(a)..., cfg)

"""Recorded results of a run_tides return value: the Love number of the first mode with a nonzero frequency, the
power, the number of modes."""
function tide_results(r)
    i = something(findfirst(!iszero, r[4]), 1)  # r[4]: forcing frequencies, r[5]: Love numbers
    return Dict{String,Any}("re_k" => real(r[5][i]), "im_k" => imag(r[5][i]), "power_W" => r[2],
                            "modes" => length(r[3]))
end

"""Cases over the interiors (one in quick mode)."""
interiors() = QUICK[] ? INTERIORS[end:end] : INTERIORS

"""Interiors of the solid models: those of their tests (solid mantle with a mush and a molten top)."""
solid_interiors() = QUICK[] ? ("runtests_mantle",) : ("runtests_mantle", "1d_test_earth")
