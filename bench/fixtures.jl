# Inputs of the benchmarks: the repository interiors and test/test.toml, with the changes of each case
# (bench/rules.md, "Inputs"). Included by runbench.jl.

const INTERIORS = ("runtests_mantle", "1d_test_earth", "test_mantle_mush_full_test")

"""Interior `name` of res/interior_data as the positional arguments of run_tides before the configuration."""
function interior_args(name::AbstractString)
    cfg = Obliqua.open_config(joinpath(ROOT, "test", "test.toml"))
    omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, _ =
        Obliqua.load.load_interior_mush_full(joinpath(ROOT, "res", "interior_data", name * ".json"), false)
    perm      = Obliqua.interior.get_permeability(phi, cfg)
    perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
    bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)
    z = zeros(length(rho))
    bulk_liq = fill(1e9, length(rho))          # melt bulk modulus [Pa], as in the tests
    return (omega = omega, axial = axial, ecc = ecc, sma = sma, S_mass = S_mass, rho = rho, radius = radius,
            visc = visc, bulk_visc = z, shear = shear, bulk = bulk, bulkd = bulkd, bulk_liq = bulk_liq, phi = phi,
            perm = perm)
end

const MODEL_SETUPS = Dict(
    # the solid segments of test/test.toml (its interfaces), no mush or fluid model
    "solid1d"            => ("solid1d", "none", "none", nothing),
    "solid1d-relax"      => ("solid1d-relax", "none", "none", nothing),
    "solid1d-mush"       => ("solid1d-mush", "none", "none", nothing),
    "solid1d-mush-relax" => ("solid1d-mush-relax", "none", "none", nothing),
    # the whole column in one segment
    "fluid1d-relax"      => ("solid1d", "none", "fluid1d-relax", 1e30),
    "veitchii"           => ("veitchii", "veitchii", "veitchii", nothing),
)

"""
    case_config(model; spectrum = :one, out = mktempdir(), top = Dict(), sections...)

test/test.toml with `model` on the whole interior (`MODEL_SETUPS`), one mode (2, 2, 1) or the adaptive spectrum of
degree 2 with orders 0 and 2 (`spectrum = :all`), the output folder `out`, and the keys of `top` in
`[orbit.obliqua]` and of `sections` (e.g. `solid = Dict("dr_min" => 30)`) in its sub-tables.
"""
function case_config(model; spectrum = :one, out = mktempdir(), top = Dict{String,Any}(), sections...)
    c = Obliqua.open_config(joinpath(ROOT, "test", "test.toml"))
    o = c["orbit"]["obliqua"]
    if spectrum === :one
        o["s_min"] = o["s_max"] = 1; o["m"] = [2]
    else
        o["s_min"] = o["s_max"] = "none"; o["m"] = [0, 2]
    end
    ms, mm, mf, v = MODEL_SETUPS[model]
    o["module_solid"], o["module_mushy"], o["module_fluid"] = ms, mm, mf
    v === nothing || (o["interfaces"][1]["value"] = o["interfaces"][2]["value"] = v)   # one fluid segment
    for (k, x) in top; o[k] = x; end
    for (sec, d) in sections, (k, x) in d
        get!(o, String(sec), Dict{String,Any}())[k] = x
    end
    c["params"]["out"]["path"] = out
    return c
end

"""run_tides on interior `a` (`interior_args`) with eccentricity `ecc` (the stored one by default) and `cfg`."""
run_case(a, cfg; ecc = a.ecc) = Obliqua.run_tides(a.omega, a.axial, Float64(ecc), a.sma, a.S_mass, a.rho,
                                                  copy(a.radius), a.visc, a.bulk_visc, a.shear, a.bulk, a.bulkd,
                                                  a.bulk_liq, a.phi, a.perm, cfg)

"""Recorded results of a run_tides return value: the Love number of the first mode with a nonzero frequency, the
power, the number of modes."""
function tide_results(r)
    i = something(findfirst(!iszero, r[4]), 1)
    return Dict{String,Any}("re_k" => real(r[5][i]), "im_k" => imag(r[5][i]), "power_W" => r[2],
                            "modes" => length(r[3]))
end

"""Cases over the interiors (one in quick mode)."""
interiors() = QUICK[] ? INTERIORS[end:end] : INTERIORS

"""Interiors of the solid models: those of their tests (solid mantle with a mush and a molten top)."""
solid_interiors() = QUICK[] ? ("runtests_mantle",) : ("runtests_mantle", "1d_test_earth")
