"""Two-layer mantle with a porous top layer; the fluid models get a fluid viscosity. For interp, 2 equal layers of 4."""
function inp_profiles(phase)
    a = (rho = [3300.0, 3234.0], rho_liq = [3300.0, 2640.0], radius = [700e3, 1521.6e3, 1821.6e3],
         visc = phase == "fluid" ? [1e3, 1e3] : [1e15, 1e15], bulk_visc = [1e16, 1e16], shear = [60e9, 60e9],
         bulk = [200e9, 200e9], bulkd = [200e9, 100e9], bulk_liq = [10e9, 10e9], phi = [0.0, 0.1], perm = [0.0, 1e-4])
    return phase == "mush" ? merge(map(x -> x[[1, 2, 2, 2]], a), (radius = [700e3, 1100e3, 1300e3, 1500e3, 1821.6e3],)) : a
end

"""Copy of the profiles `a` with each of the profiles `names` multiplied by `f` at the indices `at`."""
inp_scale(a, names, f, at) = merge(a, NamedTuple(x => [i in at ? f * v : v for (i, v) in pairs(a[x])] for x in names))

"""
Configuration with `model` alone, every layer in one phase by a radius interface, and viscoelastic moduli. interp gets
the layers between 1100 and 1500 km, solid0d those below and fluid0d those above.
"""
function inp_config(model)
    phase = model in ("fluid0d", "fluid1d") ? "fluid" : model == "interp" ? "mush" : "solid"
    cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
    cfg["params"]["out"]["path"] = mktempdir()
    o = cfg["orbit"]["obliqua"]
    o["module_solid"], o["module_mushy"], o["module_fluid"] = model == "interp" ? ("solid0d", model, "fluid0d") :
        map(p -> p == phase || model == "fluid1d-relax" ? model : "none", ("solid", "mush", "fluid"))
    o["material_mu"] = o["material_k"] = "maxwell"
    top_solid, top_mush = phase == "solid" ? (1e9, 2e9) : phase == "fluid" ? (-1.0, 0.0) : (1100e3, 1500e3)
    o["interfaces"] = [Dict{String,Any}("lower" => "solid", "upper" => "mush", "variable" => "radius", "value" => top_solid),
                       Dict{String,Any}("lower" => "mush", "upper" => "fluid", "variable" => "radius", "value" => top_mush)]
    return cfg, phase
end

"""Tidal response of the test profiles on a synchronous orbit."""
function inp_tides(a, cfg)
    return Obliqua.run_tides(4.11e-5, 4.11e-5, 0.0048, 4.218e8, 1.898e27, a.rho, a.rho_liq, a.radius, a.visc,
                            a.bulk_visc, a.shear, a.bulk, a.bulkd, a.bulk_liq, a.phi, a.perm, cfg)
end

"""Heating profile, total heating and Love numbers of `run_tides` for the profiles `a`."""
function inp_run(a, cfg)
    out = inp_tides(a, cfg)
    return (out[1], out[2], out[5])
end
