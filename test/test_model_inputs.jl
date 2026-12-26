# MODEL_INPUTS (src/segments.jl), rendered as the table of inputs in the documentation: with one model configured, a
# 10 % change of a listed profile changes the output, and NaN in all the others leaves it bit-identical. interp has no
# heating of its own, so it runs between solid0d and fluid0d, and only the profiles of its own layers change.

using Test
using Obliqua

const INP_PROFILES = (:rho, :rho_liq, :radius, :visc, :bulk_visc, :shear, :bulk, :bulkd, :bulk_liq, :phi, :perm)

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

"""Heating profile, total heating and Love numbers of `run_tides` for the profiles `a`."""
function inp_run(a, cfg)
    out = Obliqua.run_tides(4.11e-5, 4.11e-5, 0.0048, 4.218e8, 1.898e27, a.rho, a.rho_liq, a.radius, a.visc,
                            a.bulk_visc, a.shear, a.bulk, a.bulkd, a.bulk_liq, a.phi, a.perm, cfg)
    return (out[1], out[2], out[5])
end

@testset "model inputs" begin
    # every model with a solver has an entry (veitchii has none in this version), and only profiles of run_tides,
    # among them the density and the radii that every model reads
    @test issetequal(keys(Obliqua.MODEL_INPUTS), setdiff(keys(Obliqua.MODEL_INFO), ("none", "veitchii")))
    @test all(v -> v ⊆ INP_PROFILES && allunique(v) && (:rho, :radius) ⊆ v, values(Obliqua.MODEL_INPUTS))

    for model in sort(collect(keys(Obliqua.MODEL_INPUTS)))
        cfg, phase = inp_config(model)
        a = inp_profiles(phase)
        reads = Obliqua.MODEL_INPUTS[model]
        y0 = inp_run(a, cfg)
        @test all(x -> all(isfinite, x), y0)
        layers, radii = model == "interp" ? (2:3, 3:3) : (1:2, 1:3)
        @test all(>(0), y0[1][layers]) || model == "solid1d-equil-relax"     # heating to compare
        # a listed profile changes the output (10 % less melt density and drained modulus keeps both valid; 10 % larger
        # radii scale the whole planet, and for interp move the boundary between its 2 layers)
        for x in setdiff(reads, model == "interp" ? (:rho,) : ())
            at = x == :radius ? radii : layers
            @test !isequal(inp_run(inp_scale(a, (x,), x in (:rho_liq, :bulkd) ? 0.9 : 1.1, at), cfg), y0)
        end
        # interp reads the density for the heating per unit mass: with mass moved between its 2 layers, the planet below
        # fluid0d has the same mass, so the Love numbers and the heating per unit volume stay
        if model == "interp"
            mass = a.rho .* diff(a.radius .^ 3)
            rho = a.rho .* [1.0, 1.1, 1 - 0.1 * mass[2] / mass[3], 1.0]
            y = inp_run(merge(a, (rho = rho,)), cfg)
            @test y[3] ≈ y0[3] rtol = 1e-12
            @test y[1] .* rho ≈ y0[1] .* a.rho rtol = 1e-12
        end
        # the other profiles are not read: NaN in all of them leaves the output bit-identical
        unread = setdiff(INP_PROFILES, reads)
        @test isequal(inp_run(inp_scale(a, unread, NaN, layers), cfg), y0)
    end
end
