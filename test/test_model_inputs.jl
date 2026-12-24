# Tests of MODEL_INPUTS (src/segments.jl), the profiles each model reads, from which the documentation renders its table
# of inputs: with one model configured, the output changes when a listed profile changes by 10 %, and is bit-identical
# when every other profile is NaN.

using Test
using Obliqua

const INP_PROFILES = (:rho, :rho_liq, :radius, :visc, :bulk_visc, :shear, :bulk, :bulkd, :bulk_liq, :phi, :perm)

"""Two-layer mantle with a porous top layer; the fluid models get a fluid viscosity."""
inp_profiles(phase) = (rho = [3300.0, 3234.0], rho_liq = [3300.0, 2640.0], radius = [700e3, 1521.6e3, 1821.6e3],
                       visc = phase == "fluid" ? [1e3, 1e3] : [1e15, 1e15], bulk_visc = [1e16, 1e16],
                       shear = [60e9, 60e9], bulk = [200e9, 200e9], bulkd = [200e9, 100e9], bulk_liq = [10e9, 10e9],
                       phi = [0.0, 0.1], perm = [0.0, 1e-4])

"""Configuration with `model` alone, every layer in one phase by a radius interface, and viscoelastic moduli."""
function inp_config(model)
    phase = model in ("fluid0d", "fluid1d") ? "fluid" : model == "interp" ? "mush" : "solid"
    cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
    cfg["params"]["out"]["path"] = mktempdir()
    o = cfg["orbit"]["obliqua"]
    for (key, p) in (("module_solid", "solid"), ("module_mushy", "mush"), ("module_fluid", "fluid"))
        o[key] = (p == phase || model == "fluid1d-relax") ? model : "none"
    end
    o["material_mu"] = o["material_k"] = "maxwell"
    o["interfaces"] = phase == "solid" ? [Dict{String,Any}("lower" => "solid", "upper" => "mush", "variable" => "radius", "value" => 1e9)] :
                      phase == "fluid" ? [Dict{String,Any}("lower" => "mush", "upper" => "fluid", "variable" => "radius", "value" => 0.0)] :
                      Dict{String,Any}[]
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

    # interp spreads the heating of its neighbours: alone it has none, so its entry is checked by the list above only
    for model in sort(setdiff(collect(keys(Obliqua.MODEL_INPUTS)), ["interp"]))
        cfg, phase = inp_config(model)
        a = inp_profiles(phase)
        reads = Obliqua.MODEL_INPUTS[model]
        y0 = inp_run(a, cfg)
        @test all(x -> all(isfinite, x), y0)
        # a listed profile changes the output (10 % less melt density and drained modulus keeps both valid; 10 % larger
        # radii scale the whole planet)
        for x in reads
            changed = merge(a, (x => (x in (:rho_liq, :bulkd) ? 0.9 : 1.1) .* getfield(a, x),))
            @test !isequal(inp_run(changed, cfg), y0)
        end
        # the other profiles are not read: NaN in all of them leaves the output bit-identical
        unread = setdiff(INP_PROFILES, reads)
        @test isequal(inp_run(merge(a, NamedTuple(x => fill(NaN, 2) for x in unread)), cfg), y0)
    end
end
