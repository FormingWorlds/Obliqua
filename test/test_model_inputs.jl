const TIER = :unit

# MODEL_INPUTS (src/segments.jl), rendered as the table of inputs in the documentation: with one model configured, a
# 10 % change of a listed profile changes the output, and NaN in all the others leaves it bit-identical. interp has no
# heating of its own, so it runs between solid0d and fluid0d, and only the profiles of its own layers change.

using Test
using Obliqua

const INP_PROFILES = (:rho, :rho_liq, :radius, :visc, :bulk_visc, :shear, :bulk, :bulkd, :bulk_liq, :phi, :perm)

include("model_profiles.jl")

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
