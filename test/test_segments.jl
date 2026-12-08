# Tests of the model assignment (src/segments.jl): model per phase, merging of neighbouring segments that share a
# model able to span phases, the checks on the assignment, the load rule of the stacking, and a whole-column run
# configured per phase against the earlier one-segment set-up.

using Test
using Obliqua

# model choice per phase as read_config returns it ("none" -> nothing)
mods(s, m, f) = (module_solid = s == "none" ? nothing : s, module_mushy = m == "none" ? nothing : m,
                 module_fluid = f == "none" ? nothing : f)

@testset "segments" begin
    is_seg = [(1, 3), (4, 6), (7, 10)]
    segs = ["solid", "mush", "fluid"]

    @testset "assignment and merging" begin
        # one model per phase: segments unchanged
        @test Obliqua.assign_segments(is_seg, segs, mods("solid1d", "interp", "fluid1d")) ==
              (is_seg, segs, ["solid1d", "interp", "fluid1d"])
        # solid1d-mush on solid and mush: one merged segment below the fluid
        @test Obliqua.assign_segments(is_seg, segs, mods("solid1d-mush", "solid1d-mush", "fluid0d")) ==
              ([(1, 6), (7, 10)], ["solid+mush", "fluid"], ["solid1d-mush", "fluid0d"])
        # fluid1d_relax on every phase: the whole column in one segment
        @test Obliqua.assign_segments(is_seg, segs, mods("fluid1d-relax", "fluid1d-relax", "fluid1d-relax")) ==
              ([(1, 10)], ["solid+mush+fluid"], ["fluid1d-relax"])
        # a model that does not span phases is not merged, even when repeated
        @test length(Obliqua.assign_segments([(1, 2), (3, 4)], ["solid", "solid"], mods("solid1d", "none", "none"))[1]) == 2
        # "none" is a model too (zero Love numbers), never merged
        @test Obliqua.assign_segments(is_seg, segs, mods("solid1d", "none", "none"))[3] == ["solid1d", "none", "none"]
    end

    @testset "assignment checks" begin
        # fluid1d_relax must cover the whole column
        @test_throws ArgumentError Obliqua.assign_segments(is_seg, segs, mods("solid1d", "none", "fluid1d-relax"))
        # a model assigned to a phase it cannot solve, and an unknown model
        @test_throws ArgumentError Obliqua.assign_segments(is_seg, segs, mods("fluid0d", "none", "none"))
        @test_throws ArgumentError Obliqua.assign_segments(is_seg, segs, mods("solid9d", "none", "none"))
        # two-phase moduli whenever a two-phase model is configured, on any phase
        @test Obliqua.uses_two_phase(mods("solid1d", "solid1d-mush", "none"))
        @test !Obliqua.uses_two_phase(mods("solid1d", "interp", "fluid1d"))
    end

    @testset "load rule of the stacking" begin
        @test Obliqua.is_loaded("solid", "fluid")
        @test Obliqua.is_loaded("solid+mush", "fluid")      # merged solid1d-mush segment under an ocean
        @test !Obliqua.is_loaded("mush", "fluid")           # as before: an interp mush is not loaded
        @test !Obliqua.is_loaded("solid", "mush")
        @test !Obliqua.is_loaded("solid+mush+fluid", "fluid")
    end

    @testset "whole column per phase equals the one-segment set-up" begin
        cfg0 = Obliqua.open_config(joinpath(TEST_DIR, "test.toml"))
        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, _ =
            Obliqua.load.load_interior_mush_full(joinpath(RES_DIR, "interior_data", "runtests_mantle.json"), false)
        perm      = Obliqua.interior.get_permeability(phi, cfg0)
        perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg0)
        bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg0)
        z = zeros(length(rho)); kl = fill(1e9, length(rho))   # melt bulk modulus [Pa]
        run(cfg) = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, copy(radius), visc, z, shear, bulk, bulkd,
                                     kl, phi, perm, cfg)

        # earlier set-up: interfaces above every viscosity so that get_layers returns one fluid segment
        cfg1 = deepcopy(cfg0)
        ob = cfg1["orbit"]["obliqua"]
        ob["module_solid"], ob["module_mushy"], ob["module_fluid"] = "solid1d", "none", "fluid1d-relax"
        ob["interfaces"] = visc_interfaces(1e30, 1e30)
        # per phase: the default thresholds give solid, mush and fluid layers, merged into one segment
        cfg2 = deepcopy(cfg0)
        ob = cfg2["orbit"]["obliqua"]
        ob["module_solid"] = ob["module_mushy"] = ob["module_fluid"] = "fluid1d-relax"

        prf1, blk1, nmk1, σ1, k1 = run(cfg1)
        prf2, blk2, nmk2, σ2, k2 = run(cfg2)
        @test nmk1 == nmk2 && σ1 == σ2
        @test k1 == k2 && prf1 == prf2 && blk1 == blk2
        # and the column does dissipate (not a pair of empty results)
        @test blk1 > 0 && all(x -> x <= 0, imag.(k1) .* sign.(σ1))
    end
end
