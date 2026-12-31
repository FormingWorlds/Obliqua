const TIER = :unit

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
        # a two-phase mush needs the same model below it: on its own it would be solved as if it sat on the core
        for m in ("solid1d-mush", "solid1d-mush-relax"), s in ("solid1d", "solid1d-relax", "none")
            err = try Obliqua.assign_segments(is_seg, segs, mods(s, m, "fluid0d")); nothing catch e; e end
            @test err isa ArgumentError && occursin("set module_solid to $m", err.msg)
        end
        # a mush that starts at the core is fine, and so is the same model in the solid
        @test Obliqua.assign_segments([(1, 6), (7, 10)], ["mush", "fluid"], mods("solid1d", "solid1d-mush", "fluid0d"))[3] ==
              ["solid1d-mush", "fluid0d"]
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

    @testset "optimize_scales changes the numerics, not the result" begin
        cfg = Obliqua.open_config(joinpath(TEST_DIR, "test.toml"))
        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, _ =
            Obliqua.load.load_interior_mush_full(joinpath(RES_DIR, "interior_data", "runtests_mantle.json"), false)
        perm, phi = Obliqua.interior.limit_porosity(Obliqua.interior.get_permeability(phi, cfg), phi, cfg)
        bulkd = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)
        o = cfg["orbit"]["obliqua"]
        # m = 0 adds the static mode (σ = 0), which is solved with solid1d-equil-relax
        o["module_mushy"] = o["module_fluid"] = "none"; o["m"] = [0, 2]; o["s_min"], o["s_max"] = 0, 1
        function run(model, opt)
            o["module_solid"] = model; o["optimize_scales"] = opt
            return Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, copy(radius), visc, zeros(length(rho)), shear, bulk,
                                     bulkd, fill(1e9, length(rho)), phi, perm, cfg)
        end
        for model in ("solid1d", "solid1d-mush", "solid1d-relax", "solid1d-mush-relax")
            x, y = run(model, false), run(model, true)
            @test any(iszero, x[4]) && x[2] > 0
            @test y[5] ≈ x[5] rtol = 1e-8
            @test y[2] ≈ x[2] rtol = 1e-8
            @test y[1] ≈ x[1] rtol = 1e-8
        end
        # the scales are optimised indeed: for solid1d they differ from the default ones
        prec, precc = Obliqua.prec, Obliqua.precc
        r, ρ = prec.([3e6, 4e6, 5e6, 6e6]), prec.([5e3, 4e3, 3e3])
        p0 = prec.([6e6, 3e24, 6.67e-11])
        s = Obliqua.solid1d.common.optimize_scales(r[2:end], ρ, prec.([10.0, 9.0, 8.0]), fill(precc(1e11 + 1e9im), 3),
                                                   fill(precc(2e11), 3), prec(1e-5), 2, p0)
        @test all(>(0), s) && s != p0
    end

    @testset "whole column per phase equals the one-segment set-up" begin
        cfg0 = Obliqua.open_config(joinpath(TEST_DIR, "test.toml"))
        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, _ =
            Obliqua.load.load_interior_mush_full(joinpath(RES_DIR, "interior_data", "runtests_mantle.json"), false)
        perm      = Obliqua.interior.get_permeability(phi, cfg0)
        perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg0)
        bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg0)
        z = zeros(length(rho)); kl = fill(1e9, length(rho))   # melt bulk modulus [Pa]
        run(cfg) = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, copy(radius), visc, z, shear, bulk, bulkd,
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

# Heating of single segments: the interp mush edges and the tidal work of each segment before loading

@testset "Heat at the edges of an interpolated mush" begin
    r = [3.0e6, 3.5e6, 4.5e6, 6.0e6]
    dv = (4π / 3) .* diff(r .^ 3)
    σ = 1e-5
    R = r[end]
    q, k, _ = Obliqua.run_interp(0., r, R, 0., 0.)
    @test all(iszero, q) && iszero(k)

    # The upper tail alone exceeds the degree 2 cap of 3 on |Im k|.
    out = (prf = [0. 0. 1.], kT = zeros(ComplexF64, 1, 2), kL = zeros(ComplexF64, 1, 2),
           (Symbol("m", x) => zeros(1, 1, 1, 3) for x in ("μ", "κ", "l", "f", "d"))...)
    s = (iseg = 2, i_start = 3)
    c = (cap_LN = true, t_width = 0.2, b_width = 0.2)
    Obliqua.interp_upper!(out, s, 1, σ, 2, [(1, 2), (3, 3)], (;r), (;R, dv), c)
    @test imag(out.kT[1, 1]) ≈ -3
    @test sum(out.prf[1, 1:2] .* dv[1:2]) ≈ 15R * σ / (8π * Obliqua.G) rtol=1e-12
    @test 0 < out.prf[1, 1] < out.prf[1, 2] < out.prf[1, 3]
end

@testset "Work before loading and at the lower edge of a mush" begin
    cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
    ob = cfg["orbit"]["obliqua"]
    ob["cap_LN"], ob["enforce_ec"] = true, false
    ob["mushy"]["b_width"] = 0.2
    c = Obliqua.read_config(cfg)
    cells = [(1, 2), (3, 4)]
    r = [3e6, 3.5e6, 4e6, 4.5e6, 6e6]
    σ = 1e-5
    work(k) = -imag(k) * 5r[end] * σ / (8π * Obliqua.G)

    function solve(radii, models, frequencies)
        fluid = models[2] == "fluid0d"
        segments = ["solid", fluid ? "fluid" : "mush"]
        ϕ = repeat([0., fluid ? 1. : 0.3], inner=2)
        η = repeat([1e16, fluid ? 0.1 : 1e9], inner=2)
        p = Obliqua.interior.prepare_profiles(fill(4500., 4), fill(4500., 4), radii, η, fill(1e18, 4),
            fill(6.5e10, 4), fill(1.8e11, 4), fill(1e11, 4), fill(1e10, 4), ϕ, zeros(4))
        b = Obliqua.interior.planet_structure(p, c)
        N = length(frequencies)
        spec = (nmk = [(2, 2, 1), (2, 2, 2)][1:N], σ_range = frequencies, X_hansen = ones(N), ecc = 0.05)
        mod = Obliqua.complex_moduli(frequencies, p, c, N)
        out = Obliqua.solve_segments(segments, cells, models, spec, N, p, b, mod, c)
        return out, p, b, spec, segments
    end

    @testset "Separate solid and fluid work" begin
        out, _, b = solve(r, ["solid0d", "fluid0d"], [σ])
        solid, fluid = work.(out.kT)
        @test solid > fluid > 0
        @test sum(out.prf[1, 1:2] .* b.dv[1:2]) ≈ solid rtol=1e-12
        @test sum(out.prf[1, 3:4] .* b.dv[3:4]) ≈ fluid rtol=1e-12
    end

    @testset "Capped heat from below" begin
        # The thin solid concentrates its work in a small volume, so the mush reaches the degree 2 cap.
        thin = [3e6, 3.001e6, 3.002e6, 4.5e6, 6e6]
        out, _, b = solve(thin, ["solid0d", "interp"], [σ])
        @test imag(out.kT[1, 2]) ≈ -3
        @test sum(out.prf[1, 3:4] .* b.dv[3:4]) ≈ work(out.kT[1, 2]) rtol=1e-12
        @test 0 < out.prf[1, 4] < out.prf[1, 3] < out.prf[1, 2]
    end

    @testset "Static tide in a mush above a 1D solid" begin
        function spectrum(frequencies)
            out, p, b, spec, segments = solve(r, ["solid1d", "interp"], frequencies)
            N = length(frequencies)
            k = Obliqua.stack_segments!(out, segments, cells, spec.nmk, frequencies, N)
            @test all(isfinite, out.kT) && all(isfinite, out.kL) && all(isfinite, k)
            if N == 2
                @test iszero(out.kT[2, 2]) && iszero(out.kL[2, 2])
            end
            return mktempdir() do dir
                Obliqua.output_spectrum(out, k, spec.nmk, frequencies, spec.X_hansen, N, segments,
                    cells, p, b, merge(c, (outpath = dir,)), 7.1664e22, 2.21740365e7)
            end
        end
        heat, power = spectrum([σ])
        with_static, total = spectrum([σ, 0.])
        @test power > 0 && total ≈ power
        @test with_static ≈ heat
        @test all(>(0), heat)
    end
end
