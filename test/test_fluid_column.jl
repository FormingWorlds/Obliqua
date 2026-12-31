const TIER = :integration

using Test, Obliqua, LoggingExtras
const CMN1 = Obliqua.fluid1d_relax.common

@testset "Tides in a fluid column" begin
    @testset "run_tides: whole column and new profiles" begin
        interior_json_path = joinpath(RES_DIR, "interior_data", "runtests_mantle.json")
        cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
        cfg["orbit"]["obliqua"]["spectrum"] = "adaptive"
        cfg["orbit"]["obliqua"]["s_min"] = "none"
        cfg["orbit"]["obliqua"]["s_max"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"
        # viscoelastic drained frame, so that the bulk viscosity enters the complex bulk moduli
        cfg["orbit"]["obliqua"]["material_k"] = "andrade"
        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)
        perm = Obliqua.interior.get_permeability(phi, cfg)
        perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
        bulkd = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)
        bulk_l = 1e9  # melt bulk modulus [Pa] in every layer

        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d-mush-relax"
        cfg["orbit"]["obliqua"]["module_fluid"] = "fluid0d"
        out_ref = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, visc ./ (phi .+ 1e-15), shear,
                                    bulk, bulkd, fill(bulk_l, length(rho)), phi, perm, cfg)

        # the melt bulk modulus profile enters the mush solver: a softer melt changes k where a layer is porous
        # (the test interior has porous layers, so the comparison cannot pass by being skipped)
        @test any(phi .> Float64(cfg["orbit"]["obliqua"]["solid"]["porosity_thresh"]))
        outKl = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, visc ./ (phi .+ 1e-15), shear,
                                  bulk, bulkd, fill(bulk_l / 10, length(rho)), phi, perm, cfg)
        @test maximum(abs.(outKl[5] .- out_ref[5])) > 0
        # the bulk viscosity profile enters the complex bulk moduli
        outζ = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, 1e-3 .* visc ./ (phi .+ 1e-15),
                                 shear, bulk, bulkd, fill(bulk_l, length(rho)), phi, perm, cfg)
        @test maximum(abs.(outζ[5] .- out_ref[5])) > 0
        # A zero bulk viscosity selects visc / phi.
        out0 = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, zeros(length(rho)), shear, bulk,
                                 bulkd, fill(bulk_l, length(rho)), phi, perm, cfg)
        @test out0[5] == out_ref[5]
        # a bulk viscosity profile of the wrong length is refused
        @test_throws ArgumentError Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, zeros(2), shear,
                                                     bulk, bulkd, fill(bulk_l, length(rho)), phi, perm, cfg)
        # the two-phase solvers need a positive melt bulk modulus in every layer: zeros or a wrong length are refused
        @test_throws ArgumentError Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc,
                                                     visc ./ (phi .+ 1e-15), shear, bulk, bulkd,
                                                     zeros(length(rho)), phi, perm, cfg)
        @test_throws ArgumentError Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc,
                                                     visc ./ (phi .+ 1e-15), shear, bulk, bulkd,
                                                     fill(bulk_l, 2), phi, perm, cfg)
        # a one-phase solver does not read the two-phase profiles: zeros (a one-phase rheology) run without a warning
        # and give the same Love numbers as a positive melt modulus
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d-relax"
        run_one(kl, kd) = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, visc ./ (phi .+ 1e-15),
                                            shear, bulk, kd, kl, phi, perm, cfg)
        out_pos = run_one(fill(bulk_l, length(rho)), bulkd)
        out_nil = @test_logs min_level=Logging.Warn run_one(zeros(length(rho)), zeros(length(rho)))
        @test out_nil[5] == out_pos[5]
        @test out_nil[2] == out_pos[2]
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d-mush-relax"

        # whole-column model: one fluid segment spanning the interior, layers classified by fluid1d_relax itself
        cfg["orbit"]["obliqua"]["module_fluid"] = "fluid1d-relax"
        # with the segments of test.toml's interfaces it refuses to run
        @test_throws ArgumentError Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc,
                                                     visc ./ (phi .+ 1e-15), shear, bulk, bulkd,
                                                     fill(bulk_l, length(rho)), phi, perm, cfg)
        cfg["orbit"]["obliqua"]["interfaces"] = visc_interfaces(1e30, 1e30)
        cfg["orbit"]["obliqua"]["enforce_ec"] = false
        # m = 0 adds modes with negative (and zero) forcing frequency, sigma = -s * omega
        cfg["orbit"]["obliqua"]["m"] = [0, 2]
        # resolve the poroelastic boundary layer at the solid -> mush front near the CMB (with the front an exact grid
        # face, test.toml's 300/3000 m grid leaves a ~4 % closure error there; 100/1000 m: < 0.5 %)
        cfg["orbit"]["obliqua"]["solid"]["dr_min"] = 100
        cfg["orbit"]["obliqua"]["solid"]["dr_max"] = 1000
        run_col(melt=rho) = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, melt, radius, visc, visc ./ (phi .+ 1e-15), shear,
                                      bulk, bulkd, fill(bulk_l, length(rho)), phi, perm, cfg)
        dv = 4π / 3 .* (radius[2:end] .^ 3 .- radius[1:end-1] .^ 3)
        # without rescaling, the heating of the solution itself closes the energy budget to the discretisation error
        prf_raw, blk_raw, _, _, _ = run_col()
        @test abs(sum(prf_raw .* rho .* dv) / blk_raw - 1) < 2e-2
        @test_throws "rho_liq" run_col(rho[1:end-1])
        # Keep the bulk density and set the melt density to 80 % of the grain density.
        light = rho .* (0.8 ./ (1 .- 0.2 .* phi))
        prf_light, blk_light, _, _, _ = run_col(light)
        @test abs(sum(prf_light .* rho .* dv) / blk_light - 1) < 2e-2
        @test !isapprox(blk_light, blk_raw)
        cfg["orbit"]["obliqua"]["enforce_ec"] = true
        # the caller's arrays are not changed: the radius keeps its CMB value
        r_in = copy(radius)
        power_prf, power_blk, nmk, σ_range, LNk = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc,
                                                                   visc ./ (phi .+ 1e-15), shear, bulk, bulkd,
                                                                   fill(bulk_l, length(rho)), phi, perm, cfg)
        @test radius == r_in
        @test all(isfinite, LNk)
        @test any(σ_range .< 0) && any(σ_range .> 0)
        # strictly dissipative at every non-zero forcing frequency of either sign (a mode clamped by the final
        # passivity backstop would have Im k = 0 exactly and fail here)
        @test all(sign.(σ_range[.!iszero.(σ_range)]) .* imag.(LNk[.!iszero.(σ_range)]) .< 0)
        @test all(imag.(LNk[iszero.(σ_range)]) .== 0)                         # real k at zero frequency
        # pinned whole-column Love numbers (layered profile, 100/1000 m grid): the equilibrium tide and the (2, 2, 1)
        # mode; rtol 1e-8 leaves room for BLAS rounding only
        @test nmk[1] == (2, 0, 0) && nmk[6] == (2, 2, 1)
        @test isapprox(LNk[1], 0.9022678249072711; rtol = 1e-8)
        @test isapprox(LNk[6], 0.8959699791265827 - 0.00045122498298185055im; rtol = 1e-8)
        @test isapprox(power_blk, 131038706.83438176; rtol = 1e-8)
        # The imaginary part sets the tidal power and needs its own relative tolerance.
        @test isapprox(imag(LNk[6]), -0.00045122498298185055; rtol = 1e-6)
        # a non-finite column solution stops the run (finite inputs never reach it: LAPACK refuses Inf/NaN first)
        @test_throws ErrorException Obliqua.check_finite((sol = (finite = false,),), 1e-5, "liquid")
        @test Obliqua.check_finite((sol = (finite = true,),), 1e-5, "liquid")
    end

    @testset "run_tides: melt below porosity_thresh keeps its fraction (Gassmann layers)" begin
        # Below the porosity threshold only the permeability vanishes.
        # The elastic frame gives one undrained Gassmann modulus per layer.
        interior_json_path = joinpath(RES_DIR, "interior_data", "runtests_mantle.json")
        cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
        o = cfg["orbit"]["obliqua"]
        o["spectrum"] = "adaptive"; o["s_min"] = "none"; o["s_max"] = "none"
        o["module_mushy"] = "none"; o["material_k"] = "elastic"; o["enforce_ec"] = false
        o["module_solid"] = "solid1d-mush-relax"; o["module_fluid"] = "fluid1d-relax"
        o["interfaces"] = visc_interfaces(1e30, 1e30); o["m"] = [0, 2]
        o["solid"]["dr_min"] = 100; o["solid"]["dr_max"] = 1000
        thr = 0.03; o["solid"]["porosity_thresh"] = thr
        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)
        N = length(rho); kl = fill(1e9, N)
        dv = 4π / 3 .* (radius[2:end] .^ 3 .- radius[1:end-1] .^ 3)
        perm, phi_l = Obliqua.interior.limit_porosity(Obliqua.interior.get_permeability(phi, cfg), copy(phi), cfg)
        sub = findall(0 .< phi .< thr)
        @test length(sub) == 2                                   # two such layers (phi 1.3e-4 and 8.3e-3)
        @test phi_l == phi                                       # the melt fraction is not zeroed
        @test all(iszero, perm[phi .< thr]) && all(perm[phi .>= thr] .> 0)
        bulkd = bulk .* (1 .- phi ./ 0.9)                        # Nur-type frame, v_c = 0.9
        Ku(b, bd, p, idx) = [real(CMN1.gassmann(complex(bd[i]), complex(b[i]), 1e9, p[i])) for i in idx]
        @test all(bulkd[sub] .< Ku(bulk, bulkd, phi, sub) .< bulk[sub])   # undrained: between frame and grain
        ζ = visc ./ (ifelse.(phi .< thr, 0.0, phi) .+ 1e-15)
        col(p, b, bd, k) = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, ζ, shear, b, bd, kl,
                                             p, k, cfg)
        # Compare non-porous layers at bulk = bulkd = K_u with zero melt at K_s.
        function as_nonporous(b, bd, p, idx; undrained = true)
            pR = copy(p); bR = copy(b); bdR = copy(bd)
            if undrained
                bR[idx] .= bdR[idx] .= Ku(b, bd, p, idx)
            end
            pR[idx] .= 0
            return pR, bR, bdR
        end
        new = col(phi_l, bulk, bulkd, perm)
        ref = col(as_nonporous(bulk, bulkd, phi, sub)..., perm)
        old = col(as_nonporous(bulk, bulkd, phi, sub; undrained = false)..., perm)
        @test isapprox(new[5], ref[5]; rtol = 1e-12) && isapprox(new[2], ref[2]; rtol = 1e-12)
        # discriminating: K_s instead of K_u moves k(2,2,1) by 7e-4 of Im k
        dk(a, b) = (i = findfirst(==((2, 2, 1)), b[3]); abs(a[5][i] - b[5][i]) / abs(imag(b[5][i])))
        @test dk(old, ref) > 3e-4
        nz = .!iszero.(new[4])
        @test all(sign.(new[4][nz]) .* imag.(new[5][nz]) .< 0)                 # passive
        @test abs(sum(new[1] .* rho .* dv) / new[2] - 1) < 2e-3                 # closure as with K_s (5e-4)
        # continuity at the threshold: just below layer 2's melt fraction the layer is porous with its own permeability.
        # It is undrained at the tidal frequency, so k is within 1e-5 of the Gassmann layer; K_s is 7e-4 off.
        o["solid"]["porosity_thresh"] = 0.008
        perm8, _ = Obliqua.interior.limit_porosity(Obliqua.interior.get_permeability(phi, cfg), copy(phi), cfg)
        porous = col(phi, bulk, bulkd, perm8)
        @test dk(new, porous) < 5e-5
        @test dk(old, porous) > 3e-4

        # solid1d-mush: a mush layer (top of the solid segment) below the threshold gets the same treatment
        o["solid"]["porosity_thresh"] = thr
        o["module_solid"] = "solid1d-mush"; o["module_fluid"] = "fluid0d"
        o["interfaces"] = visc_interfaces(5e13, 5e5)
        phiS = copy(phi); phiS[8] = 0.01                         # layer 8: top of the solid segment
        bdS = bulk .* (1 .- phiS ./ 0.9)
        permS, _ = Obliqua.interior.limit_porosity(Obliqua.interior.get_permeability(phiS, cfg), copy(phiS), cfg)
        newS = col(phiS, bulk, bdS, permS)
        refS = col(as_nonporous(bulk, bdS, phiS, [8])..., permS)
        oldS = col(as_nonporous(bulk, bdS, phiS, [8]; undrained = false)..., permS)
        @test isapprox(newS[5], refS[5]; rtol = 1e-12) && isapprox(newS[2], refS[2]; rtol = 1e-12)
        @test dk(oldS, refS) > 1e-3                              # 4.8e-3
    end

    @testset "run_tides: zero-frequency switch stays local" begin
        # The equilibrium mode below a fluid layer must leave the m = 2 modes above it unchanged.
        interior_json_path = joinpath(RES_DIR, "interior_data", "runtests_mantle.json")
        cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
        cfg["orbit"]["obliqua"]["spectrum"] = "adaptive"
        cfg["orbit"]["obliqua"]["s_min"] = "none"
        cfg["orbit"]["obliqua"]["s_max"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"
        cfg["orbit"]["obliqua"]["material_k"] = "andrade"
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d-relax"
        cfg["orbit"]["obliqua"]["module_fluid"] = "fluid0d"
        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)
        perm = Obliqua.interior.get_permeability(phi, cfg)
        perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
        bulkd = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)
        N = length(rho)
        v2 = copy(visc); v2[end-9:end] .= 1e20; v2[div(N, 2):div(N, 2)+10] .= 1e3   # melt band under a solid lid
        run_m(m) = (cfg["orbit"]["obliqua"]["m"] = m;
                    Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, v2, v2 ./ (phi .+ 1e-15), shear,
                                      bulk, bulkd, fill(1e9, N), phi, perm, cfg))
        a = run_m([2]); b = run_m([2, 0])
        @test b[3][1:6] == a[3] && b[3][7] == (2, 0, 0)          # the m = 2 modes come first, then sigma = 0
        @test b[5][1:6] == a[5]                                  # identical, not only close
        @test b[5][7] isa ComplexF64 && imag(b[5][7]) == 0       # the equilibrium mode itself: real k
    end
end
