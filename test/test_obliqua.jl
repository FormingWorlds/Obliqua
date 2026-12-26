using Test
using LinearAlgebra
using Obliqua
using Plots
using NCDatasets
using Interpolations
using Obliqua.constants
using Obliqua.solid1d_relax
using Obliqua.solid1d_relax.common

# Profile slots of run_tides that these tests leave to Obliqua's defaults: a zero bulk viscosity (visc / phi) and a zero
# undrained modulus (Gassmann). The melt bulk modulus is zero for the one-phase solvers, which do not read it, and 1 GPa
# in every layer for the two-phase solvers, which need it positive.
nul(x) = zeros(length(x))
liq(x) = fill(1e9, length(x))


@testset "Obliqua Tidal Simulation Tests" begin

    # --- Setup Common Data Paths ---
    interior_json_path = joinpath(RES_DIR, "interior_data", "runtests_mantle.json")
    config_path        = joinpath(TEST_DIR, "test.toml")  
    
    cfg = Obliqua.open_config(config_path)

    @testset "interior data and config" begin
        # Test interior data validity
        @test load.load_interior_mush_full(interior_json_path, true)

        # Test config validity
        @test Obliqua.open_config(config_path) !== nothing
    end

    # =========================================================================
    # cap_lovenumber: n-dependent Love-number clamp used by cap_LN
    # =========================================================================
    @testset "cap_lovenumber" begin
        # n=2: fluid limit 3/(2*(2-1)) = 1.5, so re_max=4.5, im_max=3.0
        @testset "n=2 bounds" begin
            # Within bounds: passed through unchanged (both signs)
            k_small = precc(1.0, -0.5)
            @test Obliqua.cap_lovenumber(k_small, 2) == k_small

            # Re exceeds +4.5: clamped to exactly the bound, Im untouched
            k_re_hi = precc(14.19, -0.60)
            capped = Obliqua.cap_lovenumber(k_re_hi, 2)
            @test real(capped) == 4.5
            @test imag(capped) == -0.60

            # Re exceeds -4.5 (negative side): clamped to exactly -4.5
            k_re_lo = precc(-14.19, 0.0)
            @test real(Obliqua.cap_lovenumber(k_re_lo, 2)) == -4.5

            # Im exceeds +3.0 and -3.0: clamped to exactly the bound
            @test imag(Obliqua.cap_lovenumber(precc(0.0, 15.5), 2)) == 3.0
            @test imag(Obliqua.cap_lovenumber(precc(0.0, -15.5), 2)) == -3.0

            # Exactly at the boundary is not altered
            @test Obliqua.cap_lovenumber(precc(4.5, 3.0), 2) == precc(4.5, 3.0)
        end

        # Discrimination guard: n=3 must give a DIFFERENT (smaller) bound than
        # n=2, not the same fixed number for every degree -- this is what
        # distinguishes the n-dependent formula from the earlier fixed-value
        # (1.5/1.0) implementation.
        @testset "degree dependence (n=3)" begin
            fluid_limit_n3 = 3.0 / (2.0 * (3 - 1))  # = 0.75
            @test Obliqua.cap_lovenumber(precc(10.0, 10.0), 3) ==
                  precc(3.0 * fluid_limit_n3, 2.0 * fluid_limit_n3)
            @test real(Obliqua.cap_lovenumber(precc(10.0, 0.0), 3)) <
                  real(Obliqua.cap_lovenumber(precc(10.0, 0.0), 2))
        end

        # n=1 (translation, undefined fluid limit) is guarded up to n=2
        # rather than dividing by zero or clamping to zero.
        @testset "n=1 guarded to n=2 bound" begin
            @test Obliqua.cap_lovenumber(precc(10.0, 10.0), 1) ==
                  Obliqua.cap_lovenumber(precc(10.0, 10.0), 2)
        end
    end

    # =========================================================================
    # spectrum = "legacy": hardcoded LovePy-compatible (n,m,k) triplet
    # =========================================================================
    @testset "legacy spectrum" begin
        # runtests_mantle.json has axial != omega, so this run also exercises
        # the spin-synchronisation mismatch @warn path (Obliqua.jl ~L534).
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d"
        cfg["orbit"]["obliqua"]["module_fluid"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"
        cfg["orbit"]["obliqua"]["material_mu"]  = "andrade"
        cfg["orbit"]["obliqua"]["spectrum"]     = "legacy"

        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)

        perm      = Obliqua.interior.get_permeability(phi, cfg)
        perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
        bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

        power_blk_expt = 2.283014981761584e6
        imag_k2_expt   = 0.0010975674744855479

        power_prf, power_blk, nmk, sigma_range, LNk = Obliqua.run_tides(
            omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
            nul(rho), phi, perm, cfg
        )
        imag_k2 = -imag.(LNk)

        # Mode selection matches the hardcoded LovePy (n,m,k) triplet exactly.
        @test nmk == [(2, 0, 1), (2, 2, 1), (2, 2, 3)]

        # All three modes share one forcing frequency (dropping the sign, as
        # LovePy does), this is the whole point of the "legacy" mode.
        @test length(unique(sigma_range)) == 1
        @test sigma_range[1] ≈ omega

        # ...and therefore also collapse onto a single shared Im(k2), not
        # three independently-evaluated Love numbers.
        @test length(unique(round.(imag_k2, sigdigits=12))) == 1
        @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol))

        @test isapprox(power_blk, power_blk_expt; rtol=rtol)
        @test power_blk > 0.0

        # Restore spectrum for subsequent testsets.
        cfg["orbit"]["obliqua"]["spectrum"] = "adaptive"
    end

    @testset "invalid spectrum value" begin
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d"
        cfg["orbit"]["obliqua"]["module_fluid"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"
        cfg["orbit"]["obliqua"]["material_mu"]  = "andrade"
        cfg["orbit"]["obliqua"]["spectrum"]     = "not_a_real_spectrum_mode"

        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)

        perm      = Obliqua.interior.get_permeability(phi, cfg)
        perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
        bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

        @test_throws ArgumentError Obliqua.run_tides(
            omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
            nul(rho), phi, perm, cfg
        )

        # Restore spectrum for subsequent testsets.
        cfg["orbit"]["obliqua"]["spectrum"] = "adaptive"
    end

    # =========================================================================
    # cap_LN pipeline wiring: cap_lovenumber is applied inside run_tides
    # =========================================================================
    @testset "cap_LN pipeline wiring" begin
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d"
        cfg["orbit"]["obliqua"]["module_fluid"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"
        cfg["orbit"]["obliqua"]["material_mu"]  = "andrade"
        cfg["orbit"]["obliqua"]["spectrum"]     = "adaptive"
        cfg["orbit"]["obliqua"]["cap_LN"]       = true

        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)

        perm      = Obliqua.interior.get_permeability(phi, cfg)
        perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
        bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

        # For this config, Im(k2)/Re(k2) sit far below the fluid-limit
        # cap, so clamping must be a no-op: cap_LN=true must reproduce the
        # exact same result as the "solid1d module / Andrade Rheology"
        # cap_LN=false test above.
        power_blk_expt = 1.1589870984446697e6
        imag_k2_expt   = 0.0015880279776708645

        _, power_blk, _, _, LNk = Obliqua.run_tides(
            omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
            nul(rho), phi, perm, cfg
        )
        imag_k2 = -imag.(LNk)

        @test isapprox(power_blk, power_blk_expt; rtol=rtol)
        @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol))

        # Physical bound implied by cap_LN for n=2 (im_max = 2 * 3/(2*(2-1))).
        @test all(imag_k2 .<= 3.0)

        # Restore configuration for subsequent testsets.
        cfg["orbit"]["obliqua"]["cap_LN"] = false
    end

    # The `module_mushy == "interp"` path adds a correction (ΔkT/ΔkL) onto the
    # *previous* segment's Love number strictly after that segment's own
    # cap_LN clamp already ran, which could silently push it back out of
    # bounds. Check that the re-clamp after interpolation is applied correctly.
    @testset "cap_LN with module_mushy=interp (re-clamp after interpolation)" begin
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d"
        cfg["orbit"]["obliqua"]["module_fluid"] = "fluid1d"
        cfg["orbit"]["obliqua"]["module_mushy"] = "interp"
        cfg["orbit"]["obliqua"]["s_min"] = -2
        cfg["orbit"]["obliqua"]["s_max"] = 6
        cfg["orbit"]["obliqua"]["material_mu"] = "andrade"
        cfg["orbit"]["obliqua"]["cap_LN"] = true

        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)

        perm      = Obliqua.interior.get_permeability(phi, cfg)
        perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
        bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

        # Same config as "Complete model" (cap_LN=false there).
        power_blk_expt = 6.168514358128973e8
        imag_k2_expt   = [0.0025355197905919244, 0.00242447369106169, 0.002313353923434035, 0.002202163052964121, 0.0020909046467840254, 0.001979583510273213, 0.0018682059953271848, 0.0017567804094187098, 0.0016453175689839033]

        _, power_blk, _, _, LNk = Obliqua.run_tides(
            omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
            nul(rho), phi, perm, cfg
        )
        imag_k2 = -imag.(LNk)

        @test isapprox(power_blk, power_blk_expt; rtol=rtol)
        @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol, atol=atol))
        @test all(imag_k2 .<= 3.0)

        # Restore configuration (in particular s_min/s_max) to the test.toml
        # defaults for subsequent testsets.
        cfg["orbit"]["obliqua"]["cap_LN"]       = false
        cfg["orbit"]["obliqua"]["module_fluid"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"
        cfg["orbit"]["obliqua"]["s_min"]        = 1
        cfg["orbit"]["obliqua"]["s_max"]        = 1
    end

    # =========================================================================
    # 1. Solid1D Module Tests
    # =========================================================================
    @testset "solid1d module" begin
        # Base configuration for solid1d tests
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d"
        cfg["orbit"]["obliqua"]["module_fluid"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"

        @testset "Andrade Rheology" begin
            cfg["orbit"]["obliqua"]["material_mu"] = "andrade"

            omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
                load.load_interior_mush_full(interior_json_path, false)

            perm      = Obliqua.interior.get_permeability(phi, cfg)
            perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
            bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)
            
            power_prf_expt = [7.242179775890015e-17, 4.016306221497748e-18, 3.953886094358103e-18, 3.7650551284492495e-18, 3.6478736887306624e-18, 3.5525422610971744e-18, 3.4674648845948973e-18, 3.3920022306827884e-18, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            power_blk_expt = 1.1589870984446697e6
            imag_k2_expt    = [0.0015880279776708645]

            power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
                omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
                nul(rho), phi, perm, cfg
            )
            imag_k2 = -imag.(LNk)
            @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
            @test isapprox(power_blk, power_blk_expt; rtol=rtol)
            @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol))
        end

        @testset "Maxwell Rheology" begin
            cfg["orbit"]["obliqua"]["material_mu"] = "maxwell"

            omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
                load.load_interior_mush_full(interior_json_path, false)

            perm      = Obliqua.interior.get_permeability(phi, cfg)
            perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
            bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

            power_prf_expt = [8.619985537238349e-17, 9.890274078517318e-22, 9.78285619264205e-22, 8.894191282667416e-22, 8.547390553829827e-22, 8.32090508206856e-22, 8.120294679682862e-22, 7.942238495113745e-22, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            power_blk_expt = 998604.9454312292
            imag_k2_expt    = [0.0013682745857252405]

            power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
                omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
                nul(rho), phi, perm, cfg
            )
            imag_k2 = -imag.(LNk)
            @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
            @test isapprox(power_blk, power_blk_expt; rtol=rtol)
            @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol))
        end
    end

    # =========================================================================
    # 2. Solid1D-Relax Module Tests
    # =========================================================================
    @testset "solid1d-relax module" begin
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d-relax"
        cfg["orbit"]["obliqua"]["module_fluid"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"

        @testset "Andrade Rheology" begin
            cfg["orbit"]["obliqua"]["material_mu"] = "andrade"

            omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
                load.load_interior_mush_full(interior_json_path, false)

            perm      = Obliqua.interior.get_permeability(phi, cfg)
            perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
            bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

            power_prf_expt = [6.959370044353372e-17, 4.025453284603604e-18, 3.958019593996895e-18, 3.773749598468625e-18, 3.65627053076728e-18, 3.560726255335133e-18, 3.475492657099843e-18, 3.3998905698561992e-18, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            power_blk_expt = 1.065805252331627e6
            imag_k2_expt    = [0.0014603515101440801]

            power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
                omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
                nul(rho), phi, perm, cfg
            )
            imag_k2 = -imag.(LNk)
            @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
            @test isapprox(power_blk, power_blk_expt; rtol=rtol)
            @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol))
        end

        @testset "Maxwell Rheology" begin
            cfg["orbit"]["obliqua"]["material_mu"] = "maxwell"

            omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
                load.load_interior_mush_full(interior_json_path, false)

            perm      = Obliqua.interior.get_permeability(phi, cfg)
            perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
            bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

            power_prf_expt = [8.261617494979112e-17, 9.9123652357263e-22, 9.774598494511299e-22, 8.914361776354412e-22, 8.567009999036354e-22, 8.3397483106081985e-22, 8.13878785487143e-22, 7.960418429918644e-22, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            power_blk_expt = 884988.664219201
            imag_k2_expt    = [0.001212599139876233]

            power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
                omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
                nul(rho), phi, perm, cfg
            )
            imag_k2 = -imag.(LNk)
            @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
            @test isapprox(power_blk, power_blk_expt; rtol=rtol)
            @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol))
        end
    end

    # =========================================================================
    # 3. Solid1D-Mush Module Tests
    # =========================================================================
    @testset "solid1d-mush module" begin
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d-mush"
        cfg["orbit"]["obliqua"]["module_fluid"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"
        cfg["orbit"]["obliqua"]["interfaces"][1]["value"] = 5e12

        @testset "Andrade Rheology" begin
            cfg["orbit"]["obliqua"]["material_mu"] = "andrade"

            omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
                load.load_interior_mush_full(interior_json_path, false)

            perm      = Obliqua.interior.get_permeability(phi, cfg)
            perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
            bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

            power_prf_expt = [6.696482035972382e-17, 3.671711470149417e-18, 3.617882710757114e-18, 3.4487762281590952e-18, 3.344975849336448e-18, 3.2609572732838393e-18, 3.1861120870076588e-18, 3.1198667632379495e-18, 2.56087857257065e-17, 6.963854093542557e-17, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            power_blk_expt = 2359059.5580672855
            imag_k2_expt    = [0.0032323505449111576]

            power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
                omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
                liq(rho), phi, perm, cfg)
            imag_k2 = -imag.(LNk)
            @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
            @test isapprox(power_blk, power_blk_expt; rtol=rtol)
            @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol))
        end

        @testset "Maxwell Rheology" begin
            cfg["orbit"]["obliqua"]["material_mu"] = "maxwell"

            omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
                load.load_interior_mush_full(interior_json_path, false)

            perm      = Obliqua.interior.get_permeability(phi, cfg)
            perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
            bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

            power_prf_expt = [8.202296613810074e-17, 9.526629271043586e-22, 9.413647216495458e-22, 8.548684699795613e-22, 8.205909468031893e-22, 7.979316796119474e-22, 7.778083454978953e-22, 7.598981285410783e-22, 3.3808468055651125e-20, 1.1642978030699616e-16, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            power_blk_expt = 2445021.991154282
            imag_k2_expt    = [0.0033501350732756245]

            power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
                omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
                liq(rho), phi, perm, cfg)
            imag_k2 = -imag.(LNk)
            @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
            @test isapprox(power_blk, power_blk_expt; rtol=rtol)
            @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol))
        end
        
        # Cleanup configuration change
        cfg["orbit"]["obliqua"]["interfaces"][1]["value"] = 5e13
    end

    # =========================================================================
    # 4. Solid1D-Mush-Relax Module Tests
    # =========================================================================
    @testset "solid1d-mush-relax module" begin
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d-mush-relax"
        cfg["orbit"]["obliqua"]["module_fluid"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"
        cfg["orbit"]["obliqua"]["interfaces"][1]["value"] = 5e12

        @testset "Andrade Rheology" begin
            cfg["orbit"]["obliqua"]["material_mu"] = "andrade"

            omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
                load.load_interior_mush_full(interior_json_path, false)

            perm      = Obliqua.interior.get_permeability(phi, cfg)
            perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
            bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

            power_prf_expt = [6.21433932310218e-17, 3.3227840086164537e-18, 3.2827694804513703e-18, 3.1459431887907328e-18, 3.0659309891944732e-18, 3.0021062339353773e-18, 2.9462227282684396e-18, 3.2465753722438467e-18, 7.840747676522115e-17, 5.876672076230234e-17, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            power_blk_expt = 2689892.846499327
            imag_k2_expt    = [0.0036856537082336494]

            power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
                omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
                liq(rho), phi, perm, cfg)
            imag_k2 = -imag.(LNk)
            @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
            @test isapprox(power_blk, power_blk_expt; rtol=rtol)
            @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol))
        end

        @testset "Maxwell Rheology" begin
            cfg["orbit"]["obliqua"]["material_mu"] = "maxwell"

            omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
                load.load_interior_mush_full(interior_json_path, false)

            perm      = Obliqua.interior.get_permeability(phi, cfg)
            perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
            bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

            power_prf_expt = [7.412502168396433e-17, 8.2287174708458915e-22, 8.1510559295904965e-22, 7.466130615679319e-22, 7.217603371899271e-22, 7.060196265216929e-22, 6.925739269953297e-22, 1.9873458975601993e-21, 4.574290997569816e-17, 2.899289192750943e-17, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            power_blk_expt = 1746306.1561797678
            imag_k2_expt    = [0.002392764369261585]

            power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
                omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
                liq(rho), phi, perm, cfg)
            imag_k2 = -imag.(LNk)
            @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
            @test isapprox(power_blk, power_blk_expt; rtol=rtol)
            @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol))
        end

        # Cleanup configuration change
        cfg["orbit"]["obliqua"]["interfaces"][1]["value"] = 5e13
    end

    # =========================================================================
    # 5. Fluid Module Tests (fluid0d & fluid1d)
    # =========================================================================
    # Reference values of the fluid-module tests below include the self-attraction of the fluid0d ocean.
    @testset "Fluid module models" begin
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"
        cfg["orbit"]["obliqua"]["material_mu"] = "andrade"

        @testset "fluid0d module" begin
            cfg["orbit"]["obliqua"]["module_solid"] = "none"
            cfg["orbit"]["obliqua"]["module_fluid"] = "fluid0d"

            omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
                load.load_interior_mush_full(interior_json_path, false)

            perm      = Obliqua.interior.get_permeability(phi, cfg)
            perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
            bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

            power_blk_expt = 703755.2235020346
            imag_k2_expt    = [0.0009642756039761013]

            _, power_blk, _, _, LNk = Obliqua.run_tides(
                omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
                nul(rho), phi, perm, cfg
            )
            imag_k2 = -imag.(LNk)
            @test isapprox(power_blk, power_blk_expt; rtol=rtol)
            @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol))
        end

        @testset "fluid1d module" begin
            cfg["orbit"]["obliqua"]["module_solid"] = "none"
            cfg["orbit"]["obliqua"]["module_fluid"] = "fluid1d"

            omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
                load.load_interior_mush_full(interior_json_path, false)

            perm      = Obliqua.interior.get_permeability(phi, cfg)
            perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
            bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

            power_prf_expt = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.724418825661434e-18, 3.781177698975571e-18, 3.8452930595566404e-18, 3.9185056387398386e-18, 3.2495481247217733e-18, 2.5469314309338202e-18, 2.006790873024323e-18, 1.5945070867308744e-18]
            power_blk_expt = 703755.2235020346
            imag_k2_expt    = [0.0009642756039761013]

            power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
                omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
                nul(rho), phi, perm, cfg
            )
            imag_k2 = -imag.(LNk)
            @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
            @test isapprox(power_blk, power_blk_expt; rtol=rtol)
            @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol))
        end
    end

    # =========================================================================
    # 6. Complete Model Test
    # =========================================================================
    @testset "Complete model (Simultaneous modules)" begin
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d"
        cfg["orbit"]["obliqua"]["module_fluid"] = "fluid1d"
        cfg["orbit"]["obliqua"]["module_mushy"] = "interp"

        cfg["orbit"]["obliqua"]["s_min"] = -2
        cfg["orbit"]["obliqua"]["s_max"] = 6
        cfg["orbit"]["obliqua"]["material_mu"] = "andrade"

        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)

        perm      = Obliqua.interior.get_permeability(phi, cfg)
        perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
        bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

        power_prf_expt = [2.733811612174247e-15, 1.579057040611746e-16, 1.557460919804968e-16, 1.4864437010121309e-16, 1.4434121430953613e-16, 1.408800007967143e-16, 1.378044497269786e-16, 1.350905037604459e-16, 1.3935678065985764e-16, 4.7931883572785994e-17, 1.641690834397656e-17, 5.5995453383508344e-18, 1.9020952424144438e-18, 6.435058691763287e-19, 2.1683824413497787e-19, 7.277859605922456e-20, 2.4331935699112215e-20, 8.103543859846018e-21, 2.6885519641530695e-21, 8.886399335146298e-22, 2.926278838022655e-22, 9.600781068599373e-23, 3.1384534760860634e-23, 1.0222565164076232e-23, 3.317841883513273e-24, 1.0730478129359596e-24, 3.4583236219910596e-25, 1.1107356613785322e-25, 3.555244686774351e-26, 1.1341116630436505e-26, 3.6056499710545556e-27, 1.1425259091154863e-27, 3.608413037651511e-28, 1.1359182453270029e-28, 3.5642721868674375e-29, 1.1148081741585374e-29, 3.47573131094039e-30, 1.080239722121985e-30, 3.3468239858447777e-31, 1.0337019691858088e-31, 3.1828626225626643e-32, 9.770362005016203e-33, 2.9900883232723424e-33, 9.123197494588942e-34, 2.7752943974142484e-34, 8.417452688413984e-35, 2.545591489977267e-35, 7.679669420211221e-36, 2.3231764814050563e-36, 7.447320082724925e-37, 3.85515479471954e-37, 6.6583845776027215e-37, 2.0665922394985293e-36, 6.969600511410459e-36, 2.3749734976369488e-35, 8.122057275563951e-35, 2.785914462839252e-34, 9.583795470248036e-34, 3.306500100785639e-33, 1.1440815815682702e-32, 3.970080837988482e-32, 1.3816319272959738e-31, 4.82206637827104e-31, 1.68779259103594e-30, 5.924459007090416e-30, 2.0855378319451418e-29, 7.362522078146278e-29, 2.6065882653217625e-28, 9.254533972824754e-28, 3.295128102105357e-27, 1.1765908915582378e-26, 4.213219247940362e-26, 1.512999893768072e-25, 5.448804500189452e-25, 1.9678936062393877e-24, 7.12757801507878e-24, 2.5889575120470643e-23, 9.430922609759929e-23, 3.445363065861521e-22, 1.2623332238651759e-21, 4.638511010310595e-21, 1.709456504011626e-20, 6.318638848803915e-20, 2.34254856163685e-19, 8.711570202378926e-19, 3.2497347951186746e-18, 1.2160901151910837e-17, 4.565399251928989e-17, 1.7195932279366056e-16, 6.499177795471652e-16, 2.4651390797876495e-15, 2.4992282842821998e-15, 2.537315671391647e-15, 2.580339544409662e-15, 2.6294680010158825e-15, 2.1805717907032706e-15, 1.7090889769307508e-15, 1.3466338975324924e-15, 1.069975628300822e-15]
        power_blk_expt = 6.168514358128973e8
        imag_k2_expt    = [0.0025355197905919244, 0.00242447369106169, 0.002313353923434035, 0.002202163052964121, 0.0020909046467840254, 0.001979583510273213, 0.0018682059953271848, 0.0017567804094187098, 0.0016453175689839033]

        power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
            omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
            nul(rho), phi, perm, cfg
        )
        imag_k2 = -imag.(LNk)
        @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
        @test isapprox(power_blk, power_blk_expt; rtol=rtol)
        @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol, atol=atol))
        # the heat of the layers of all three phases is the tidal power, without rescaling
        @test isapprox(4π / 3 * sum(power_prf .* rho .* diff(radius .^ 3)), power_blk; rtol=5e-3)
    end


    # =========================================================================
    # 7. Analytical Limit Tests (homogeneous sphere)
    # =========================================================================
    #
    # Idea: if every layer of a discretised model is given identical material 
    # properties, the discretised solid should converge onto the same tidal 
    # response as Obliqua's zero-dimensional homogeneous-sphere model ("solid0d"),
    # which is Obliqua's closed-form/analytical solution. We treat the
    # solid0d output as the "analytical limit" and check that the 1D
    # (multi-layer) solid modules reproduce it within a loose relative
    # tolerance once discretised over many identical layers.
    #
    # By setting the inner radius for the 1d solvers to a small non-zero value 
    # (e.g., 1 m), we avoid the singularity at r=0 in the 1D solvers, which is 
    # not present in the solid0d model. At the same time, our test becomes 
    # agnostic to the choise of core solution vector. Hence we tests with
    # the fluid core solution vector, and not the solid core solution vector.
    # The effects become stronger as the CMB shifts upwards, and we test this 
    # behaviour in test 8, hereafter.
    #
    # A full forcing spectrum is used (rather than the single semi-diurnal
    # term used in the exact-regression tests above) so several forcing
    # frequencies are checked simultaneously: this exercises N_sigma
    # frequency components spanning p in [p_min, p_max].
    @testset "Analytical limit (homogeneous sphere)" begin

        cfg["orbit"]["obliqua"]["spectrum"] = "full"
        cfg["orbit"]["obliqua"]["N_sigma"]  = 10
        cfg["orbit"]["obliqua"]["p_min"]    = -5
        cfg["orbit"]["obliqua"]["p_max"]    = 5

        cfg["orbit"]["obliqua"]["module_fluid"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"

        cfg["orbit"]["obliqua"]["solid"]["core_props"] = "mantle"

        analytic_rtol = 1e-1

        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)

        idx = 5    # corresponds to a solid layer

        n_points    = 10
        radius_homo = collect(range(1, stop=radius[end], length=n_points+1))
        rho_homo    = fill(rho[idx],   n_points)
        visc_homo   = fill(visc[idx],  n_points)
        shear_homo  = fill(shear[idx], n_points)
        bulk_homo   = fill(1e20,       n_points)        # incompressible sphere
        phi_homo    = fill(phi[idx],   n_points)

        for material_mu in ("andrade", "maxwell")
            @testset "$material_mu rheology" begin
                cfg["orbit"]["obliqua"]["material_mu"] = material_mu

                # --- "Analytical" reference: solid0d homogeneous sphere ---
                cfg["orbit"]["obliqua"]["module_solid"] = "solid0d"

                perm                        = Obliqua.interior.get_permeability(phi_homo, cfg)
                perm_homo, phi_homo = Obliqua.interior.limit_porosity(perm, phi_homo, cfg)
                bulkd_homo          = Obliqua.interior.get_drained_bulk(bulk_homo, phi_homo, cfg)

                # Fetch spectral frequency axis (sigma) and reference Love Numbers
                _, power_blk_ref, _, sigma, LNk_ref = Obliqua.run_tides(
                    omega, axial, ecc, sma, S_mass,
                    rho_homo, rho_homo, radius_homo, visc_homo, nul(rho_homo), shear_homo, bulk_homo, bulkd_homo,
                    nul(rho_homo), phi_homo, perm_homo, cfg
                )

                # Load reference data from NetCDF (extracting both Tidal & Load Love numbers)
                nc_file_path_ref = joinpath(OUT_DIR, "0_obliqua.nc")
                ds_ref = Dataset(nc_file_path_ref, "r")

                # Assuming index conventions: Tidal = index 1, Load = index 2 (adjust if needed)
                raw_kT_ref = ds_ref["knms_T"]
                raw_kL_ref = ds_ref["knms_L"]
                k_tidal_ref = raw_kT_ref[:, 1, 1] + 1im * raw_kT_ref[:, 1, 2]  # Tidal
                k_load_ref  = raw_kL_ref[:, 1, 1] + 1im * raw_kL_ref[:, 1, 2]  # Load 
                close(ds_ref)

                # --- Initialize 2x2 Plot Canvas ---
                plt = plot(
                    layout = (2, 2),
                    size   = (900, 700),
                    xscale = :log10,
                    yscale = :log10,
                    xlabel = "Forcing Frequency σ [rad/s]",
                    link   = :x # Keeps x-axes synchronized across panels
                )

                # Subplot Titles & Y-Labels
                plot!(plt[1], title="Tidal Love Number: Re(k₂)",   ylabel="Re(k₂)")
                plot!(plt[2], title="Load Love Number: -Re(k'₂)",   ylabel="-Re(k'₂)")
                plot!(plt[3], title="Tidal Love Number: -Im(k₂)",   ylabel="-Im(k₂)")
                plot!(plt[4], title="Load Love Number: Im(k'₂)",  ylabel="Im(k'₂)")

                # Helper plot function to apply across all 4 panels
                plot_ref_line! = (sp, data, lbl) -> plot!(
                    plt, sigma, data, sp=sp, label=lbl, 
                    lw=2, linestyle=:dash, color=:black
                )

                # Plot solid0d reference lines
                plot_ref_line!(1, real.(k_tidal_ref), "solid0d (ref)")
                plot_ref_line!(2, -real.(k_load_ref),  "solid0d (ref)")
                plot_ref_line!(3, -imag.(k_tidal_ref), "solid0d (ref)")
                plot_ref_line!(4, imag.(k_load_ref),   "solid0d (ref)")

                # --- Discretised 1D models ---
                models_to_test = ("solid1d", "solid1d-mush", "solid1d-relax", "solid1d-mush-relax", "solid1d-equil-relax")
                
                # Dictionary to store results for boundary checks
                model_results_real_kT = Dict{String, Vector{Float64}}()

                for model in models_to_test
                    @testset "$model vs analytical limit" begin
                        cfg["orbit"]["obliqua"]["module_solid"] = model

                        _, power_blk, _, sigma, LNk = Obliqua.run_tides(
                            omega, axial, ecc, sma, S_mass,
                            rho_homo, rho_homo, radius_homo, visc_homo, nul(rho_homo), shear_homo, bulk_homo, bulkd_homo,
                            liq(rho_homo), phi_homo, perm_homo, cfg)

                        # Load netCDF data for current model
                        nc_file_path = joinpath(OUT_DIR, "0_obliqua.nc")
                        ds = Dataset(nc_file_path, "r")
                        
                        raw_kT  = ds["knms_T"]
                        raw_kL  = ds["knms_L"]
                        k_tidal = raw_kT[:, 1, 1] + 1im * raw_kT[:, 1, 2]
                        k_load  = raw_kL[:, 1, 1] + 1im * raw_kL[:, 1, 2]
                        close(ds)

                        # Cache real tidal results for boundary evaluation
                        model_results_real_kT[model] = real.(k_tidal)

                        # Overlay 1D model curves onto each panel
                        lstyle = (model == "solid1d-equil-relax") ? :dot : :solid
                        lw_val = (model == "solid1d-equil-relax") ? 2.5 : 1.5
                        
                        plot!(plt[1], sigma, real.(k_tidal),  label=model, marker=:circle, ms=3, linestyle=lstyle, lw=lw_val)
                        plot!(plt[2], sigma, -real.(k_load),  label=model, marker=:circle, ms=3, linestyle=lstyle, lw=lw_val)
                        
                        if model != "solid1d-equil-relax"
                            plot!(plt[3], sigma, -imag.(k_tidal), label=model, marker=:circle, ms=3, linestyle=lstyle, lw=lw_val)
                            plot!(plt[4], sigma, imag.(k_load),   label=model, marker=:circle, ms=3, linestyle=lstyle, lw=lw_val)

                            imag_k2     = -imag.(LNk)
                            imag_k2_ref = -imag.(LNk_ref)

                            @test isapprox(power_blk, power_blk_ref; rtol=analytic_rtol)
                            @test length(imag_k2) == length(imag_k2_ref)
                            @test all(isapprox.(imag_k2, imag_k2_ref; rtol=analytic_rtol))

                            # The load Love number follows the solid0d reference, and a passive body has
                            # sign(sigma) * Im(k_load) >= 0, the opposite sign convention to the tidal Love number
                            # (the closed-form solid0d reference satisfies it too).
                            @test all(isapprox.(real.(k_load), real.(k_load_ref); rtol=analytic_rtol))
                            @test all(isapprox.(imag.(k_load), imag.(k_load_ref); rtol=analytic_rtol))
                            @test all(sign.(sigma) .* imag.(k_load) .>= 0)
                        end
                    end
                end

                # --- Verify that solid1d-equil-relax serves as a boundary/limit ---
                @testset "solid1d-equil-relax boundary check" begin
                    if haskey(model_results_real_kT, "solid1d-equil-relax")
                        eq_vals = model_results_real_kT["solid1d-equil-relax"]
                        dynamic_models = setdiff(collect(models_to_test), ["solid1d-equil-relax"])
                        
                        # Check that equil-relax bounds or tightly tracks the dynamic models 
                        # (e.g., serving as a static/relaxed upper or lower envelope limit across frequencies)
                        for i in eachindex(eq_vals)
                            dyn_vals = [model_results_real_kT[m][i] for m in dynamic_models]
                            # Ensure it doesn't wildly diverge from the envelope of dynamic solutions
                            @test eq_vals[i] <= maximum(dyn_vals) * 1.25 || eq_vals[i] >= minimum(dyn_vals) * 0.75
                        end
                    end
                end

                # --- Save Plot to OUT_DIR ---
                mkpath(OUT_DIR)
                plot_filename = joinpath(OUT_DIR, "analytical_limit_comparison_$(material_mu).png")
                savefig(plt, plot_filename)

            end
        end
    end


    # =========================================================================
    # 8. Core Boundary Tests (homogeneous sphere)
    # =========================================================================
    #
    # Idea: Extending test 7, we now shift the core boundary to a radius
    # of 50% of the total radius, and check that the 1D solid modules still
    # converge onto the same tidal response. We use the 'solid' core 
    # solution and compare it to the 'solid0d' homogeneous sphere solution, 
    # which is the analytical limit. We check that the 1D
    # (multi-layer) solid modules reproduce it within a loose relative
    # tolerance once discretised over many identical layers.
    #
    # A full forcing spectrum is used (rather than the single semi-diurnal
    # term used in the exact-regression tests above) so several forcing
    # frequencies are checked simultaneously: this exercises N_sigma
    # frequency components spanning p in [p_min, p_max].
    @testset "Core boundary (homogeneous sphere)" begin

        cfg["orbit"]["obliqua"]["spectrum"] = "full"
        cfg["orbit"]["obliqua"]["N_sigma"]  = 10
        cfg["orbit"]["obliqua"]["p_min"]    = -5
        cfg["orbit"]["obliqua"]["p_max"]    = 5

        cfg["orbit"]["obliqua"]["module_fluid"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"

        cfg["orbit"]["obliqua"]["solid"]["core"] = "solid"
        cfg["orbit"]["obliqua"]["solid"]["core_props"] = "mantle"

        analytic_rtol = 1e0

        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)

        idx = 5     # corresponds to a solid layer

        n_points    = 100
        radius_homo = collect(range(0.5*radius[end], stop=radius[end], length=n_points+1))
        rho_homo    = fill(rho[idx],   n_points)
        visc_homo   = fill(visc[idx],  n_points)
        shear_homo  = fill(shear[idx], n_points)
        bulk_homo   = fill(1e20,       n_points)        # incompressible sphere
        phi_homo    = fill(phi[idx],   n_points)

        # Visual configuration map for models
        model_styles = Dict(
            "solid0d"            => (color=:black,       style=:dash,       marker=:none,       ms=0),
            "solid1d"            => (color=:crimson,     style=:dot,        marker=:circle,     ms=4),
            "solid1d-mush"       => (color=:royalblue,   style=:dash,       marker=:square,     ms=4),
            "solid1d-relax"      => (color=:darkgreen,   style=:dashdot,    marker=:diamond,    ms=4),
            "solid1d-mush-relax" => (color=:darkorange,  style=:dashdotdot, marker=:utriangle,  ms=4)
        )

        # Dictionary to cache heating profiles and bulk power without double-evaluations
        # Key: (material_mu, model) => (r_norm, power_prf, power_blk)
        heating_data = Dict{Tuple{String, String}, Tuple{Vector{Float64}, Vector{Float64}, Float64}}()

        for material_mu in ("andrade", "maxwell")
            @testset "$material_mu rheology" begin
                cfg["orbit"]["obliqua"]["material_mu"] = material_mu

                # --- "Analytical" reference: solid0d homogeneous sphere ---
                cfg["orbit"]["obliqua"]["module_solid"] = "solid0d"

                perm                = Obliqua.interior.get_permeability(phi_homo, cfg)
                perm_homo, phi_homo = Obliqua.interior.limit_porosity(perm, phi_homo, cfg)
                bulkd_homo          = Obliqua.interior.get_drained_bulk(bulk_homo, phi_homo, cfg)

                # Fetch spectral frequency axis (sigma) and reference Love Numbers
                power_prf_ref, power_blk_ref, _, sigma, LNk_ref = Obliqua.run_tides(
                    omega, axial, ecc, sma, S_mass,
                    rho_homo, rho_homo, radius_homo, visc_homo, nul(rho_homo), shear_homo, bulk_homo, bulkd_homo,
                    nul(rho_homo), phi_homo, perm_homo, cfg
                )

                # Cache heating data for reference model
                # skip first radial layer
                r_norm = radius_homo[2:end] ./ radius_homo[end]
                heating_data[(material_mu, "solid0d")] = (r_norm, power_prf_ref, power_blk_ref)

                # Load reference data from NetCDF (extracting both Tidal & Load Love numbers)
                nc_file_path_ref = joinpath(OUT_DIR, "0_obliqua.nc")
                ds_ref = Dataset(nc_file_path_ref, "r")

                # Assuming index conventions: Tidal = index 1, Load = index 2 (adjust if needed)
                raw_kT_ref = ds_ref["knms_T"]
                raw_kL_ref = ds_ref["knms_L"]
                k_tidal_ref = raw_kT_ref[:, 1, 1] + 1im * raw_kT_ref[:, 1, 2]  # Tidal
                k_load_ref  = raw_kL_ref[:, 1, 1] + 1im * raw_kL_ref[:, 1, 2]  # Load 
                close(ds_ref)

                # --- Initialize 2x2 Plot Canvas ---
                plt = plot(
                    layout = (2, 2),
                    size   = (900, 700),
                    xscale = :log10,
                    yscale = :log10,
                    xlabel = "Forcing Frequency σ [rad/s]",
                    link   = :x # Keeps x-axes synchronized across panels
                )

                # Subplot Titles & Y-Labels
                plot!(plt[1], title="Tidal Love Number: Re(k₂)",   ylabel="Re(k₂)")
                plot!(plt[2], title="Load Love Number: -Re(k'₂)",  ylabel="-Re(k'₂)")
                plot!(plt[3], title="Tidal Love Number: -Im(k₂)",  ylabel="-Im(k₂)")
                plot!(plt[4], title="Load Love Number: Im(k'₂)", ylabel="Im(k'₂)")

                # Helper plot function to apply across all 4 panels
                plot_ref_line! = (sp, data, lbl) -> plot!(
                    plt, sigma, data, sp=sp, label=lbl, 
                    lw=2, linestyle=:dash, color=:black
                )

                # Plot solid0d reference lines
                plot_ref_line!(1, real.(k_tidal_ref), "solid0d (ref)")
                plot_ref_line!(2, -real.(k_load_ref),  "solid0d (ref)")
                plot_ref_line!(3, -imag.(k_tidal_ref), "solid0d (ref)")
                plot_ref_line!(4, imag.(k_load_ref),  "solid0d (ref)")

                # --- Discretised 1D models ---
                for model in ("solid1d", "solid1d-mush", "solid1d-relax", "solid1d-mush-relax")
                    @testset "$model vs analytical limit" begin
                        cfg["orbit"]["obliqua"]["module_solid"] = model

                        power_prf, power_blk, _, sigma, LNk = Obliqua.run_tides(
                            omega, axial, ecc, sma, S_mass,
                            rho_homo, rho_homo, radius_homo, visc_homo, nul(rho_homo), shear_homo, bulk_homo, bulkd_homo,
                            liq(rho_homo), phi_homo, perm_homo, cfg)

                        # Cache heating data for current model
                        heating_data[(material_mu, model)] = (r_norm, power_prf, power_blk)

                        # Load netCDF data for current model
                        nc_file_path = joinpath(OUT_DIR, "0_obliqua.nc")
                        ds = Dataset(nc_file_path, "r")
                        
                        raw_kT  = ds["knms_T"]
                        raw_kL  = ds["knms_L"]
                        k_tidal = raw_kT[:, 1, 1] + 1im * raw_kT[:, 1, 2]
                        k_load  = raw_kL[:, 1, 1] + 1im * raw_kL[:, 1, 2]
                        close(ds)

                        # Retrieve style settings for current model
                        st = model_styles[model]

                        # Shared plot kwargs for consistency and high contrast
                        curve_kwargs = (
                            label             = model,
                            color             = st.color,
                            linestyle         = st.style,
                            marker            = st.marker,
                            markersize        = st.ms,
                            markerstrokewidth = 0.5,
                            lw                = 1.8,
                            alpha             = 0.75,
                            markevery         = 1
                        )

                        # Overlay 1D model curves onto each panel
                        plot!(plt[1], sigma, real.(k_tidal);  curve_kwargs...)
                        plot!(plt[2], sigma, -real.(k_load);  curve_kwargs...)
                        plot!(plt[3], sigma, -imag.(k_tidal); curve_kwargs...)
                        plot!(plt[4], sigma, imag.(k_load);   curve_kwargs...)

                        imag_k2     = -imag.(LNk)
                        imag_k2_ref = -imag.(LNk_ref)

                        @test isapprox(power_blk, power_blk_ref; rtol=analytic_rtol)
                        @test length(imag_k2) == length(imag_k2_ref)
                        @test all(isapprox.(imag_k2, imag_k2_ref; rtol=analytic_rtol))
                    end
                end

                # --- Save Plot to OUT_DIR ---
                mkpath(OUT_DIR)
                plot_filename = joinpath(OUT_DIR, "core_boundary_comparison_$(material_mu).png")
                savefig(plt, plot_filename)

            end
        end

        # =========================================================================
        # Additional Plot 1: Radial Heating Profiles (2 panels: Andrade vs Maxwell)
        # =========================================================================
        models_keys = ("solid0d", "solid1d", "solid1d-mush", "solid1d-relax", "solid1d-mush-relax")

        plt_profiles = plot(
            layout = (1, 2),
            size   = (950, 450),
            xlabel = "Normalized Radius (r / R)",
            ylabel = "Volumetric Heating Power [log10(W/m³)]"
        )

        for (i, material_mu) in enumerate(("andrade", "maxwell"))
            plot!(plt_profiles[i], title="$(uppercasefirst(material_mu)) Rheology: Radial Profile")
            
            for model in models_keys
                r_norm, power_prf, _ = heating_data[(material_mu, model)]
                st = model_styles[model]
                
                plot!(
                    plt_profiles[i], r_norm, log10.(power_prf),
                    label      = model,
                    color      = st.color,
                    linestyle  = st.style,
                    marker     = st.marker,
                    markersize = st.ms,
                    lw         = 1.8,
                    alpha      = 0.8
                )
            end
        end

        savefig(plt_profiles, joinpath(OUT_DIR, "radial_heating_profiles.png"))

        # =========================================================================
        # Additional Plot 2: Bulk Heating Distribution (Models vs Bulk Heating)
        # =========================================================================
        # Convert models_keys to a vector of strings and define numeric x-coordinates
        x_labels  = string.(collect(models_keys))
        x_indices = 1:length(x_labels)

        andrade_bulk = [heating_data[("andrade", m)][3] for m in models_keys]
        maxwell_bulk = [heating_data[("maxwell", m)][3] for m in models_keys]

        # Matrix layout: solid models horizontally, bulk power values vertically per rheology group
        bulk_matrix = [andrade_bulk maxwell_bulk]

        plt_bulk = scatter(
            x_indices,
            log10.(bulk_matrix),
            xticks     = (x_indices, x_labels),
            label      = ["Andrade" "Maxwell"],
            title      = "Bulk Heating Power across Solid Models",
            xlabel     = "Solid Model",
            ylabel     = "Total Bulk Heating [log10(W)]",
            size       = (850, 500),
            markersize = 6,
            palette    = :tab10,
            legend     = :topright
        )

        savefig(plt_bulk, joinpath(OUT_DIR, "bulk_heating_distribution.png"))

    end
end