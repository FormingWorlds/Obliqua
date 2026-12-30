const TIER = :integration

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
        power_blk_expt = 8.108443242101153e8
        imag_k2_expt   = [0.003142770720683283, 0.003044131897194287, 0.002944671675195542, 0.002844422048201076, 0.0027434254231076946, 0.002641737075896859, 0.0025394283574769923, 0.0024365909517113605, 0.0023333426407409034]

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
            
            power_prf_expt = [7.399192933363912e-17, 4.114587583334476e-18, 4.048412885025742e-18, 3.852824859624874e-18, 3.73057412549969e-18, 3.6306495523895626e-18, 3.541181182509729e-18, 3.4615104260767065e-18, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            power_blk_expt = 1.1589870984446697e6
            imag_k2_expt    = [0.0015880279776708645]

            power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
                omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
                nul(rho), phi, perm, cfg
            )
            imag_k2 = -imag.(LNk)
            @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
            @test sum(power_prf .* rho .* 4π/3 .* diff(radius.^3)) ≈ power_blk rtol=rtol       # heat = work of the tide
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

            power_prf_expt = [8.805500715511686e-17, 1.0132260492193172e-21, 1.0016719914249338e-21, 9.1015214235234e-22, 8.741173345539445e-22, 8.503872755763113e-22, 8.292964503106814e-22, 8.1050410766657225e-22, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            power_blk_expt = 998604.9454312292
            imag_k2_expt    = [0.0013682745857252405]

            power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
                omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
                nul(rho), phi, perm, cfg
            )
            imag_k2 = -imag.(LNk)
            @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
            @test sum(power_prf .* rho .* 4π/3 .* diff(radius.^3)) ≈ power_blk rtol=rtol       # heat = work of the tide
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

            power_prf_expt = [7.110646535944492e-17, 4.121244870524674e-18, 4.050198445705291e-18, 3.8596023396467256e-18, 3.7373199267434994e-18, 3.6374374883827064e-18, 3.548061836883503e-18, 3.4684962111586333e-18, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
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

            power_prf_expt = [8.440074221582049e-17, 1.0148166098183304e-21, 1.0002177446106817e-21, 9.11710752283014e-22, 8.75687357351606e-22, 8.51938702441536e-22, 8.308710562179993e-22, 8.121045486589242e-22, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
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

            power_prf_expt = [6.83772559845014e-17, 3.7607568557278016e-18, 3.703503967736474e-18, 3.5282537822630765e-18, 3.4198398054692317e-18, 3.3316397335779442e-18, 3.252796693174278e-18, 3.182719374229547e-18, 2.6601517914805927e-17, 7.323877121928668e-17, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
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

            power_prf_expt = [8.383662322568812e-17, 9.764066306610516e-22, 9.643053354598343e-22, 8.752010738718022e-22, 8.395896382121911e-22, 8.158644514381714e-22, 7.947258944875886e-22, 7.758425870669182e-22, 3.487756482706547e-20, 1.171665936189627e-16, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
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

            power_prf_expt = [6.330689755945079e-17, 3.3958153484611604e-18, 3.3530535044099365e-18, 3.2113598312863698e-18, 3.1277035051126774e-18, 3.0605688526756864e-18, 3.001535606512744e-18, 3.2983182234962707e-18, 7.840226285653456e-17, 5.876053979616826e-17, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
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

            power_prf_expt = [7.551258701471315e-17, 8.410372761459275e-22, 8.326449013909671e-22, 7.622210880170329e-22, 7.36385411665091e-22, 7.19851940624738e-22, 7.056599224835375e-22, 1.999454191063505e-21, 4.5743570171712546e-17, 2.899330647975478e-17, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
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

        power_prf_expt = [2.868187149476448e-14, 1.7032422558322962e-15, 1.6758527265322561e-15, 1.5949093586256574e-15, 1.5443107522267113e-15, 1.5029517652861916e-15, 1.465921244435152e-15, 1.4329466419451686e-15, 1.4782003569469351e-15, 5.084282736077921e-16, 1.7413921058684176e-16, 5.939610457917997e-17, 2.017611093605016e-17, 6.8258652432253215e-18, 2.3000701391231354e-18, 7.719850169000919e-19, 2.580963471266393e-19, 8.595678925302582e-20, 2.8518299965480205e-20, 9.426077875068272e-21, 3.1039942243279507e-21, 1.0183844614789528e-21, 3.329054407431594e-22, 1.084339018374266e-22, 3.5193372244107506e-23, 1.1382149132553619e-23, 3.6683505375621555e-24, 1.1781915765770772e-24, 3.7711577005003054e-25, 1.2029872225741748e-25, 3.8246241402832903e-26, 1.2119124729193199e-26, 3.8275550102492486e-27, 1.204903520126013e-27, 3.7807334483015622e-28, 1.1825114164991603e-28, 3.686815410169479e-29, 1.1458435931628123e-29, 3.5500794343033874e-30, 1.0964795631668322e-30, 3.3761605587869755e-31, 1.0363724341186306e-31, 3.171678901787212e-32, 9.677256599409273e-33, 2.943839089145479e-33, 8.928609152037263e-34, 2.700045744995251e-34, 8.14133119425985e-35, 2.4484175408720606e-35, 7.367164819772226e-36, 2.29504353171893e-36, 9.983679437181603e-37, 1.3628671319402184e-36, 4.03082889617913e-36, 1.3565984872603937e-35, 4.634334195870871e-35, 1.5894556764882562e-34, 5.467826114987605e-34, 1.8864504451952386e-33, 6.527303849847087e-33, 2.2650416044486474e-32, 7.882594646772136e-32, 2.751123064507683e-31, 9.629326436099148e-31, 3.3800687382762256e-30, 1.1898573725994954e-29, 4.2005237408895534e-29, 1.4871311454138159e-28, 5.279969180548371e-28, 1.8799622840181433e-27, 6.7127784757002e-27, 2.403758832734423e-26, 8.632085454250082e-26, 3.108694604862126e-25, 1.1227380678543987e-24, 4.0664816145337764e-24, 1.477072310015554e-23, 5.380603806727432e-23, 1.9656755118049374e-22, 7.201962343173526e-22, 2.6463996188236796e-21, 9.752925088581617e-21, 3.6049593078015555e-20, 1.3364891463686775e-19, 4.970193239098854e-19, 1.8540641391092114e-18, 6.938132538961967e-18, 2.6046873260033036e-17, 9.810757919573201e-17, 3.7079618011840894e-16, 1.4064304486065158e-15, 1.4258792884561684e-15, 1.4476092027550419e-15, 1.4721555196446874e-15, 1.5001846713589123e-15, 1.244076883884112e-15, 9.750828100883135e-16, 7.682920941956602e-16, 6.10450846980309e-16]
        power_blk_expt = 8.108443242101153e8
        imag_k2_expt    = [0.003142770720683283, 0.003044131897194287, 0.002944671675195542, 0.002844422048201076, 0.0027434254231076946, 0.002641737075896859, 0.0025394283574769923, 0.0024365909517113605, 0.0023333426407409034]

        power_prf, power_blk, _, _, LNk = Obliqua.run_tides(
            omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, nul(rho), shear, bulk, bulkd,
            nul(rho), phi, perm, cfg
        )
        imag_k2 = -imag.(LNk)
        @test all(isapprox.(power_prf, power_prf_expt; rtol=rtol, atol=atol))
        @test isapprox(power_blk, power_blk_expt; rtol=rtol)
        @test all(isapprox.(imag_k2, imag_k2_expt; rtol=rtol, atol=atol))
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

        analytic_rtol = 1e-3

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
                            @test imag_k2 == -imag.(k_tidal) && imag_k2_ref == -imag.(k_tidal_ref)
                            # The sphere is nearly fluid at the lowest frequency, 2e-15 rad/s: Im k is 1.5e-3, and the
                            # shooting solvers have an absolute error of up to 6.5e-5.
                            tidal_limit = ifelse.(sigma .< 1e-14, 5e-2, 5e-3)
                            for (k, k_ref, limit) in ((k_tidal, k_tidal_ref, tidal_limit), (k_load, k_load_ref, 5e-3))
                                @test all(isapprox.(real.(k), real.(k_ref); rtol=analytic_rtol))
                                @test all(abs.(imag.(k .- k_ref)) .<= limit .* abs.(imag.(k_ref)))
                            end
                            # A passive body has sign(sigma) * Im(k_load) >= 0, the opposite sign to the tidal number.
                            @test all(sign.(sigma) .* imag.(k_load) .>= 0)
                        else
                            # The equilibrium tide of an incompressible fluid sphere.
                            @test all(isapprox.(real.(k_tidal), 1.5; rtol=1e-3))
                            @test all(iszero, imag.(k_tidal))
                            @test all(isapprox.(k_load, -1; rtol=1e-12))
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

        analytic_rtol = 1e-3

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
                        for (k, k_ref) in ((k_tidal, k_tidal_ref), (k_load, k_load_ref)), part in (real, imag)
                            @test all(isapprox.(part.(k), part.(k_ref); rtol=analytic_rtol))
                        end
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