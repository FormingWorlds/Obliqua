# Tests of Veitchii through run_tides (src/segments.jl, src/driver.jl): agreement with the Paper I column model
# (fluid1d_relax) on a fine grid, energy consistency and passivity, frequency tables against direct solves, the
# previous call's grid and table, the heating channels in the netCDF output, and the assignment checks.
# Reference numbers: mode (2, 2, 1) of the mush test interior, constant layers: Veitchii at grid tolerance 1e-4
# within 4e-7 of 1e-6; fluid1d-relax with its layer faces moved to grid faces, first order and non-monotone in dr.

using Test
using NCDatasets
using Obliqua

@testset "veitchii run_tides" begin
    json = joinpath(RES_DIR, "interior_data", "test_mantle_mush_full_test.json")
    cfg0 = Obliqua.open_config(joinpath(TEST_DIR, "test.toml"))
    omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, _ = Obliqua.load.load_interior_mush_full(json, false)
    perm      = Obliqua.interior.get_permeability(phi, cfg0)
    perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg0)
    bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg0)
    z = zeros(length(rho))
    r = copy(radius); r[1] == 0 && (r[1] = 1e-6 * r[2])
    dv = 4π / 3 .* (r[2:end] .^ 3 .- r[1:end-1] .^ 3)

    # configuration: Veitchii on every phase (or fluid1d_relax with the one-segment set-up), one mode or the spectrum
    function config(model; spectrum = :one, dr = (300, 3000), out = mktempdir(), veitchii = Dict{String,Any}())
        c = deepcopy(cfg0); o = c["orbit"]["obliqua"]
        if spectrum === :one
            o["s_min"] = o["s_max"] = 1; o["m"] = [2]
        else
            o["s_min"] = o["s_max"] = "none"; o["m"] = [0, 2]
        end
        if model == "veitchii"
            o["module_solid"] = o["module_mushy"] = o["module_fluid"] = "veitchii"
            o["veitchii"] = veitchii
        else
            o["module_solid"], o["module_mushy"], o["module_fluid"] = "solid1d", "none", "fluid1d-relax"
            o["interfaces"] = visc_interfaces(1e30, 1e30)
        end
        o["solid"]["dr_min"], o["solid"]["dr_max"] = dr
        c["params"]["out"]["path"] = out
        return c
    end
    bulk_liq = fill(1e9, length(rho))   # melt bulk modulus [Pa]
    run(c) = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, copy(radius), visc, z, shear, bulk, bulkd, bulk_liq,
                               phi, perm, c)

    @testset "against fluid1d_relax on a fine grid" begin
        # fluid1d-relax gives each cell the layer of its centre, so every layer face sits on the nearest grid face;
        # Veitchii with the faces moved there solves the same problem (measured 5.7e-8 in Im k and 2.0e-8 in Re k at
        # 30-300 m on a grid adapted to 1e-6; adapted to 1e-5 its error, estimated 1.4e-6 to 3.4e-6, exceeds the checks)
        dr = (30, 300)
        g = Obliqua.fluid1d_relax.common.solver_grid(Float64(radius[1]), Float64(radius[end]), dr...)
        gc = 0.5 .* (g[1:end-1] .+ g[2:end])
        moved = [j in (1, length(radius)) ? Float64(radius[j]) : g[searchsortedfirst(gc, radius[j])]
                 for j in eachindex(radius)]
        @test all(diff(moved) .> 0)
        lay = Dict{String,Any}("profile" => "layers", "grid_tol" => 1e-6)
        kf = run(config("fluid1d-relax"; dr = dr))[5][1]
        km = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, moved, visc, z, shear, bulk, bulkd, bulk_liq, phi,
                               perm, config("veitchii"; veitchii = lay))[5][1]
        @test abs(imag(km) / imag(kf) - 1) < 1e-6
        @test abs(real(km) / real(kf) - 1) < 1e-7
        # discrimination: on the true faces the two differ by the face placement of fluid1d-relax (3.7e-4)
        kv = run(config("veitchii"; veitchii = lay))[5][1]
        @test abs(imag(kv) / imag(kf) - 1) > 1e-4
        @test imag(kv) < 0                                   # σ > 0: dissipative
    end

    @testset "profile key reaches Veitchii" begin
        # the test interior runs from solid through one mush layer (porosity 0.2) to melt; the limited profile
        # ("nodes") gives those layers slopes and closes part of their faces, constant layers ("layers") do not.
        # Measured: Im k +2.9 % for "layers"
        kn = run(config("veitchii"))[5][1]
        cl = config("veitchii"; veitchii = Dict{String,Any}("profile" => "layers"))
        kl = run(cl)[5][1]
        @test imag(kl) < 0
        @test 0.015 < imag(kl) / imag(kn) - 1 < 0.05
        @test abs(real(kl) / real(kn) - 1) < 1e-3
    end

    @testset "spectrum: energy, passivity, tables against direct solves" begin
        out = mktempdir()
        ct = config("veitchii"; spectrum = :all, out = out)
        ct["orbit"]["obliqua"]["enforce_ec"] = true
        prf, blk, nmk, σ, k = run(ct)
        cd = config("veitchii"; spectrum = :all)
        cd["orbit"]["obliqua"]["enforce_ec"] = true
        cd["orbit"]["obliqua"]["tables"] = false
        _, blk_d, _, _, kd = run(cd)
        live = abs.(σ) .> 1e-18
        # synchronous rotation: (2, 0, 0) and (2, 2, 2) are static (Re k only, no heating)
        @test length(nmk) > 20 && count(.!live) == 2
        @test all(iszero, imag.(k[.!live]))
        # heating profile integrates to the power of the Love numbers (energy rescaling on)
        @test isapprox(sum(prf .* rho .* dv), blk; rtol = 1e-8)
        @test all(sign.(σ[live]) .* imag.(k[live]) .<= 0)
        # tables: the sums PROTEUS forms within the table tolerance (1e-3), every mode within a few times that
        @test abs(blk / blk_d - 1) < 1e-3
        @test maximum(abs.(imag.(k[live]) .- imag.(kd[live])) ./ abs.(imag.(kd[live]))) < 1e-2
        @test maximum(abs.(real.(k) .- real.(kd)) ./ abs.(real.(kd))) < 1e-4
        # channels of the netCDF output (one-cell maps): shear + bulk + Darcy + drag = heating profile, friction zero
        NCDataset(joinpath(out, "0_obliqua.nc")) do ds
            ch = sum(Float64.(Array(ds[v])) for v in ("P_T_s_glb_μ", "P_T_s_glb_κ", "P_T_s_glb_l", "P_T_s_glb_d"))
            P = Array(ds["P_T_s_prf"])
            @test size(ch) == (length(nmk), 1, 1, length(rho))
            @test isapprox(vec(ch[:, 1, 1, :]), vec(P); rtol = 1e-5, atol = 1e-6 * maximum(abs.(P)))   # Float32 storage
            @test all(iszero, Array(ds["P_T_s_glb_f"]))
        end
        # second call on the same output folder: grid and table of the first call, same result within the tolerance
        @test haskey(Obliqua.Veitchii.GRIDS, out)
        prf2, blk2, _, _, k2 = run(ct)
        @test abs(blk2 / blk - 1) < 1e-3
        @test maximum(abs.(real.(k2) .- real.(k)) ./ abs.(real.(k))) < 1e-4
    end

    @testset "rotation: Coriolis force through run_tides" begin
        # synchronous spin (2Ω/σ up to 2) on this solid and mush interior: a small change in the power (measured 3.0e-5,
        # within the error of the grids of the two runs), the heating still the tidal work of every mode
        out = mktempdir()
        cfg(cor; o = mktempdir()) = (c = config("veitchii"; spectrum = :all, out = o,
                                                veitchii = Dict{String,Any}("coriolis" => cor, "n_max" => 6));
                                     c["orbit"]["obliqua"]["enforce_ec"] = true; c)
        _, blk0, nmk, σ, k0 = run(cfg("none"))
        prf, blk, _, _, k = run(cfg("full"; o = out))
        live = abs.(σ) .> 1e-18
        @test 1e-7 < abs(blk / blk0 - 1) < 1e-3
        @test isapprox(sum(prf .* rho .* dv), blk; rtol = 1e-8)
        @test all(sign.(σ[live]) .* imag.(k[live]) .<= 0)
        @test k[.!live] == k0[.!live]                          # static modes: no Coriolis force
        # one table per (n, m, sign of σ); m = 0 shares one table for both signs
        @test sort([q[3:5] for q in keys(Obliqua.PRIORS) if q[1] == out]) == [(2, 0, 1), (2, 2, -1), (2, 2, 1)]
        # prograde and retrograde m = 2 modes at the same |σ| differ (measured 1.2e-5 in Re k); without rotation
        # they are conjugates
        i = findfirst(==((2, 2, -3)), nmk); j = findfirst(==((2, 2, 7)), nmk)
        @test σ[i] ≈ -σ[j]
        @test k0[i] ≈ conj(k0[j]) rtol = 1e-12
        @test abs(real(k[i]) - real(k[j])) > 1e-6
        # traditional approximation: reaches the solver (a different k) and agrees with the full force within the
        # error of the two grids, each adapted to 1e-3 with its own rotating chains (measured 6.5e-6 and 3.3e-5 on two
        # sets of grids); the approximation on one grid: test_veitchii.jl, "rotating chains" (k 1.1e-3 apart)
        _, blkt, _, _, kt = run(cfg("traditional"))
        @test kt != k
        @test abs(blkt / blk - 1) < 2e-3
        # chain length per frequency class ("auto", 12 to 60): the rotation is a small change here, so it agrees with
        # chain length 6; one table per (n, m, sign of σ, class), a rung per slow and band group
        oa = mktempdir()
        ca = cfg("full"; o = oa); ca["orbit"]["obliqua"]["veitchii"]["n_max"] = "auto"
        prfa, blka, _, _, ka = run(ca)
        @info "auto against chain length 6: power $(blka / blk - 1), Im k $(maximum(abs.(imag.(ka[live]) ./ imag.(k[live]) .- 1)))"
        @test abs(blka / blk - 1) < 1e-4 && isapprox(sum(prfa .* rho .* dv), blka; rtol = 1e-8)
        @test all(sign.(σ[live]) .* imag.(ka[live]) .<= 0)
        qa = [q for q in keys(Obliqua.PRIORS) if q[1] == oa]
        @test !isempty(qa) && all(q -> q[6] in (:slow, :band, :fast), qa)
        da = [(q, v) for (q, v) in Obliqua.Veitchii.DEGREES if q[1] == oa]
        @test !isempty(da) && all(((q, v),) -> q[5] !== :fast && v.L in Obliqua.Veitchii.RUNGS, da)
        # order m = 1: solved and passive; the degree-2 modes of order 1 carry no forcing in this coplanar orbit
        # (P_2^1(0) = 0), so they add no power
        c1 = cfg("full"); c1["orbit"]["obliqua"]["m"] = [0, 1, 2]
        prf1, blk1, nmk1, σ1, k1 = run(c1)
        i1 = [i for i in eachindex(nmk1) if nmk1[i][2] == 1 && abs(σ1[i]) > 1e-18]
        @info "m = 1: power $(blk1 / blk - 1), |Im k| $(extrema(abs.(imag.(k1[i1]))))"
        @test !isempty(i1) && all(sign.(σ1[i1]) .* imag.(k1[i1]) .< 0)
        @test abs(blk1 / blk - 1) < 1e-12 && isapprox(sum(prf1 .* rho .* dv), blk1; rtol = 1e-8)
    end

    @testset "fluid1d-relax: tables against direct solves" begin
        # "auto" leaves fluid1d-relax on direct solves (one per distinct mode, full maps): bit-identical to false
        cfg(t) = (c = config("fluid1d-relax"; spectrum = :all); c["orbit"]["obliqua"]["enforce_ec"] = true;
                  c["orbit"]["obliqua"]["tables"] = t; c)
        prf_d, blk_d, nmk, σ, kd = run(cfg(false))
        _, blk_a, _, _, ka = run(cfg("auto"))
        @test ka == kd && blk_a == blk_d
        prf_t, blk_t, _, _, kt = run(cfg(true))
        live = abs.(σ) .> 1e-18
        @test length(nmk) > 20 && count(.!live) == 2
        # static modes: the same equilibrium tide on both paths
        @test isapprox(kt[.!live], kd[.!live]; rtol = 1e-12)
        # the sums PROTEUS forms within the table tolerance (1e-3), every mode within a few times that
        @test abs(blk_t / blk_d - 1) < 1e-3
        @test maximum(abs.(imag.(kt[live]) .- imag.(kd[live])) ./ abs.(imag.(kd[live]))) < 1e-2
        @test maximum(abs.(real.(kt) .- real.(kd)) ./ abs.(real.(kd))) < 1e-4
        @test all(sign.(σ[live]) .* imag.(kt[live]) .<= 0)
        # heating profile (W/kg) integrates to the same power
        @test isapprox(sum(prf_t .* rho .* dv), blk_t; rtol = 1e-8)
        @test isapprox(sum(prf_t .* rho .* dv), sum(prf_d .* rho .* dv); rtol = 1e-3)
        # discrimination: the tables solve fewer frequencies, so the result is not bit-identical to direct solves
        @test kt != kd
    end

    @testset "assignment and option checks" begin
        # the whole column: Veitchii on the fluid phase alone is refused
        c = config("veitchii")
        c["orbit"]["obliqua"]["module_solid"], c["orbit"]["obliqua"]["module_mushy"] = "solid1d", "none"
        @test_throws ArgumentError run(c)
        # radial channel profiles only: no 3D maps
        c = config("veitchii"); c["orbit"]["obliqua"]["store_3D"] = true
        @test_throws ArgumentError run(c)
        # only the uniform drag law exists so far
        @test Obliqua.CONFIG_INDEX[("orbit.obliqua.fluid", "drag_law")].allowed == ("uniform",)
    end
end
