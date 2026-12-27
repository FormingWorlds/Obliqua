# A melt above a layered mantle on a liquid core: the solid and the melt as a pair (models/melt_above.jl) against one
# column of the whole planet (fluid1d-relax), degree 2.

using Test
using Obliqua
using DelimitedFiles: readdlm, writedlm

const COLUMN_R = 6.371e6                                        # planet radius [m]
mantle_density(x) = 4960. - 2200. * ((x - 0.55) / 0.45)^2       # [kg/m3] at the radius x R

"""
    layered_planet(kind, a, b, η, η_mush, lighter; n_melt=60) -> NamedTuple

Layers of a planet with a solid from 0.55 R to a R, a mush up to b R and a melt that is lighter than the mantle by the
fraction `lighter`: a uniform melt (`kind` "uni"), or a melt with the density slope of the mantle ("neu", "mush"), whose
bulk modulus makes it neutrally stratified. `part` is 1 in the solid, 2 in the mush, 3 in the melt.
"""
function layered_planet(kind, a, b, η, η_mush, lighter; n_melt=60)
    faces, part = [0.55], Int[]
    for (top, n, p) in ((a, 120, 1), (b, b > a ? 40 : 0, 2), (1., n_melt, 3))
        append!(faces, range(faces[end], top, length=n + 1)[2:end])
        append!(part, fill(p, n))
    end
    r, x, ρ_core = COLUMN_R .* faces, (faces[1:end-1] .+ faces[2:end]) ./ 2, 10738.33
    ρ = [p < 3 ? mantle_density(x) : (1 - lighter) * mantle_density(kind == "uni" ? b : x) for (x, p) in zip(x, part)]
    K = [1.5e11, 1e11, 1e18][part]
    if kind != "uni"
        g = Obliqua.G .* 4π / 3 .* (ρ_core * r[1]^3 .+ cumsum(ρ .* diff(r .^ 3))) ./ r[2:end] .^ 2
        melt = findall(==(3), part)
        for i in melt
            lo, hi = max(i - 1, melt[1]), min(i + 1, melt[end])
            K[i] = ρ[i]^2 * g[i] * COLUMN_R * (x[hi] - x[lo]) / (ρ[lo] - ρ[hi])
        end
    end
    return (r = r, ρ = ρ, η = [η, η_mush, 1.][part], μ = [6.6e10, 1e9, 10.][part], K = K, part = part)
end

"""
Re k2 and the heat of the solid, the mush and the melt in units of -Im k2, for `models` = (solid, mush, melt). `porous` is
the porosity `ϕ` of the mush, the bulk modulus `Kd` of its drained frame [Pa] and its permeability `perm` [m2].
`frequency` is the angular frequency of the tide [rad/s] and `drag` the friction rate [1/s].
"""
function column_tide(c, models; mush_is_solid=true, dr=(300, 3000), frequency=1e-5, drag=1e-4,
                     core="liquid", inertia=false, porous=(ϕ=0., Kd=1e11, perm=0.))
    cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
    ob = cfg["orbit"]["obliqua"]
    ob["module_solid"], ob["module_mushy"], ob["module_fluid"] = models
    ob["material_mu"], ob["min_frac"], ob["enforce_ec"] = "maxwell", 1e-4, true
    whole = models[1] == "fluid1d-relax"            # its layers are one phase for the segments
    limits = whole ? (1e30, 1e30) : (mush_is_solid ? 1e10 : 1e16, 1e10)
    for (interface, limit) in zip(ob["interfaces"], limits)
        interface["value"] = limit
    end
    ob["solid"]["dr_min"], ob["solid"]["dr_max"] = dr
    ob["solid"]["inertial_terms"] = whole || inertia
    ob["solid"]["core"] = core
    merge!(ob["fluid"], Dict("sigma_R" => drag, "sigma_R_inf" => drag, "efficiency" => 1., "sigma_R_prf" => "uniform",
                             "visc_fluid" => 1e10, "slip" => "freeslip", "pores" => "closed"))
    N, mush = length(c.ρ), c.part .== 2
    ϕ, Kd = porous.ϕ .* mush .+ (porous.ϕ > 0) .* (c.part .== 3), ifelse.(mush, porous.Kd, c.K)
    return mktempdir() do dir
        cfg["params"]["out"]["path"] = dir
        H, _, _, _, k = Obliqua.run_tides(frequency, frequency, 0.1, 1.5e10, 1.99e30, c.ρ, c.ρ, c.r, c.η, fill(1e30, N), c.μ, c.K, Kd,
                                          fill(1e10, N), ϕ, porous.perm .* mush, cfg)
        heat = H .* c.ρ .* diff(c.r .^ 3)
        share(p) = -imag(only(k)) * sum(heat[c.part.==p]; init=0.) / sum(heat)
        return [real(only(k)), share(1), share(2), share(3)]
    end
end

@testset "Layered planet with a melt" begin
    # columns with cells of 150 to 1500 m, 480 layers in a melt with a density slope; the heats in units of -Im k2
    data = readdlm(joinpath(@__DIR__, "data", "melt_columns.csv"), ','; skipstart=1)
    rows = [(kind = String(row[1]), planet = Tuple(Float64.(row[2:6])), column = Float64.(row[7:10])) for row in eachrow(data)]
    @test [count(x -> x.kind == kind, rows) for kind in ("uni", "neu", "mush")] == [63, 63, 30]
    limit = (re = 3e-3, im = 0.03, heat = 0.03)
    agrees(x, y, limit) = isapprox(x[1], y[1], rtol=limit.re) && isapprox(sum(x[2:4]), sum(y[2:4]), rtol=limit.im) &&
                          isapprox(x[2] + x[3], y[2] + y[3], rtol=limit.heat) && isapprox(x[4], y[4], rtol=limit.heat)

    pairs_of = Vector{Float64}[]                    # Re k2 and the three heats of the pair, in the order of the file
    @testset "$kind melt, mush as a part of the solid" for kind in ("uni", "neu", "mush")
        for x in filter(x -> x.kind == kind, rows)
            pair = column_tide(layered_planet(kind, x.planet...), ("solid1d-relax", "none", "fluid0d"))
            @test agrees(pair, x.column, limit)
            push!(pairs_of, pair)
        end
    end
    if haskey(ENV, "OBLIQUA_PLOT_DIR")
        writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], "columns.csv"), pairs_of, ',')
    end

    @testset "mush of 1e15 Pa s without a model" begin
        # it moves with the solid without heat: a rough rule for the melt and the solid
        for x in filter(x -> x.kind == "mush" && x.planet[4] == 1e15, rows)
            pair = column_tide(layered_planet("mush", x.planet...), ("solid1d-relax", "none", "fluid0d"); mush_is_solid=false)
            @test iszero(pair[3])
            @test agrees(pair, x.column, (re = 0.03, im = 0.05, heat = 0.25))
        end
    end

    @testset "heat that a mush without a model leaves out" begin
        # total heat over that of the whole column, for a thin and a thick mush; the solid solver finds it all
        total(x) = sum(x[2:4])
        for (thick, η_mush, found) in ((0.02, 1e13, 0.92), (0.2, 1e15, 0.17))
            c = layered_planet("uni", 0.9 - thick, 0.9, 1e20, η_mush, 0.05)
            column = total(column_tide(c, ntuple(_ -> "fluid1d-relax", 3)))
            pair(solid, mush) = total(column_tide(c, (solid, mush, "fluid0d"); mush_is_solid=false))
            @test pair("solid1d-relax", "none") / column ≈ found atol=0.005
            @test pair("solid1d-mush-relax", "solid1d-mush-relax") / column ≈ 1 atol=0.02
        end
    end

    @testset "porous mush below the melt" begin
        # the solid solver with melt in the pores of the mush, and no flow through the floor of the melt
        for porous in ((ϕ=0.2, Kd=8e10, perm=1e-5), (ϕ=0.1, Kd=7e10, perm=1e-5))
            c = layered_planet("uni", 0.8, 0.9, 1e19, 1e15, 0.1)
            pair = column_tide(c, ("solid1d-mush-relax", "solid1d-mush-relax", "fluid0d"); mush_is_solid=false, porous)
            column = column_tide(c, ntuple(_ -> "fluid1d-relax", 3); porous)
            @test pair[1] ≈ column[1] rtol=1e-3
            @test all(isapprox.(pair[2:4], column[2:4]; rtol=0.01))
        end
    end

    @testset "Inertia at short tidal periods, $frequency rad/s" for (frequency, excess) in ((1e-5, 0.), (1e-4, 0.015), (2.5e-4, 0.07), (5e-4, 0.28))
        c = layered_planet("uni", 0.773, 0.773, 1e20, 0., 0.1)
        tide(core; models=("solid1d-relax", "none", "fluid0d"), inertia=true) = column_tide(c, models; frequency, drag=1e-2, core, inertia)
        column, pair = tide("liquid"; models=ntuple(_ -> "fluid1d-relax", 3)), tide("inertial-liquid")
        @test pair[1] ≈ column[1] rtol=1e-3
        @test all(isapprox.(pair[[2, 4]], column[[2, 4]]; rtol=0.01))
        @test tide("liquid")[4] / column[4] - 1 ≈ excess atol=0.005
        frequency == 5e-4 && @test tide("inertial-liquid"; inertia=false)[4] / column[4] - 1 ≈ 0.16 atol=0.005
    end

    @testset "Inertia of the liquid core below the tidal band, $frequency rad/s" for frequency in (0., 1e-13)
        c = layered_planet("uni", 0.773, 0.773, 1e20, 0., 0.1)
        inertial, static = (column_tide(c, ("solid1d-relax", "none", "fluid0d"); frequency, core, inertia=true)
                            for core in ("inertial-liquid", "liquid"))
        @test inertial[1] ≈ static[1] rtol=1e-4
        frequency == 0 || @test all(isapprox.(inertial[[2, 4]], static[[2, 4]]; rtol=0.01))
    end

    @testset "column results" begin
        for i in (2, 24, 63, 67, 105, 133)
            x = rows[i]
            c = layered_planet(x.kind, x.planet...; n_melt=x.kind == "uni" ? 60 : 480)
            column = column_tide(c, ntuple(_ -> "fluid1d-relax", 3); dr=(150, 1500))
            @test column ≈ x.column rtol=1e-4
            @test column[2] ≈ x.column[2] rtol=1e-2
        end
    end
end
