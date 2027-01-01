const TIER = :slow

# Tests of the tutorial script examples/veitchii_magma.jl: its column (a homogeneous, nearly incompressible magma ocean
# on a solid metal core), its configuration, and run_tides through it at an inertial-wave peak and a trough.

using Test

@testset "veitchii magma tutorial script" begin
    tut = Module(:VeitchiiMagmaTutorial)
    Base.include(tut, joinpath(ROOT_DIR, "examples", "veitchii_magma.jl"))
    cd(ROOT_DIR) do
        c = tut.Earth.column(tut.COLUMN)
        d = tut.JSON.parsefile(joinpath("res", "interior_data", tut.COLUMN))

        # bottom to top: solid metal core, magma ocean; 45 layers
        @test length(c.ρ) == 45 && length(c.r) == 46 && issorted(c.r)
        core = c.region .== "core"; ocean = c.region .== "magma_ocean"
        @test all(core .| ocean) && findlast(core) + 1 == findfirst(ocean) && count(ocean) == 22
        @test occursin("PREM", d["source"]) && occursin("homogeneous", d["source"])
        @test all(iszero, c.ϕ[core]) && all(c.μ[core] .> 1e11) && all(c.η[core] .== 1e24)
        @test all(==(1), c.ϕ[ocean]) && all(==(100), c.η[ocean]) && all(==(c.ρ[ocean][1]), c.ρ[ocean])
        # nearly incompressible: the buoyancy frequency squared -ρ g² / K is below 3 % of (2Ω)² at the surface
        g = tut.Obliqua.constants.G * (4π / 3 * c.r[1]^3 * c.ρ[1] + sum(4π / 3 .* diff(c.r .^ 3) .* c.ρ)) / c.r[end]^2
        @test all(c.K[ocean] .== 1e15) && c.ρ[ocean][1] * g^2 / 1e15 < 0.03 * (2 * c.axial)^2
        # the runs set the band and the chain as named
        cfg = tut.config("check_n60")
        @test cfg["orbit"]["obliqua"]["veitchii"]["n_max"] == 60 && cfg["orbit"]["obliqua"]["N_sigma"] == 161
        @test cfg["orbit"]["obliqua"]["fluid"]["sigma_R"] == 1e-6

        # two frequencies at n_max = 40: the trough at σ / 2Ω = 0.4255 and the inertial-wave peak at 0.5380 of the
        # tutorial sweep, where rotation multiplies -Im k2 by 1.28 and 9.9 (measured on the sweep)
        x = (0.4255, 0.5380)
        function call(name)
            cfg = tut.config(name); o = cfg["orbit"]["obliqua"]
            per(s) = log10(2π / (s * 1e3 * tut.YR))
            o["N_sigma"] = 2; o["p_min"] = per(2 * c.axial * x[2]); o["p_max"] = per(2 * c.axial * x[1])
            cfg["params"]["out"]["path"] = mktempdir()
            r = tut.Earth.tides(c, cfg)
            cl, _ = tut.Earth.closure(r, c, 2, 2)
            return (σ = sort(r.σ), k = r.k[sortperm(r.σ)], closure = cl)
        end
        rot = call("check_n40")
        none = call("no_rotation")
        @test rot.σ ≈ 2 * c.axial .* collect(x) rtol = 1e-9
        for r in (rot, none)
            @test all(abs.(r.closure .- 1) .< 1e-3)    # heating = tidal work (measured within 2e-5)
            @test all(imag.(r.k) .< 0)                 # passive
        end
        # the peak is a resonance of the rotating ocean: without the Coriolis force it is gone
        f = imag.(rot.k) ./ imag.(none.k)
        @test f[2] > 5 && f[2] > 3 * f[1]
    end
end
