const TIER = :slow

# Tests of the tutorial script examples/veitchii_earth.jl: its column, its peak finder, and run_tides through it (energy
# closure, passivity, k2, the Coriolis force switched off, and the drag of the rotating outer core near its drag rate).

using Test

@testset "veitchii earth tutorial script" begin
    tut = Module(:VeitchiiEarthTutorial)
    Base.include(tut, joinpath(ROOT_DIR, "examples", "veitchii_earth.jl"))
    cd(ROOT_DIR) do
        c = tut.column()
        d = tut.JSON.parsefile(joinpath("res", "interior_data", tut.COLUMN))

        # bottom to top: solid inner core, liquid outer core, solid mantle, mush, lid; 45 layers
        @test length(c.ρ) == 45 && length(c.r) == 46 && issorted(c.r)
        runs = [c.region[1]]
        foreach(x -> x == runs[end] || push!(runs, x), c.region)
        @test runs == ["inner_core", "outer_core", "mantle", "mush", "lid"]
        @test occursin("PREM", d["source"]) && occursin("core_azd_lid.json", d["source"])
        # only the mush is porous among the silicate layers, and only the outer core is fluid-like
        @test all(c.ϕ[c.region .== "mush"] .> 0.2) && all(iszero, c.ϕ[c.region .∈ Ref(("inner_core", "mantle", "lid"))])
        @test all(c.η[c.region .== "outer_core"] .< 1) && all(c.η[c.region .!= "outer_core"] .> 1e14)
        # the variants change only what they say
        s = tut.variant(c, "stiff_inner_core")
        @test all(s.η[c.region .== "inner_core"] .== 1e24) && s.η[c.region .!= "inner_core"] == c.η[c.region .!= "inner_core"]
        m = tut.variant(c, "solid_mush"); i = findfirst(==("mush"), c.region)
        @test m.ϕ[i] == 0 && m.μ[i] == c.μ[i-1] && m.ρ[[1:i-1; i+1:end]] == c.ρ[[1:i-1; i+1:end]]
        md = tut.variant(c, "mush_density"); mr = tut.variant(c, "mush_rheology")
        @test md.ρ == m.ρ && md.μ == c.μ && md.ϕ == c.ϕ && mr.ρ == c.ρ && mr.μ == m.μ && mr.η == m.η && mr.ϕ == m.ϕ
        p = tut.variant(c, "prem")
        @test p.r == c.r && p.ϕ[i] == 0 && p.ρ[[1:i-1; i+1:end]] == c.ρ[[1:i-1; i+1:end]]

        # peak finder: the maximum of a Lorentzian on a coarse grid, refined between its neighbours
        σ = tut.logspace(1e-4, 1e-2, 21)
        y = @. 1 / ((σ - 2.1e-3)^2 + (1e-5)^2)
        @test tut.peaks(y) == [argmin(abs.(σ .- 2.1e-3))]
        @test isempty(tut.peaks(collect(1.0:5.0)))

        call(chain, σs; kw...) = tut.solve(mktempdir(), c, σs, chain; kw...)
        σs = [1e-4, 1e-3]
        n2 = call("n2", σs)
        m2 = call("m2", σs)
        off = call("m2", σs; coriolis_off = ["surface_fluid", "buried_fluid", "mush", "solid"])
        @test n2.σ ≈ σs rtol = 1e-10
        for x in (n2, m2, off)
            @test all(abs.(x.closure .- 1) .< 1e-3)    # heating = tidal work (measured within 5e-6)
            @test all(imag.(x.k) .< 0)                 # passive
        end
        # elastic Love number of the column at 1e-4 rad/s (measured 0.29941 - 7.452e-4 i; the grid moves it by 1e-4)
        @test real(n2.k[1]) ≈ 0.29942 atol = 1e-3
        @test imag(n2.k[1]) ≈ -7.452e-4 rtol = 1e-2
        # Coriolis force off in every region: the solve without rotation (measured 3e-8); rotation changes k by 4 %
        # at 1e-3 rad/s
        @test off.k ≈ n2.k rtol = 1e-4
        @test !isapprox(m2.k[2], n2.k[2]; rtol = 1e-2)

        # m = 0 near the drag rate of the outer core: 5.8 % more dissipation than without rotation (measured), almost
        # all of it gone with the Coriolis force off in the outer core
        σd = [1.3e-5, 1.4e-5]
        r0 = imag(call("m0", σd).k[1]) / imag(call("n2", σd).k[1]) - 1
        rc = imag(call("m0", σd; coriolis_off = ["buried_fluid"]).k[1]) / imag(call("n2", σd).k[1]) - 1
        @test 0.04 < r0 < 0.08 && abs(rc) < 0.01
    end
end
