const TIER = :unit

# Tests of the phase interfaces (src/interior.jl: Interface, interfaces_from_config, classify_layers) and of
# get_layers on phase labels: the viscosity thresholds of earlier versions, other variables, and the error contract.

using Test
using Obliqua
using Obliqua.interior: Interface, interfaces_from_config, classify_layers

@testset "phase interfaces" begin
    # ten layers between 3480 and 6371 km with viscosities across both thresholds (two exactly on them)
    r = collect(range(3.48e6, 6.371e6, length=11))
    η = [1e22, 1e20, 5e13, 1e13, 1e9, 5e5, 1e5, 1e2, 1e2, 1e2]
    ϕ = [0.0, 0.01, 0.02, 0.05, 0.2, 0.4, 0.5, 0.9, 1.0, 1.0]
    K = 1e-12 .* ϕ .^ 3
    legacy = [Interface("solid", "mush", "viscosity", 5e13), Interface("mush", "fluid", "viscosity", 5e5)]

    @testset "viscosity thresholds as before" begin
        # solid strictly above the solid | mush value, fluid strictly below the mush | fluid value, mush otherwise (also on the thresholds)
        @test classify_layers(r, legacy; η=η) == [1, 1, 0, 0, 0, 0, 2, 2, 2, 2]
        # the interfaces of test/test.toml
        ifs = interfaces_from_config(Obliqua.open_config(joinpath(@__DIR__, "test.toml"))["orbit"]["obliqua"]["interfaces"])
        @test [(i.lower, i.upper, i.variable, i.value) for i in ifs] ==
              [("solid", "mush", "viscosity", 5e13), ("mush", "fluid", "viscosity", 5e5)]
        # overlapping thresholds (mush | fluid above solid | mush): solid takes precedence, as in get_layers
        @test classify_layers(r, [Interface("solid", "mush", "viscosity", 1e10),
                                  Interface("mush", "fluid", "viscosity", 1e15)]; η=η) == [1, 1, 1, 1, 2, 2, 2, 2, 2, 2]
        # one segment for the whole column (fluid1d_relax set-up): everything fluid
        @test all(==(2), classify_layers(r, [Interface("solid", "mush", "viscosity", 1e30),
                                             Interface("mush", "fluid", "viscosity", 1e30)]; η=η))
    end

    @testset "other variables" begin
        # solid | mush by porosity (Veitchii's criterion), mush | fluid by viscosity
        ifs = [Interface("solid", "mush", "porosity", 0.03), Interface("mush", "fluid", "viscosity", 1e8)]
        @test classify_layers(r, ifs; η=η, ϕ=ϕ) == [1, 1, 1, 0, 0, 2, 2, 2, 2, 2]
        # permeability; layers with K = 0 stay solid
        @test classify_layers(r, [Interface("solid", "mush", "permeability", 1e-16)]; K=K) == [1, 1, 1, 0, 0, 0, 0, 0, 0, 0]
        # radius of the layer centre: centres at 3.62, 3.91, ... Mm; 5.0 Mm lies between layers 5 and 6
        @test classify_layers(r, [Interface("solid", "fluid", "radius", 5.0e6)]) == [1, 1, 1, 1, 1, 2, 2, 2, 2, 2]
        # a fluid layer below a mush layer is allowed in the labels (no surface connection imposed here)
        @test classify_layers(r, [Interface("mush", "fluid", "viscosity", 1e14)]; η=[1e15, 1e13, 1e15, 1e15, 1e15,
                                  1e15, 1e15, 1e15, 1e15, 1e13]) == [0, 2, 0, 0, 0, 0, 0, 0, 0, 2]
    end

    @testset "config list and get_layers on labels" begin
        ifs = interfaces_from_config([Dict("lower" => "solid", "upper" => "mush", "variable" => "porosity", "value" => 0.03),
                                      Dict("lower" => "mush", "upper" => "fluid", "variable" => "viscosity", "value" => 1e8)])
        @test length(ifs) == 2 && ifs[1].variable == "porosity" && ifs[2].value == 1e8
        # labels -> segments
        new = Obliqua.get_layers(r, classify_layers(r, legacy; η=η); min_frac=0.02)
        @test new[5] == ["solid", "mush", "fluid"]
        @test_throws ArgumentError Obliqua.get_layers(r, [1, 1, 0]; min_frac=0.02)
    end

    @testset "error contract" begin
        @test_throws ArgumentError Interface("fluid", "solid", "viscosity", 1e8)     # order solid < mush < fluid
        @test_throws ArgumentError Interface("solid", "ice", "viscosity", 1e8)       # unknown phase
        @test_throws ArgumentError Interface("solid", "mush", "temperature", 1e3)    # unknown variable
        @test_throws ArgumentError Interface("solid", "mush", "viscosity", NaN)
        # two interfaces from the same lower phase
        @test_throws ArgumentError interfaces_from_config([
            Dict("lower" => "solid", "upper" => "mush", "variable" => "viscosity", "value" => 1e13),
            Dict("lower" => "solid", "upper" => "fluid", "variable" => "viscosity", "value" => 1e8)])
        # a criterion needs its profile, of one value per layer
        @test_throws ArgumentError classify_layers(r, [Interface("solid", "mush", "porosity", 0.03)]; η=η)
        @test_throws ArgumentError classify_layers(r, legacy; η=η[1:5])
    end
end
