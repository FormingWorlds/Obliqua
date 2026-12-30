const TIER = :smoke

using Test, Obliqua
include("model_profiles.jl")

"""Check heating in W/kg and total power in W for one tidal mode."""
function valid_heating(model, heat, power)
    if model == "solid1d-equil-relax"
        return iszero(power) && all(iszero, heat)
    end
    return power > 0
end

"""Check the phase lag at each forcing frequency in rad/s."""
function valid_lag(model, frequency, love)
    model == "solid1d-equil-relax" && return all(isreal, love)
    return all(frequency .* imag.(love) .< 0)
end

@testset "Equilibrium and dissipative limits" begin
    equilibrium = "solid1d-equil-relax"
    @test !valid_heating(equilibrium, [1.0], 1.0)
    @test !valid_heating(equilibrium, [0.0], 1.0)
    @test !valid_heating(equilibrium, [1.0], 0.0)
    @test !valid_lag("solid1d", [1.0], [1 + 0im])
    @test !valid_lag(equilibrium, [1.0], [1 - 1im])
end

@testset "Tidal response of $model" for model in sort(collect(keys(Obliqua.MODEL_INPUTS)))
    cfg, phase = inp_config(model)
    profiles = inp_profiles(phase)
    heat, power, _, frequency, love = inp_tides(profiles, cfg)
    @test length(heat) == length(profiles.rho)
    @test all(isfinite, heat)
    @test isfinite(power)
    @test valid_heating(model, heat, power)
    @test length(frequency) == length(love) == 1
    @test valid_lag(model, frequency, love)
    @test !isempty(love) && all(isfinite, love)
end
