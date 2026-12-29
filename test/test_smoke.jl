const TIER = :smoke

using Test, Obliqua
include("model_profiles.jl")

@testset "Tidal response of $model" for model in sort(collect(keys(Obliqua.MODEL_INPUTS)))
    cfg, phase = inp_config(model)
    profiles = inp_profiles(phase)
    heat, power, love = inp_run(profiles, cfg)
    @test length(heat) == length(profiles.rho)
    @test all(isfinite, heat)
    @test isfinite(power)
    @test !isempty(love) && all(isfinite, love)
end
