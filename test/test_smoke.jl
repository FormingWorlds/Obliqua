const TIER = :smoke

using Test, Obliqua
include("model_profiles.jl")

@testset "Tidal response of $model" for model in sort(collect(keys(Obliqua.MODEL_INPUTS)))
    cfg, phase = inp_config(model)
    profiles = inp_profiles(phase)
    heat, power, _, frequency, love = inp_tides(profiles, cfg)
    @test length(heat) == length(profiles.rho)
    @test all(isfinite, heat)
    @test isfinite(power)
    @test power >= 0
    if model != "solid1d-equil-relax"
        @test power > 0
    end
    @test all(frequency .* imag.(love) .<= 0)
    @test !isempty(love) && all(isfinite, love)
end
