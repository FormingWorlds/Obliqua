const TIER = :unit

using Test
using Obliqua
using Obliqua.constants: G, dres, lat_vals, nlats, nlons

@testset "Fluid shell heating" begin
    radius = collect(1.7e6:1e4:1.8e6) # m
    volume = (4π / 3) .* diff(radius .^ 3)
    density = fill(3000.0, length(volume)) # kg/m³
    viscosity = fill(200.0, length(volume)) # Pa s
    omega = 4e-5 # rad/s
    height = 2e4 # m
    surface = last(radius)
    blank = zeros(nlats, nlons)
    weights = sin.(lat_vals) .* dres^2

    # Integrate each heat map over solid angle and then over the shell volumes.
    angular(map) = vec(sum(weights .* map; dims = (1, 2)))
    power(profile) = sum(volume .* profile)
    response(k) = -5 * surface * omega * imag(k) / (8π * G)
    function shell(profile, visc, basal)
        return Obliqua.run_fluid1d(omega, density, radius, visc, 0.15, [basal, blank, blank], surface;
                                    sigma_R_prf = profile, H_R = height, g_top = 1.62)
    end

    @testset "Exponential decay above the uniform background" begin
        heat, _, _, _, friction, drag, k, _ = shell("exp", viscosity, blank)
        @test power(heat) ≈ response(k) rtol = 1e-12
        @test angular(drag) ≈ heat rtol = 1e-12
        @test all(iszero, friction)
        # Consecutive differences cancel the constant background and the normalisation.
        drop = -diff(heat)
        @test all(>(0), drop)
        @test drop[2:end] ≈ drop[1:end-1] .* exp(-1 / 2) rtol = 1e-12
    end

    @testset "Friction and drag in the absence of basal heating" begin
        heat, shear, _, _, friction, drag, k, _ = shell("dynamic_interp", viscosity, blank)
        @test all(iszero, shear)
        @test heat ≈ angular(friction) + angular(drag) rtol = 1e-12
        @test power(heat) ≈ response(k) rtol = 1e-12
        @test argmax(angular(friction)) in (4, 5)
    end

    @testset "Saturated basal heating" begin
        # With no excess drag, the baseline Love number gives the whole energy budget.
        _, baseline, _ = Obliqua.run_fluid0d(omega, density, radius, 0.15, surface; sigma_R = 1e-7, g_top = 1.62)
        basal = fill(response(baseline) / first(volume), nlats, nlons)
        for visc in (viscosity ./ 4, collect(190.0:-20:10))
            heat, shear, _, _, friction, drag, k, _ = shell("dynamic_interp", visc, basal)
            @test power(angular(shear)) ≈ response(baseline) / 4 rtol = 1e-12
            @test power(angular(drag)) ≈ 3 * response(baseline) / 4 rtol = 1e-12
            @test power(angular(friction)) ≈ response(k) - response(baseline) rtol = 1e-12
            @test heat ≈ angular(shear + friction + drag) rtol = 1e-12
        end
    end
end
