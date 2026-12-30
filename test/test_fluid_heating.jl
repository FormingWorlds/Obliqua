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
    gravity = 1.62 # m/s² at the outer boundary
    # The enclosed mean density follows from g = GM/R² and M = 4πR³ρ/3.
    rho_ratio = first(density) * (4π * G * surface) / (3 * gravity)
    depth = (radius[1:end-1] + radius[2:end]) / 2 .- first(radius)
    blank = zeros(nlats, nlons)
    weights = sin.(lat_vals) .* dres^2

    # Integrate each heat map over solid angle and then over the shell volumes.
    angular(map) = vec(sum(weights .* map; dims = (1, 2)))
    volume_integral(profile) = sum(volume .* profile)
    # Degree 2 in mode_power for a unit squared potential amplitude.
    tidal_power(k) = -5 * surface * omega * imag(k) / (8π * G)
    function shell(profile, visc, basal)
        return Obliqua.run_fluid1d(omega, density, radius, visc, rho_ratio, [basal, blank, blank], surface;
                                    sigma_R_prf = profile, H_R = height, g_top = gravity)
    end

    _, k_inf, _ = Obliqua.run_fluid0d(omega, density, radius, rho_ratio, surface;
                                         sigma_R = 1e-7, g_top = gravity)
    baseline = tidal_power(k_inf)
    @testset "Exponential decay above the uniform background" begin
        heat, _, _, _, friction, drag, k, _ = shell("exp", viscosity, blank)
        @test volume_integral(heat) ≈ tidal_power(k) rtol = 1e-12
        @test angular(drag) ≈ heat rtol = 1e-12
        @test all(iszero, friction)
        # Below the exponential component the shell retains a uniform baseline.
        excess = tidal_power(k) - baseline
        shape = baseline .+ excess .* exp.(-depth ./ height)
        @test heat ≈ shape .* (tidal_power(k) / volume_integral(shape)) rtol = 1e-12
        # Consecutive differences cancel the constant background and the normalisation.
        drop = -diff(heat)
        @test all(>(0), drop)
        @test drop[2:end] ≈ drop[1:end-1] .* exp(-1 / 2) rtol = 1e-12
    end

    @testset "Friction and drag in the absence of basal heating" begin
        heat, shear, _, _, friction, drag, k, _ = shell("dynamic_interp", viscosity, blank)
        @test all(iszero, shear)
        @test heat ≈ angular(friction) + angular(drag) rtol = 1e-12
        @test volume_integral(heat) ≈ tidal_power(k) rtol = 1e-12
        # The Gaussian is centred at 40 km and has a standard deviation of 5 km.
        f = angular(friction)
        @test f[4] ≈ f[5] rtol = 1e-12
        @test f[3] / f[4] ≈ (exp(-4.5) - exp(-32)) / (exp(-0.5) - exp(-32)) rtol = 1e-12
    end

    @testset "Basal heating below the cap" begin
        # Even without decay, this map supplies only a tenth of the baseline.
        basal = fill(baseline / (10 * sum(volume) * nlons * sum(weights)), nlats, nlons)
        _, shear, _, _, _, drag, _, _ = shell("dynamic_interp", viscosity, basal)
        expected = baseline / (10 * sum(volume)) .* exp.(-(depth ./ height) .^ 1.5)
        @test angular(shear) ≈ expected rtol = 1e-12
        @test volume_integral(expected + angular(drag)) ≈ baseline rtol = 1e-12
    end

    @testset "Saturated basal heating" begin
        basal = fill(baseline / first(volume), nlats, nlons)
        for visc in (viscosity ./ 4, collect(190.0:-20:10))
            heat, shear, _, _, friction, drag, k, _ = shell("dynamic_interp", visc, basal)
            @test volume_integral(angular(shear)) ≈ baseline / 4 rtol = 1e-12
            @test volume_integral(angular(drag)) ≈ 3 * baseline / 4 rtol = 1e-12
            @test volume_integral(angular(friction)) ≈ tidal_power(k) - baseline rtol = 1e-12
            @test heat ≈ angular(shear + friction + drag) rtol = 1e-12
            d = angular(drag)
            if first(visc) < 100
                @test d ≈ fill(last(d), length(d)) rtol = 1e-12
            else
                # Viscosity reaches 100 Pa s at 50 km. The sigmoid midpoint lies at 25 km.
                offset = (1 + tanh(-4)) / 2
                @test d[3] / d[end] ≈ (0.5 - offset) / (1 - offset) rtol = 1e-12
                @test d[6:end] ≈ fill(last(d), 5) rtol = 1e-12
            end
        end
    end
end
