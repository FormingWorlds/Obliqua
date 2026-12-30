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
    planet_radius = 2e6 # m, above the fluid segment
    gravity = 1.62 # m/s² at the outer boundary
    # The enclosed mean density follows from g = GM/R² and M = 4πR³ρ/3.
    rho_ratio = first(density) * (4π * G * surface) / (3 * gravity)
    z = (radius[1:end-1] + radius[2:end]) / 2 .- first(radius) # m above the base
    blank = zeros(nlats, nlons)
    weights = sin.(lat_vals) .* dres^2

    # Integrate each heat map over solid angle and then over the shell volumes.
    angular(map) = vec(sum(weights .* map; dims = (1, 2)))
    volume_integral(profile) = sum(volume .* profile)
    # Degree 2 in mode_power for a unit squared potential amplitude.
    tidal_power(k) = -5 * planet_radius * omega * imag(k) / (8π * G)
    function shell(profile, visc, shear, bulk = blank, darcy = blank)
        return Obliqua.run_fluid1d(omega, density, radius, visc, rho_ratio, [shear, bulk, darcy], planet_radius;
                                    sigma_R_prf = profile, H_R = height, g_top = gravity)
    end

    _, k_inf, _ = Obliqua.run_fluid0d(omega, density, radius, rho_ratio, planet_radius;
                                         sigma_R = 1e-7, g_top = gravity)
    baseline = tidal_power(k_inf)
    @testset "Exponential decay above the uniform background" begin
        heat, _, _, _, friction, drag, k, _ = shell("exp", viscosity, blank)
        @test volume_integral(heat) ≈ tidal_power(k) rtol = 1e-12
        # The effective drag is 0.3 times 0.001 per second.
        expected_k, _ = Obliqua.fluid0d.compute_fluid_lovenumbers(
            omega, surface, surface - first(radius), gravity, rho_ratio, 2, 3e-4)
        @test k ≈ expected_k rtol = 1e-12
        @test angular(drag) ≈ heat rtol = 1e-12
        @test all(iszero, friction)
        # Below the exponential component the shell retains a uniform baseline.
        excess = tidal_power(k) - baseline
        shape = baseline .+ excess .* exp.(-z ./ height)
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
        # The friction peak lies 40 km above the base. Its width is 5 km.
        # Subtract the value exp(-32) at the base before taking the ratio.
        f = angular(friction)
        @test f[4] ≈ f[5] rtol = 1e-12
        @test f[3] / f[4] ≈ (exp(-4.5) - exp(-32)) / (exp(-0.5) - exp(-32)) rtol = 1e-12

        # All viscosities exceed 100 Pa s. The last centre sets the transition height.
        # The sigmoid reaches 1 there before subtraction of its value at the base.
        d = angular(drag)
        offset = (1 + tanh(-4)) / 2
        sigmoid = (1 .+ tanh.(8 .* z[1:end-1] ./ last(z) .- 4)) ./ 2
        @test d[1:end-1] ./ last(d) ≈ (sigmoid .- offset) ./ (1 - offset) rtol = 1e-12

        # With the crossing at 10 km the drag width is max(10/8, 20/10) km.
        visc = [110.0; fill(90.0, length(z) - 1)]
        narrow = angular(shell("dynamic_interp", visc, blank)[6])
        offset = (1 + tanh(-2.5)) / 2
        @test first(narrow) / last(narrow) ≈ (0.5 - offset) / (1 - offset) rtol = 1e-12
    end

    @testset "Basal heating below the cap" begin
        # The three maps together supply a tenth of the baseline before decay.
        mean_heat = baseline / (60 * sum(volume))
        basal = fill(mean_heat / (nlons * sum(weights)), nlats, nlons)
        heat, shear, bulk, darcy, friction, drag, _, _ =
            shell("dynamic_interp", viscosity, basal, 2 .* basal, 3 .* basal)
        exp_heat, _, _, _, _, exp_drag, _, _ = shell("exp", viscosity, basal)
        @test exp_heat ≈ mean_heat .+ angular(exp_drag) rtol = 1e-12
        expected = mean_heat .* exp.(-(z ./ height) .^ 1.5)
        @test angular(shear) ≈ expected rtol = 1e-12
        @test angular(bulk) ≈ 2 .* expected rtol = 1e-12
        @test angular(darcy) ≈ 3 .* expected rtol = 1e-12
        @test volume_integral(6 .* expected + angular(drag)) ≈ baseline rtol = 1e-12
        @test heat ≈ 6 .* expected + angular(friction) + angular(drag) rtol = 1e-12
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
