using Test
using LinearAlgebra
using NCDatasets
using Obliqua
using Obliqua.constants
using Obliqua.solid0d


@testset "solid0d Module Tests" begin

    @testset "compute_solid_lovenumbers" begin
        # Setup typical planetary parameters (Earth-like mock variables)
        μc = complex(1.0e11, 1.0e9) # Complex shear modulus (with anelastic dissipation)
        mass_tot = 5.972e24         # Planet mass in kg
        R = 6.371e6                 # Planet radius in meters
        
        # Test Case 1: Standard Tidal Degree n = 2
        n2 = 2
        k2_T, k2_L = compute_solid_lovenumbers(μc, mass_tot, R, n2)
        
        # Verify return types conform to specified outputs
        @test k2_T isa ComplexF64
        @test k2_L isa ComplexF64
        
        # Analytical ground truth check for n = 2 formulas
        An_expected = 4. * (2. * 2^2 + 4. * 2 + 3.) / (3. * 2 * G * mass_tot^2) * π * R^4
        μc_n_expected = An_expected * μc
        factor_expected = 1. / (1. + μc_n_expected)
        
        @test k2_T ≈ (factor_expected * 3. / (2. * (2 - 1.)))
        @test k2_L ≈ (factor_expected * -1.0)

        # Test Case 2: Special Degree n = 1 Boundary Condition
        n1 = 1
        k1_T, k1_L = compute_solid_lovenumbers(μc, mass_tot, R, n1)
        
        @test k1_T == 0.0
        
        # Test Case 3: Purely elastic behavior (imaginary part = 0)
        μc_elastic = complex(8.0e10, 0.0)
        k2_T_el, k2_L_el = compute_solid_lovenumbers(μc_elastic, mass_tot, R, n2)
        @test imag(k2_T_el) == 0.0
        @test imag(k2_L_el) == 0.0
    end

    @testset "Hill mean with a relaxed shell" begin
        r = [1e6, 2e6, 3e6]
        μ = complex(5e10, 2e8)
        # The shells occupy 7/26 and 19/26 of the volume.
        relaxed = mean_cmu([zero(μ), μ], r)
        @test relaxed ≈ (19/52) * μ
        @test mean_cmu([μ, zero(μ)], r) ≈ (7/52) * μ
        @test iszero(mean_cmu(zeros(ComplexF64, 2), r))
        @test mean_cmu([1e-14 * μ, μ], r) ≈ relaxed rtol=1e-12
        @test mean_cmu(fill(1e-20 * μ, 2), r) ≈ 1e-20 * μ
    end

    @testset "Static tide and tidal work on an eccentric orbit" begin
        cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
        ob = cfg["orbit"]["obliqua"]
        ob["module_solid"] = "solid0d"
        ob["module_mushy"] = ob["module_fluid"] = "none"
        ob["m"] = [0, 2]
        ob["s_min"] = ob["s_max"] = "none"

        r = [3e6, 4e6, 5e6, 6e6]
        ρ = [4500.0, 4200.0, 3800.0]
        η, μ, K = fill(1e20, 3), fill(6e10, 3), fill(1.3e11, 3)
        z = zeros(3)
        mktempdir() do dir
            cfg["params"]["out"]["path"] = dir
            heat, work, modes, σ, k = Obliqua.run_tides(
                1e-5, 1.2e-5, 0.1, 1.1e10, 2e30, ρ, r, η, η, μ, K, K, z, z, z, cfg
            )
            i = only(findall(==((2, 0, 0)), modes))
            @test iszero(σ[i])
            @test all(isfinite, k)
            @test k[i] == 1.5
            NCDataset(joinpath(dir, "0_obliqua.nc")) do ds
                @test all(iszero, ds["P_T_s_prf"][i, :])
            end
            mass = (4π / 3) .* diff(r.^3) .* ρ
            @test isfinite(work) && work > 0
            @test dot(heat, mass) ≈ work rtol=1e-10
        end
    end

    @testset "mean_cmu (Hill-Averaging)" begin
        # Test Case 1: Uniform profile consistency
        # If all layers have the identical shear modulus, the average must exactly equal that value
        r_uniform = [0.0, 1.0e6, 2.0e6, 3.0e6]
        val = complex(5.0e10, 2.0e8)
        μc_uniform = [val, val, val] # length must match length(r) - 1
        
        @test mean_cmu(μc_uniform, r_uniform) ≈ val

        # Test Case 2: Basic Mathematical verification with two distinctive layers
        r_two = [1.0e6, 2.0e6, 3.0e6]
        μc_two = [complex(2.0e10, 0.0), complex(4.0e10, 0.0)]
        
        # Manually compute volumes and weight constraints
        V1 = (4/3) * π * (2.0e6^3 - 1.0e6^3)
        V2 = (4/3) * π * (3.0e6^3 - 2.0e6^3)
        Vtot = V1 + V2
        f1 = V1 / Vtot
        f2 = V2 / Vtot
        
        # Mathematical Voigt, Reuss, and Hill configurations
        μV_manual = (f1 * 2.0e10) + (f2 * 4.0e10)
        μR_manual = 1.0 / ((f1 / 2.0e10) + (f2 / 4.0e10))
        μHill_manual = 0.5 * (μV_manual + μR_manual)
        
        @test real(mean_cmu(μc_two, r_two)) ≈ μHill_manual
        
        # Test Case 3: Error Handling / Dimension Mismatch Assertions
        # A 4-element radial vector creates 3 shells, which cannot be broadcasted with 2 moduli entries.
        r_mismatch = [0.0, 1.0, 2.0, 3.0]      # produces 3 shells (lengths: 3)
        μc_mismatch = [complex(1.0), complex(2.0)] # length: 2

        @test_throws DimensionMismatch mean_cmu(μc_mismatch, r_mismatch)
    end
end


@testset "run_solid0d heating profile" begin
    # The 0D model spreads the tidal work of its Love number uniformly over the volume of the segment.
    G_si = Float64(Obliqua.constants.G)
    r = Obliqua.prec.(collect(range(5.0e6, 6.0e6, length=5)))
    dv = 4/3 * π .* (Float64.(r[2:end]).^3 .- Float64.(r[1:end-1]).^3)
    R = Obliqua.prec(6.4e6)
    ω = 2π / 3.2e4
    work(n, ω, k) = (2n + 1) * Float64(R) * ω / (8π * G_si) * -imag(k)   # tidal work at unit forcing [W]
    for n in (2, 3), s in (1, -1)
        prf, kT, _ = Obliqua.run_solid0d(s * ω, fill(s == 1 ? complex(6.5e10, 1e9) : complex(6.5e10, -1e9), 4), r, Obliqua.prec(6e24), R; n=n)
        @test length(prf) == length(r) - 1
        @test all(x -> x ≈ prf[1], prf)                         # uniform per volume
        @test sum(prf .* dv) ≈ work(n, s * ω, kT) rtol=1e-12   # integrates to the tidal work
        @test prf[1] > 0                                         # passive at either sign of ω
    end
    prf0, _, _ = Obliqua.run_solid0d(0.0, fill(complex(6.5e10, 1e9), 4), r, Obliqua.prec(6e24), R; n=2)
    @test all(iszero, prf0)                                      # no work at zero frequency
end
