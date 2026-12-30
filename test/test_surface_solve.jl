const TIER = :integration

using Test
using Obliqua
using Obliqua.solid1d_relax.common: get_g

# Surface solve of solid1d-relax and solid1d-mush-relax, and the load Love number that follows from the tide.

@testset "Planet with a soft surface layer against fluid1d-relax" begin
    # The shear and bulk moduli of the top 50 km are small, as in a molten layer at a low forcing frequency. The
    # solver of the whole column has its own surface solve. The layer reacts to a load like a fluid: k' = -1.
    R, r, ρ = 5e6, [3e6, 4.95e6, 5e6], [4.5e3, 3e3]
    ρ_core = 1e4                                                       # [kg/m^3]
    m_core = 4π / 3 * ρ_core * r[1]^3
    g, _ = get_g(r, ρ, m_core)
    core_props = (m_core, ρ_core, 0.0im, complex(5e11))                # mass, density, shear and bulk modulus [Pa]
    η, dr = fill(1e20, 2), (; dr_min=100, dr_max=1000)
    @testset "$soft Pa, ω=$ω, n=$n, porosity $φ" for soft in (1e2, 1e-2, 1e-3), ω in (1e-5, 1e-9), n in (2, 3),
                                                     φ in (0.0, 0.1)
        μ, κ = [1e11, soft * cis(1.2)], [2e11, soft * cis(1.2)]
        biot, por, perm = complex([0, 5φ]), [0, φ], [0, 1e-9φ]
        κd = κ .* (1 .- biot)
        spec = Obliqua.fluid1d_relax.column_spec(ω, r, ρ, ρ, η, μ, κ, κd, biot, fill(1e9, 2), 1.0, por, perm,
                                                 core_props...; dr...)
        ref = Obliqua.fluid1d_relax.solve_column(spec; n).k
        mush = Obliqua.run_solid1d_mush_relax(ω, ρ, ρ, r, g, η, μ, κ, κd, por, biot, perm, R, core_props...;
                                              dr..., n, visc_l=1.0, bulk_l=1e9)
        solid = Obliqua.run_solid1d_relax(ω, ρ, r, g, η, μ, κ, R, core_props...; dr..., n)
        for out in (iszero(φ) ? (mush, solid) : (mush,))
            k, k_load = out[end-1:end]
            @test real(k) ≈ real(ref) rtol=1e-3
            @test imag(k) ≈ imag(ref) rtol=2e-3
            @test k_load ≈ -1 rtol=1e-3
        end
    end
end

@testset "Load Love number against the load solve of solid1d" begin
    # The relaxation solvers take k' = k - h (reciprocity), solid1d solves the planet with a surface load.
    r, ρ, η = [3e6, 4.95e6, 5e6], [4.5e3, 3e3], fill(1e20, 2)
    m_core = 4π / 3 * 1e4 * r[1]^3
    core_props = (m_core, 1e4, 0.0im, complex(5e11))
    g, _ = get_g(r, ρ, m_core)
    @testset "$μ_top Pa, ω=$ω, n=$n" for μ_top in (1e6, 1e10), ω in (1e-9, 1e-4), n in (2, 3)
        μ, κ = [1e11, μ_top * cis(1.2)], complex([2e11, 1e11])
        k, k_load = Obliqua.run_solid1d_relax(ω, ρ, r, g, η, μ, κ, r[end], core_props...;
                                              dr_min=100, dr_max=1000, n)[4:5]
        ref = Obliqua.run_solid1d(ω, ρ, r, η, μ, κ, r[end], core_props...; inertial_terms=true, n)[3]
        @test k_load ≈ ref rtol=1e-3
        @test abs(k_load - k) > 0.5 * abs(k_load)
    end
end
