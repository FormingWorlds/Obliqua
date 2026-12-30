const TIER = :integration

using Test
using Obliqua
using Obliqua.solid1d_relax.common: get_g

# Surface solve of solid1d-relax and solid1d-mush-relax, and the load Love number that follows from the tide.

# Planet of both testsets, SI units: radii r [m], densities ρ [kg/m^3], viscosities η [Pa s], moduli [Pa]
r, ρ, η = [3e6, 4.95e6, 5e6], [4.5e3, 3e3], fill(1e20, 2)
ρ_core = 1e4
m_core = 4π / 3 * ρ_core * r[1]^3
core_props = (m_core, ρ_core, 0.0im, complex(5e11))                    # mass, density, shear and bulk modulus
g, _ = get_g(r, ρ, m_core)
dr = (; dr_min=100, dr_max=1000)                                       # [m]

@testset "Planet with a soft surface layer against fluid1d-relax" begin
    # The shear and bulk moduli of the top 50 km are small, as in a molten layer at a low forcing frequency. The
    # solver of the whole column has its own surface solve. The layer reacts to a load like a fluid: k' = -1.
    R = r[end]
    @testset "$soft Pa, ω=$ω, n=$n, porosity $φ" for soft in (1e2, 1e-2, 1e-3), ω in (1e-5, 1e-9), n in (2, 3),
                                                     φ in (0.0, 0.1)
        μ, κ = [1e11, soft * cis(1.2)], [2e11, soft * cis(1.2)]
        biot, por, perm = complex([0, 5φ]), [0, φ], [0, 1e-9φ]
        κd = κ .* (1 .- biot)
        spec = Obliqua.fluid1d_relax.column_spec(ω, r, ρ, ρ, η, μ, κ, κd, biot, fill(1e9, 2), 1.0, por, perm,
                                                 core_props...; dr...)
        ref = Obliqua.fluid1d_relax.solve_column(spec; n).k
        outs = Any[Obliqua.run_solid1d_mush_relax(ω, ρ, ρ, r, g, η, μ, κ, κd, por, biot, perm, R, core_props...;
                                              dr..., n, visc_l=1.0, bulk_l=1e9)]
        iszero(φ) && push!(outs, Obliqua.run_solid1d_relax(ω, ρ, r, g, η, μ, κ, R, core_props...; dr..., n))
        for out in outs
            k, k_load = out[end-1:end]
            @test real(k) ≈ real(ref) rtol=1e-3
            @test imag(k) ≈ imag(ref) rtol=2e-3
            @test k_load ≈ -1 rtol=1e-3
        end
    end
end

@testset "Load Love number against the load solve of the shooting solvers" begin
    # The relaxation solvers take k' = k - h (reciprocity), the shooting solvers solve the planet with a surface load.
    inertia = (; inertial_terms=true)
    function check(k_load, ref, k)
        @test real(k_load) ≈ real(ref) rtol=2e-3
        @test imag(k_load) ≈ imag(ref) rtol=2e-3
        @test abs(k_load - k) > 0.5 * abs(k_load)
    end
    @testset "$core core, $μ_top Pa, ω=$ω, n=$n" for core in ("liquid", "solid"), μ_top in (1e6, 1e10),
                                                     ω in (1e-9, 1e-4, 1e-3), n in (2, 3)
        props = core == "solid" ? (core_props[1:2]..., 1e11 * cis(0.1), core_props[4]) : core_props
        μ, κ = [1e11 * cis(0.1), μ_top * cis(1.2)], complex([2e11, 1e11])
        k, k_load = Obliqua.run_solid1d_relax(ω, ρ, r, g, η, μ, κ, r[end], props...; dr..., n, core)[4:5]
        check(k_load, Obliqua.run_solid1d(ω, ρ, r, η, μ, κ, r[end], props...; inertia..., n, core)[3], k)
    end
    # The pressure of the melt varies over 1 km or more here; the shooting solver does not converge for 100 m.
    @testset "porous top layer, permeability $perm m^2, ω=$ω, n=$n" for (perm, ω) in ((1e-9, 1e-5), (1e-6, 1e-5),
                                                                                      (1e-6, 1e-3)), n in (2, 3)
        μ, κ, κd = [1e11 * cis(0.1), 1e9 * cis(0.5)], complex([2e11, 1e11]), complex([2e11, 2e10])
        por, biot, k_mush = [0, 0.1], 1 .- κd ./ κ, [0, perm]
        ρ_liq = [4.5e3, 2.7e3]
        k, k_load = Obliqua.run_solid1d_mush_relax(ω, ρ, ρ_liq, r, g, η, μ, κ, κd, por, biot, k_mush, r[end],
                                                   core_props...; dr..., n, visc_l=1.0, bulk_l=1e10)[end-1:end]
        ref = Obliqua.run_solid1d_mush(ω, ρ, ρ_liq, r, η, μ, κ, κd, por, biot, k_mush, r[end], core_props...;
                                       inertia..., n, visc_l=1.0, bulk_l=1e10)[end]
        check(k_load, ref, k)
    end
end
