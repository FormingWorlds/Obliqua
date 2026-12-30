const TIER = :unit

using Test
using LinearAlgebra
using StaticArrays
using AssociatedLegendrePolynomials
using Obliqua
using Obliqua.solid1d
using Obliqua.constants: prec, precc

@testset "solid1d Module Tests" begin

    @testset "1. Layer Grid Discretization (expand_layers)" begin
        r_primary = [1000.0, 2000.0, 5000.0] # 3 primary boundaries (2 layers)
        nr = 10                             # 10 secondary intervals per layer
        
        rs = solid1d.expand_layers(r_primary; nr=nr)
        
        @test size(rs) == (11, 2)
        @test rs[1, 1] == 1000.0
        @test rs[end, 1] == 2000.0
        @test rs[1, 2] == 2000.0
        @test rs[end, 2] == 5000.0
        @test all(diff(rs[:, 1]) .> 0)
    end

    @testset "2. Gravity Profiles Calculations (get_g)" begin
        r_grid = [1000.0 2000.0; 1500.0 3500.0; 2000.0 5000.0] # Size (3, 2)
        ρ = [3000.0, 4500.0]
        m_core = 1e18
        
        g = solid1d.get_g(r_grid, ρ, m_core)
        
        @test size(g) == size(r_grid)
        @test all(g[2:end, :] .> 0.0) # Gravity must be positive outside the origin boundary
        @test g[1, 2] == g[end, 1]    # Internal boundary continuity verification
    end

    @testset "5. Precision Casts (convert_params_to_prec)" begin
        r = rand(Float64, 4, 2)
        ρ = rand(Float64, 2)
        g = rand(Float64, 4, 2)
        μ = rand(Float64, 2)
        κs = rand(Float64, 2)
        
        r_p, ρ_p, g_p, μ_p, κs_p = solid1d.convert_params_to_prec(r, ρ, g, μ, κs)
        
        @test eltype(r_p) == prec
        @test eltype(ρ_p) == prec
        @test eltype(g_p) == prec
        @test eltype(μ_p) == precc
        @test eltype(κs_p) == precc
    end

    @testset "6. RK4 Integrator Matrices (get_B & get_B_product!)" begin
        ω = 1e-4
        r1, r2 = 1000.0, 1050.0
        g1, g2 = 1.5, 1.6
        ρ = 3000.0
        μ = complex(1e10, 1e8)
        K = complex(5e10, 1e8)
        n = 2
        
        # Test individual step matrix generation
        B = solid1d.get_B(ω, r1, r2, g1, g2, ρ, μ, K, n)
        @test size(B) == (6, 6)
        @test eltype(B) == precc
        
        # Test layer product propagation
        r_arr = [1000.0, 1050.0, 1100.0]
        g_arr = [1.5, 1.55, 1.6]
        # Create views mock matching the execution context
        r_view = view(reshape(r_arr, 3, 1), :, 1)
        g_view = view(reshape(g_arr, 3, 1), :, 1)
        
        Bprod2 = zeros(precc, 6, 6, 2)
        solid1d.get_B_product!(Bprod2, ω, r_view, ρ, g_view, μ, K, n)
        
        @test all(Bprod2 .!= 0.0)
    end

    @testset "7. Global System Propagators (compute_M & compute_y)" begin
        ω = 1e-4
        r = [1000.0 2000.0; 1500.0 3500.0; 2000.0 5000.0]
        ρ = [3000.0, 4000.0]
        g = [1.0 2.0; 1.5 3.0; 2.0 4.0]
        μ = [complex(1e10), complex(2e10)]
        K = [complex(5e10), complex(6e10)]
        n = 2
        ρ_core, μ_core, κ_core = 7000.0, complex(0.0), complex(1e11)
        
        M, y1_4 = solid1d.compute_M(ω, r, ρ, g, μ, K, n, ρ_core, μ_core, κ_core, ones(prec, 3); core="liquid")
        
        @test size(M) == (3, 3)
        @test size(y1_4) == (6, 3, 2, 2)
        
        I6 = Matrix{prec}(I, 6, 6)

        # Test linear system resolution for structural displacements
        y = solid1d.compute_y(r, g, M, y1_4, n, I6, ones(prec, 7); load=false)
        @test size(y) == (6, 2, 2)
        @test eltype(y) == ComplexF64
    end

    @testset "8. Heating of each layer" begin
        # one layer of 2 sublayers and one of 1, against the strain on a fine angular grid
        r = [1000.0 2000.0; 1500.0 3500.0; 2000.0 5000.0]
        μ = [complex(1e10, 1e8), complex(2e10, 3e8)]
        κ = [complex(5e10, 2e8), complex(6e10, 1e8)]
        y = [(0.3i + 0.2im * j + k) * (i > 2 ? 1e6 : 1.0) for i in 1:6, k in 1:2, j in 1:2]
        ω = 1e-4
        grid = solid1d.common.define_spherical_grid(1.0, 2, 2)
        quad(F) = sum(sin.(grid.clats) .* F) * deg2rad(1.0)^2
        ϵ = zeros(ComplexF64, length(grid.clats), length(grid.lons), 6)
        function density(k, j)          # angular integrals at the outer face of sublayer k
            solid1d.common.compute_strain_ten!(ϵ, y[:, k, j], 2, r[k+1, j], 0.0, 0.0, μ[j], κ[j], grid)
            tr = abs2.(sum(ϵ[:, :, 1:3], dims=3))
            shear = sum(abs2.(ϵ[:, :, 1:3]), dims=3) .+ 2sum(abs2.(ϵ[:, :, 4:6]), dims=3) .- tr ./ 3
            return quad(ω * imag(μ[j]) .* shear), quad(ω / 2 * imag(κ[j]) .* tr)
        end
        Eμ, Eκ = solid1d.get_heating_profile(y, r, μ, κ, 2, ω)
        for (c, E) in enumerate((Eμ, Eκ)), j in 1:2
            q1, q2 = density(1, j)[c], density(2, j)[c]
            v1, v2 = 4π / 3 .* diff(r[:, j].^3)
            @test E[j] ≈ (q1 * v1 + (q1 + q2) / 2 * v2) / (v1 + v2) / 4π rtol=1e-3
        end
    end
end
