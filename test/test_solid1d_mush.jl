const TIER = :unit

using Test
using LinearAlgebra
using StaticArrays
using DoubleFloats
using Obliqua
using Obliqua.solid1d_mush
using Obliqua.constants


@testset "solid1d_mush Module Tests" begin

    # -------------------------------------------------------------------------
    # Test 1: expand_layers
    # -------------------------------------------------------------------------
    @testset "expand_layers" begin
        r_primary = [0.0, 10.0, 30.0]
        nr = 4
        rs = solid1d_mush.expand_layers(r_primary; nr=nr)
        
        # Expecting a 2D matrix: (nr+1) rows by (length(r)-1) columns
        @test size(rs) == (5, 2)
        @test rs[1, 1] == 0.0
        @test rs[end, 1] == 10.0
        @test rs[1, 2] == 10.0
        @test rs[end, 2] == 30.0
        @test rs[3, 1] ≈ 5.0 # Midpoint of the first layer discretization
    end

    # -------------------------------------------------------------------------
    # Test 2: get_g
    # -------------------------------------------------------------------------
    @testset "get_g" begin
        r = [0.0 10.0; 5.0 20.0; 10.0 30.0]
        ρ = [1000.0, 3000.0]
        m_core = 1e20
        
        g = solid1d_mush.get_g(r, ρ, m_core)
        
        @test size(g) == size(r)
        # Verify cross-boundary copy condition: g[1, 2:end] == g[end, 1:end-1]
        @test g[1, 2] == g[end, 1]
        @test all(g[2:end, :] .>= 0.0) # Gravity magnitudes should be non-negative
    end

    # -------------------------------------------------------------------------
    # Test 5: convert_params_to_prec
    # -------------------------------------------------------------------------
    @testset "convert_params_to_prec" begin
        # Dummy Float64 inputs
        r = zeros(2, 2); ρ = zeros(2); g = zeros(2, 2); μ = zeros(2)
        κs = zeros(2); ω = 1.0; ρl = zeros(2); κl = zeros(2)
        κd = zeros(2); α = zeros(2); ηl = zeros(2); ϕ = zeros(2); k = zeros(2)
        
        converted = solid1d_mush.convert_params_to_prec(r, ρ, g, μ, κs, ω, ρl, κl, κd, α, ηl, ϕ, k)
        
        @test eltype(converted[1]) == solid1d_mush.prec  # r
        @test eltype(converted[4]) == solid1d_mush.precc # μ
        @test eltype(converted[5]) == solid1d_mush.precc # κs
        @test typeof(converted[6]) == solid1d_mush.prec  # ω
    end

    # -------------------------------------------------------------------------
    # Test 6: get_B and get_B! (Solid 6x6 & Two-Phase 8x8)
    # -------------------------------------------------------------------------
    @testset "Integrator Matrices (get_B & get_B!)" begin
        ω = 1e-3; r1 = 10.0; r2 = 12.0; g1 = 1.0; g2 = 1.1
        ρ = 3000.0; μ = 1e10 + 0im; K = 2e10 + 0im; n = 2
        
        # 6x6 Solid Integration Matrix
        B6 = solid1d_mush.get_B(ω, r1, r2, g1, g2, ρ, μ, K, n)
        @test size(B6) == (6, 6)
        
        # 8x8 Two-Phase Integration Matrix
        ρₗ = 1000.0; Kl = 2e9; Kd = 1e10+0im; α = 0.5+0im; ηₗ = 1.0; ϕ = 0.1; k = 1e-12
        B8 = solid1d_mush.get_B(ω, r1, r2, g1, g2, ρ, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n)
        @test size(B8) == (8, 8)
    end

    # -------------------------------------------------------------------------
    # Test 7: get_B_product!
    # -------------------------------------------------------------------------
    @testset "get_B_product!" begin
        nr = 4
        Bprod = zeros(precc, 8, 8, nr-1)
        r_sub = view([10.0, 11.0, 12.0, 13.0], :)
        g_sub = view([1.0, 1.1, 1.2, 1.3], :)
        
        ω = 1e-3; ρ = 3000.0; μ = 1e10+0im; K = 2e10+0im
        ρₗ = 1000.0; Kl = 2e9; Kd = 1e10+0im; α = 0.5+0im; ηₗ = 1.0; ϕ = 0.1; k = 1e-12; n = 2
        
        solid1d_mush.get_B_product!(Bprod, ω, r_sub, ρ, g_sub, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n)
        @test !all(Bprod .== 0.0) # Matrix shouldn't remain entirely zeros
    end

    # -------------------------------------------------------------------------
    # Test 8: compute_M and compute_y
    # -------------------------------------------------------------------------
    @testset "Interior Boundary Matrix & Solutions Solver" begin
        r = [0.1 10.0; 5.0 20.0; 10.0 30.0]
        g = [0.01 1.0; 0.5 1.5; 1.0 2.0]
        ρ = [3000.0, 3200.0]; μ = [1e10+0im, 1.2e10+0im]; K = [2e10+0im, 2.5e10+0im]
        ρₗ = [1000.0, 1000.0]; Kl = [2e9, 2e9]; Kd = [1e10+0im, 1.1e10+0im]
        α = [0.5+0im, 0.6+0im]; ηₗ = [1.0, 1.0]; ϕ = [0.0, 0.1]; k = [1e-12, 1e-12]
        ω = 1e-3; n = 2; ρ_core = 5000.0; μ_core = complex(0.0); κ_core = complex(1e11)
        
        M_mat, y1_4 = solid1d_mush.compute_M(ω, r, ρ, g, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n, ρ_core, μ_core, κ_core, ones(prec, 3); core="liquid")
        
        @test size(M_mat) == (4, 4)
        @test size(y1_4) == (8, 4, size(r, 1)-1, size(r, 2))
        
        I8 = Matrix{prec}(I, 8, 8)

        # Test full solution vector calculation
        y_sol = solid1d_mush.compute_y(r, g, M_mat, y1_4, n, I8, ones(prec, 7); load=false)
        @test size(y_sol) == (8, size(r, 1)-1, size(r, 2))
    end

    # -------------------------------------------------------------------------
    # Test 8b: compute_M with a porous bottom layer (porous_layer[1] == true)
    # -------------------------------------------------------------------------
    # Regression test for the core-basis-radius fix: get_Ic must be evaluated
    # at the core-mantle boundary itself (rs[1,1]), not the top of the bottom
    # sublayer (rs[end,1]). Test 8 above only exercises the `else` branch of
    # `if porous_layer[1]`; a porous bottom layer takes the `if` branch, which
    # calls get_Ic with the full 8-component core basis instead.
    @testset "Interior Boundary Matrix with porous core-adjacent layer" begin
        r = [0.1 10.0; 5.0 20.0; 10.0 30.0]
        g = [0.01 1.0; 0.5 1.5; 1.0 2.0]
        ρ = [3000.0, 3200.0]; μ = [1e10+0im, 1.2e10+0im]; K = [2e10+0im, 2.5e10+0im]
        ρₗ = [1000.0, 1000.0]; Kl = [2e9, 2e9]; Kd = [1e10+0im, 1.1e10+0im]
        α = [0.5+0im, 0.6+0im]; ηₗ = [1.0, 1.0]
        ϕ = [0.1, 0.0]  # porous_layer = [true, false]: bottom (core-adjacent) layer is porous
        k = [1e-12, 1e-12]
        ω = 1e-3; n = 2; ρ_core = 5000.0; μ_core = complex(0.0); κ_core = complex(1e11)

        M_mat, y1_4 = solid1d_mush.compute_M(ω, r, ρ, g, μ, K, ρₗ, Kl, Kd, α, ηₗ, ϕ, k, n, ρ_core, μ_core, κ_core, ones(prec, 3); core="liquid")

        @test size(M_mat) == (4, 4)
        @test size(y1_4) == (8, 4, size(r, 1)-1, size(r, 2))
        # The core basis must actually be finite/nonzero once evaluated at the CMB.
        @test !all(iszero, y1_4[:, :, 1, 1])
    end

    # -------------------------------------------------------------------------
    # Test 9: Heating of each layer
    # -------------------------------------------------------------------------
    @testset "Heating of each layer" begin
        # a layer without melt below a porous one, 1 sublayer each, against the strain and melt flux on a fine angular grid
        r = [1000.0 2000.0; 2000.0 5000.0]; g = [1.0 2.0; 2.0 4.0]
        μ = [complex(1e10, 1e8), complex(2e10, 3e8)]; Ks = [complex(9e10), complex(8e10)]
        Kd = [complex(9e10, 2e8), complex(6e10, 1e8)]; α = [complex(0.0), 1 - Kd[2] / Ks[2]]
        ρl, ηl, ϕ, k = [3000.0, 2800.0], [1e2, 1e2], [0.0, 0.2], [0.0, 1e-9]
        y = [(0.3i + 0.2im * j) * (3 <= i <= 7 && i != 5 ? 1e6 : 1.0) for i in 1:8, _ in 1:1, j in 1:2]
        y[7:8, 1, 1] .= 0
        y[5, 1, 2] *= 1e3; y[8, 1, 2] *= 1e-5        # potential, pressure and radial melt flux all count in the heat
        ω = 1e-4
        grid = solid1d_mush.common.define_spherical_grid(1.0, 2, 2)
        quad(F) = sum(sin.(grid.clats) .* F) * deg2rad(1.0)^2 / 4π
        ϵ = zeros(ComplexF64, length(grid.clats), length(grid.lons), 6)
        heating = solid1d_mush.get_heating_profile(y, r, g, μ, Ks, ω, ρl, Kd, α, ηl, ϕ, k, 2)
        @test heating[3][1] == 0
        for j in 1:2
            yj, rj = y[:, 1, j], r[2, j]
            solid1d_mush.common.compute_strain_ten!(ϵ, yj, 2, rj, 0.0, 0.0, μ[j], Ks[j], ω, 0.0, 0.0, Kd[j], α[j], 0.0, 0.0, 0.0, grid)
            tr = abs2.(sum(ϵ[:, :, 1:3], dims=3))
            shear = sum(abs2.(ϵ[:, :, 1:3]), dims=3) .+ 2sum(abs2.(ϵ[:, :, 4:6]), dims=3) .- tr ./ 3
            @test heating[1][j] ≈ quad(ω * imag(μ[j]) .* shear) rtol=1e-3
            pore = ϕ[j] > 0 ? abs2.(yj[7] / Ks[j] .* grid.Y[1, :, :]) : 0.0
            @test heating[2][j] ≈ quad(ω / 2 * imag(Kd[j]) .* (tr .+ pore)) rtol=1e-3
        end
        # Darcy's law across the radius: iω w = -k/ηl grad(p - ρl Φ + ρl g U_melt), with the radial displacement of the melt
        U_solid, _, _, _, Φ, _, p, W = y[:, 1, 2]
        U_melt = U_solid + W / ϕ[2]
        w9 = -k[2] / (1im * ω * ηl[2]) * (p - ρl[2] * Φ + ρl[2] * g[2, 2] * U_melt) / r[2, 2]
        for n in (2, 4)
            darcy = solid1d_mush.get_heating_profile(y, r, g, μ, Ks, ω, ρl, Kd, α, ηl, ϕ, k, n)[3]
            @test darcy[2] ≈ ω^2 / 2 * ηl[2] / k[2] * (abs2(W) + n * (n + 1) * abs2(w9)) / 4π rtol=1e-12
        end
    end
end
