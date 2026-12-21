using Test
using Obliqua

@testset "Tidal power of a 0D layer" begin
    cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
    ob = cfg["orbit"]["obliqua"]
    ob["cap_LN"] = true
    ob["m"] = [0, 2]
    ob["s_min"], ob["s_max"] = 0, 5
    r = collect(range(3.48e6, 6.371e6, length=13))
    dv = (4π / 3) .* diff(r .^ 3)
    ρ = collect(range(5100., 3300., length=12))
    ω = 2π / 32665.897569353245
    mktempdir() do dir
        cfg["params"]["out"]["path"] = dir
        for solid in ("solid0d", "none", "solid1d", "solid1d-relax"), fluid in ("fluid0d", "none", "fluid1d")
            ob["module_solid"], ob["module_fluid"] = solid, fluid
            for ns in (12, 0, 6)
                @testset "$solid, $fluid, $ns solid layers" begin
                    liquid = (1:12) .> ns
                    ϕ = Float64.(liquid)
                    η = ifelse.(liquid, 0.1, 1e17)
                    μ = ifelse.(liquid, 1e6, 6.5e10)
                    perm = ifelse.(liquid, 1e-8, 0.)
                    for enforce in (true, false)
                        !enforce && (startswith(solid, "solid1d") || fluid == "fluid1d") && continue
                        ob["enforce_ec"] = enforce
                        H, P, _, σ, _ = Obliqua.run_tides(ω, ω, 0.05, 2.21740365e7, 7.1664e22, ρ, r, η,
                            η ./ (ϕ .+ 1e-15), μ, fill(1.8e11, 12), fill(1e11, 12), fill(1e10, 12), ϕ, perm, cfg)
                        @test minimum(σ) < 0 < maximum(σ) && any(iszero, σ)
                        q = H .* ρ
                        @test isfinite(P) && P >= 0
                        @test sum(q .* dv) ≈ P rtol=1e-10
                        for (model, cells) in ((solid, 1:ns), (fluid, ns+1:12))
                            isempty(cells) && continue
                            if model == "none"
                                @test all(iszero, q[cells])
                            elseif endswith(model, "0d")
                                @test all(>(0), q[cells])
                                @test q[cells] ≈ fill(q[first(cells)], length(cells)) rtol=1e-12
                                @test !isapprox(H[first(cells)], H[last(cells)], rtol=1e-4)
                            end
                        end
                    end
                end
            end
        end
    end
end

@testset "Heat at the edges of an interpolated mush" begin
    r = [3.0e6, 3.5e6, 4.5e6, 6.0e6]
    dv = (4π / 3) .* diff(r .^ 3)
    σ = 1e-5
    R = r[end]
    q, k, _ = Obliqua.run_interp(0., r, R, 0., 0.)
    @test all(iszero, q) && iszero(k)

    # The upper tail alone exceeds the degree 2 cap of 3 on |Im k|.
    out = (heat0d = true, prf = [0. 0. 1.], kT = zeros(ComplexF64, 1, 2), kL = zeros(ComplexF64, 1, 2))
    s = (iseg = 2, i_start = 3)
    c = (cap_LN = true, t_width = 0.2, b_width = 0.2)
    Obliqua.interp_upper!(out, s, 1, σ, 2, [(1, 2), (3, 3)], (;r), (;R, dv), c)
    @test imag(out.kT[1, 1]) ≈ -3
    @test sum(out.prf[1, 1:2] .* dv[1:2]) ≈ 15R * σ / (8π * Obliqua.G) rtol=1e-12
    @test 0 < out.prf[1, 1] < out.prf[1, 2] < out.prf[1, 3]
end

@testset "Integrated power after forcing" begin
    check(bulk, profile, enforce) = Obliqua.check_tidal_power(bulk, profile, enforce, [profile], [1.])
    @test isnothing(Obliqua.check_tidal_power(4., 4., true, [-1e-10, 4 + 3e-10], [3., 1.]))
    @test_throws DomainError Obliqua.check_tidal_power(0., 0., false, [-1e-30, 1e-30], [1., 1.])
    @test isnothing(check(0., 0., true))
    @test isnothing(check(1., 1 + 9e-11, true))
    @test isnothing(check(1., 2., false))
    @test_throws DomainError check(1., 1 + 2e-10, true)
    @test_throws DomainError check(0., 1e-30, true)
    for invalid in (-1., Inf, NaN)
        @test_throws DomainError check(invalid, 1., false)
        @test_throws DomainError check(1., invalid, false)
    end
end

@testset "Interpolated mush between two 0D layers" begin
    cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
    ob = cfg["orbit"]["obliqua"]
    ob["cap_LN"] = true
    ob["module_solid"], ob["module_fluid"] = "solid0d", "fluid0d"
    ob["n"], ob["m"] = [2, 3], [0, 1, 2]
    ob["s_min"], ob["s_max"] = 0, 5
    r = collect(range(3.48e6, 6.371e6, length=13))
    dv = (4π / 3) .* diff(r .^ 3)
    ρ = fill(4500., 12)
    ϕ = repeat([0., 0.3, 1.], inner=4)
    η = repeat([1e17, 1e9, 0.1], inner=4)
    ω = 2π / 32665.897569353245
    mktempdir() do dir
        cfg["params"]["out"]["path"] = dir
        for enforce in (false, true)
            ob["enforce_ec"] = enforce
            H, P, _, _, _ = Obliqua.run_tides(ω, ω, 0.05, 2.21740365e7, 7.1664e22, ρ, r, η,
                η ./ (ϕ .+ 1e-15), fill(6.5e10, 12), fill(1.8e11, 12), fill(1e11, 12),
                fill(1e10, 12), ϕ, zeros(12), cfg)
            @test P > 0
            @test sum(H .* ρ .* dv) ≈ P rtol=1e-10
            @test H[5] > H[6] && H[8] > H[7]
        end
    end
end
