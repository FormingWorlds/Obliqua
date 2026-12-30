const TIER = :integration

# Heating of whole runs (run_tides) after the stacking of segments (src/segments.jl): every solid / fluid model pair,
# and an interp mush between two 0D layers. The stacking of given segment results is tested in test_stacking.jl.

using Test
using Obliqua

@testset "Integrated heat of each solid and fluid model" begin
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
                        H, P, _, σ, _ = Obliqua.run_tides(ω, ω, 0.05, 2.21740365e7, 7.1664e22, ρ, ρ, r, η,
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
            H, P, _, _, _ = Obliqua.run_tides(ω, ω, 0.05, 2.21740365e7, 7.1664e22, ρ, ρ, r, η,
                η ./ (ϕ .+ 1e-15), fill(6.5e10, 12), fill(1.8e11, 12), fill(1e11, 12),
                fill(1e10, 12), ϕ, zeros(12), cfg)
            @test P > 0
            @test sum(H .* ρ .* dv) ≈ P rtol=1e-10
            @test H[5] > H[6] && H[8] > H[7]
        end
    end
end
