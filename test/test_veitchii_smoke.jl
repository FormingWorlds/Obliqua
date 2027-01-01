const TIER = :smoke

# Fast checks of Veitchii for the pull-request suite, with test_veitchii_core.jl and test_veitchii_seed.jl (the other
# Veitchii files are in the slow tier, run_tides through Veitchii in test_veitchii_run.jl: its first call compiles for
# about 100 s, near the smoke limit):
#   1. a column without dissipation (elastic, no fluid): the grid adapts to |k| alone, and the response is lossless,
#      passive and within the grid tolerance of a finer grid;
#   2. the sense of the spin: the n = 2 Kelvin mode of a fluid sphere splits by m C Ω = Ω (Ledoux constant C = 1/n),
#      to ω2 + Ω for σ > 0, a pattern moving against the spin as in `build_spectrum` (σ = mΩ - s n_orb), and to
#      ω2 - Ω with the spin reversed. Every other rotating check is invariant under Ω -> -Ω.

using Test
using Obliqua

const FV = Obliqua.Veitchii

@testset "veitchii smoke" begin
    @testset "column without dissipation" begin
        Nl = 10; r = collect(range(3.0e6, 6.0e6, length = Nl + 1))
        p = (r = r, ρ = fill(4000.0, Nl), ρl = fill(4000.0, Nl), η = fill(1e22, Nl), ϕ = zeros(Nl), K = zeros(Nl),
             κl = fill(1e10, Nl), m_core = 4π / 3 * r[1]^3 * 8000.0, ρ_core = 8000.0, R = r[end],
             dv = 4π / 3 .* (r[2:end] .^ 3 .- r[1:end-1] .^ 3))
        elastic(ω) = (μc = fill(5e10 + 0im, Nl), κc = fill(1e11 + 0im, Nl), κdc = fill(1e11 + 0im, Nl), α = zeros(Nl),
                      μ_core = 0.0im, κ_core = 1e11 + 0im, σt = zeros(Nl), σr = zeros(Nl))
        o = (moduli = elastic, visc_l = 1.0, cell_rule = :slaved, grid_tol = 1e-3, grid_edges = false,
             grid_chains = (nothing,), outpath = mktempdir(),
             kw = (dr_min = 3000, dr_max = 30000, core = "liquid", profile = :layers, inertial_terms = true,
                   porosity_thresh = 0.02, slip = :freeslip, pores = :open, visc_fluid = 1e8,
                   fluid_criterion = :viscosity, fluid_class = :auto, buried_class = :off, seed = false,
                   coriolis_off = Symbol[]))
        radii = FV.column_grid(p, o, [1e-5, 1e-4])
        a = FV.forced_response(1e-4, p, o, 2, radii)
        @test a.finite && a.passive && a.closure == 1.0 && all(iszero, a.prf)
        @test abs(imag(a.k)) <= FV.LOSSLESS * abs(a.k)
        fine = sort(vcat(radii, [radii[i] + (radii[i+1] - radii[i]) * f
                                 for i in 1:length(radii)-1 for f in (1:7) ./ 8]))
        b = FV.forced_response(1e-4, p, o, 2, fine)
        @test abs(a.k - b.k) / abs(b.k) < o.grid_tol
    end

    @testset "sense of the spin: Kelvin mode splitting" begin
        # homogeneous inviscid fluid sphere over a small liquid core, drag 2e-3 ω2
        ρ = 5000.0; R = 6.371e6; Nl = 20; α = 0.02
        ω2 = sqrt(4 / 5 * 4π / 3 * Float64(Obliqua.constants.G) * ρ); Ω = 0.05 * ω2; γ = 2e-3 * ω2
        function mimk(x, s)
            σ = x * ω2; K = 1e16
            fs = FV.face_spec(σ, collect(range(α * R, R, length = Nl + 1)), fill(ρ, Nl), fill(1e3, Nl),
                              fill(ComplexF64(1im * σ * 1e3), Nl), fill(ComplexF64(K), Nl), fill(ComplexF64(K), Nl),
                              fill(K, Nl), 1.0, zeros(Nl), zeros(Nl), 4π / 3 * (α * R)^3 * ρ, ρ, 0.0im,
                              ComplexF64(K); σ_R = γ, dr_min = 200000, dr_max = 200001, core = "liquid",
                              porosity_thresh = 1.0, visc_fluid = 1e8, profile = :interpolated,
                              fluid_class = :inviscid)
            ch = s == 0 ? nothing : FV.rotating_chain(2, 2, 8; Ω = s * Ω)
            return -imag(FV.face_solve_column(fs; n = 2, cell_rule = :simpson, chain = ch).k)
        end
        @test mimk(1.0, 0) > 10 * max(mimk(0.95, 0), mimk(1.05, 0))
        @test mimk(1.05, 1) > 10 * mimk(0.95, 1)
        @test mimk(0.95, -1) > 10 * mimk(1.05, -1)
    end
end
