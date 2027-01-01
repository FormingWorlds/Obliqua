const TIER = :smoke

using Test
using LinearAlgebra
using Obliqua

# Tests of the seed sphere (src/veitchii/seed.jl, `face_spec(...; seed = true)`): the column of a core-resolved profile
# starts at its first boundary r0 on the uniform sphere of the first node's material. Checked against
#   1. the homogeneous sphere: the analytic inertial solution at R (elastic and Maxwell), Love's incompressible static
#      sphere, and the Kelvin modes of an inviscid fluid sphere;
#   2. convergence as r0 -> 0 on a smooth stratified sphere ((r0/R)^5 at degree 2), also in rotating chains;
#   3. layered bodies resolved from the seed against the same body started on the analytic core (same mass);
#   4. the equilibrium tide of the seeded profile against an independent Clairaut-Radau integration;
#   5. the toroidal seed row against the toroidal equations, the seed class and mass, and the guards.

const SV = Obliqua.Veitchii
const SVG = Float64(Obliqua.constants.G)
seed_rel(a, b) = abs(a - b) / abs(b)
seed_maxwell(μ, η, ω) = μ * (1im * ω * η) / (μ + 1im * ω * η)
const SEED_R = 6000e3

"""Homogeneous sphere (R 6000 km, ρ 4000 kg m^-3) from r0 in Nl layers; seed on unless `seed = false` (then the
liquid core of `ρc`, mass `mc` and bulk modulus `κc`)."""
function seed_sphere(ω, r0; ρ = 4000.0, μ = 5e10 + 0im, η = 1e30, K = 1e11, Nl = 10, dr = 100e3, seed = true,
                     mc = 1.0, ρc = 1.0, κc = 0.0im, kw...)
    R = SEED_R
    r = r0 < R / Nl ? vcat(r0, collect(range(R / Nl, R, length = Nl))) : collect(range(r0, R, length = Nl + 1))
    return SV.face_spec(ω, r, fill(ρ, Nl), fill(η, Nl), fill(ComplexF64(μ), Nl), fill(ComplexF64(K), Nl),
                        fill(ComplexF64(K), Nl), fill(K, Nl), 1.0, zeros(Nl), zeros(Nl), mc, ρc, 0.0im, κc;
                        merge((dr_min = round(Int, dr), dr_max = round(Int, dr) + 1, profile = :interpolated,
                               porosity_thresh = 1.0, σ_R = 0.0, seed = seed), (; kw...))...)
end

"""k of the homogeneous sphere of `fs`: the analytic core solution `typ` evaluated at R with the surface conditions."""
function seed_exact(fs, typ; n = 2, ω = fs.σ)
    Y8 = [1, 2, 5, 6, 3, 7, 4, 8]; Y6 = [1, 2, 4, 5, 3, 6]
    sc = fs.scales; mt = fs.mat[end]; R = fs.grid.r[end]
    liq = typ in ("liquid", "inertial-liquid")
    Ic = SV.common.get_Ic(ω / sc.ω0, R / sc.R0, mt.ρ / sc.ρ0, mt.g / sc.g0, (liq ? 0.0im : mt.μ) / sc.μ0,
                          mt.Ks / sc.μ0, typ, n; G0 = sc.G0, Y = Y6)
    std_of = [findfirst(==(s), Y8) for s in 1:8]
    Yp = [sc.Sd[std_of[s]] for s in (1, 2, 3, 5, 6, 7)] .* Ic
    rows = liq ? [4, 6] : [4, 5, 6]; cols = liq ? [1, typ == "liquid" ? 3 : 2] : [1, 2, 3]
    rhs = liq ? ComplexF64[0, (2n + 1) / R] : ComplexF64[0, 0, (2n + 1) / R]
    return sum(Yp[3, cols] .* (Yp[rows, cols] \ rhs)) - 1
end

# smooth sphere: boundaries geometric from 1e-3 R to 0.1 R (factor 10^(1/6)), then uniform; values at the centres
const SEED_RB = vcat([SEED_R * 10.0^(-3 + j / 6) for j in 0:11], collect(range(0.1SEED_R, SEED_R, length = 31))[2:end])

"""Column of the smooth sphere from boundary j; `fluid`: inviscid with drag γ, else an elastic solid."""
function seed_smooth(ω, j; fluid = false, γ = 0.0, dr = 25e3)
    r = SEED_RB[j:end]; Nl = length(r) - 1; x = (0.5 .* (r[1:end-1] .+ r[2:end])) ./ SEED_R
    μ = fluid ? fill(ComplexF64(1im * ω * 1e-2), Nl) : ComplexF64.(1e11 .* (1 .- 0.6 .* x .^ 2))
    K = fluid ? fill(1e12, Nl) : 4e11 .* (1 .- 0.5 .* x .^ 2)
    return SV.face_spec(ω, r, 12000.0 .- 7000.0 .* x .^ 2, fill(fluid ? 1e-2 : 1e30, Nl), μ, ComplexF64.(K),
                        ComplexF64.(K), K, 1.0, zeros(Nl), zeros(Nl), 1.0, 1.0, 0.0im, 0.0im; σ_R = γ,
                        dr_min = round(Int, dr), dr_max = round(Int, dr) + 1, porosity_thresh = 1.0,
                        profile = :interpolated, seed = true, fluid_class = fluid ? :inviscid : :fluid)
end

"""Layered body: inner core (solid or liquid) to 1200 km, liquid outer core (inviscid, no drag) to 3400 km, Maxwell
mantle (drag 1e-5 s^-1), R 6000 km; from a seed at 60 km, or (`start = :core`) on the analytic core of the inner
sphere with its mass."""
function seed_layered(ω, start; inner = :solid, dr = 25e3, mc_scale = 1.0)
    R = SEED_R; rI, rC, r0, Nc, Nm = 1200e3, 3400e3, 0.01SEED_R, 8, 20
    ρi, μi, Ki, ρo, Ko, ρm, μm, Km, ηm = 12500.0, 1.6e11, 1.4e12, 10500.0, 1.1e12, 4500.0, 7e10, 2e11, 1e20
    r = vcat(collect(range(r0, rI, length = Nc + 1)), collect(range(rI, rC, length = Nc + 1))[2:end],
             collect(range(rC, R, length = Nm + 1))[2:end])
    lay = vcat(fill(:i, Nc), fill(:o, Nc), fill(:m, Nm))
    liq(l) = l === :o || (l === :i && inner === :liquid)
    ρ = [l === :m ? ρm : liq(l) ? ρo : ρi for l in lay]
    η = [liq(l) ? 1e-2 : l === :i ? 1e30 : ηm for l in lay]
    μ = [liq(l) ? ComplexF64(1im * ω * 1e-2) : l === :i ? ComplexF64(μi) : seed_maxwell(μm, ηm, ω) for l in lay]
    K = [l === :m ? Km : liq(l) ? Ko : Ki for l in lay]
    γ = [liq(l) ? 0.0 : 1e-5 for l in lay]
    kw = (dr_min = round(Int, dr), dr_max = round(Int, dr) + 1, porosity_thresh = 1.0, profile = :layers,
          buried_class = :inviscid)
    N = length(ρ)
    start === :seed && return SV.face_spec(ω, r, ρ, η, μ, ComplexF64.(K), ComplexF64.(K), K, 1.0, zeros(N), zeros(N),
                                           1.0, 1.0, 0.0im, 0.0im; kw..., σ_R = γ, seed = true)
    s = Nc+1:N; c = inner === :liquid
    ρc = c ? ρo : ρi
    return SV.face_spec(ω, r[Nc+1:end], ρ[s], η[s], μ[s], ComplexF64.(K[s]), ComplexF64.(K[s]), K[s], 1.0,
                        zeros(N - Nc), zeros(N - Nc), mc_scale * 4π / 3 * rI^3 * ρc, ρc,
                        c ? 0.0im : ComplexF64(μi), ComplexF64(c ? Ko : Ki); kw..., σ_R = γ[s],
                        core = c ? "liquid" : "inertial")
end

@testset "veitchii seed sphere" begin

    @testset "homogeneous sphere: analytic solution, Love's static sphere, Kelvin modes" begin
        # elastic sphere at 1e-5 rad/s: the seed is the analytic inertial core, so the column is the full sphere up to
        # the discretisation (measured 5e-11 to 1e-10 at 100 km nodes)
        for r0f in (0.3, 0.01), rule in (:simpson, :slaved)
            fs = seed_sphere(1e-5, r0f * SEED_R)
            @test fs.core == "inertial" && fs.seed
            @test seed_rel(SV.face_solve(fs, 2; cell_rule = rule).k, seed_exact(fs, "inertial")) < 1e-8
        end
        # the seed carries the first node's material and the mass of its density; the column, the full sphere's mass
        fs = seed_sphere(1e-5, 0.3SEED_R)
        @test fs.ρ_core == 4000.0 && fs.μ_core == 5e10 && fs.κ_core == 1e11
        @test seed_rel(fs.material.p.m_core, 4π / 3 * (0.3SEED_R)^3 * 4000) < 1e-14
        @test seed_rel(fs.M_tot, 4π / 3 * SEED_R^3 * 4000) < 1e-12
        # guard: the same column on a liquid core of the same mass and density misses the shear of the inner 30 %
        fl = seed_sphere(1e-5, 0.3SEED_R; seed = false, mc = fs.material.p.m_core, ρc = 4000.0, κc = 1e11 + 0im)
        @test fl.core == "liquid" && !fl.seed && seed_rel(fl.M_tot, fs.M_tot) < 1e-12
        @test seed_rel(SV.face_solve(fl, 2; cell_rule = :slaved).k, seed_exact(fs, "inertial")) > 1e-3
        # an extreme seed radius, r0 / R = 1e-6, at degree 2
        fx = seed_sphere(1e-5, 6.0)
        @test seed_rel(SV.face_solve(fx, 2; cell_rule = :slaved).k, seed_exact(fx, "inertial")) < 1e-8

        # static and nearly incompressible: k2 = (3/2) / (1 + 19 μ / (2 ρ g R)) (Love 1911); measured 2.9e-6 and 2.3e-6
        # at K = 5e14 (the compressibility left); compressible (K = 1e11, Poisson ratio 0.29) it is not the formula
        love(μ) = 1.5 / (1 + 19μ / (2 * 4000.0 * (4π / 3 * SVG * 4000.0 * SEED_R) * SEED_R))
        static_k(μ, K) = SV.face_solve(seed_sphere(1e-5, 60e3; μ = μ, K = K, inertial_terms = false), 2;
                                       cell_rule = :simpson).k
        for μ in (5e9, 5e10)
            k = static_k(μ, 5e14)
            @test seed_rel(k, love(μ)) < 1e-5 && abs(imag(k)) < 1e-12
        end
        @test seed_rel(static_k(5e10, 1e11), love(5e10)) > 1e-3

        # Maxwell sphere: k exact, and the energy closes with the seed's own heating (measured 2.6e-8 at r0 = 0.01 R and
        # 1.3e-8 at 0.3 R; without the seed's heating it falls short by its share, 3.5e-6 and 8.6e-2)
        for r0f in (0.01, 0.3)
            fs = seed_sphere(1e-5, r0f * SEED_R; μ = seed_maxwell(5e10, 1e17, 1e-5))
            c = SV.face_solve_column(fs; n = 2, cell_rule = :simpson)
            @test seed_rel(c.k, seed_exact(fs, "inertial")) < 1e-8 && imag(c.k) < 0
            @test abs(1 - c.closure) < 1e-6
        end

        # inviscid fluid sphere (nearly incompressible): Kelvin modes k_n = 3 / (2(n-1)) / (1 - x^2), x = σ / ω_n;
        # the liquid seed is the inertial liquid core (measured to 1e-14)
        g = 4π / 3 * SVG * 4000.0 * SEED_R
        for (n, x) in ((2, 0.5), (2, 1.3), (3, 0.5))
            ωn = sqrt(2n * (n - 1) / (2n + 1) * g / SEED_R)
            fs = seed_sphere(x * ωn, 0.01SEED_R; η = 1e3, μ = 1im * x * ωn * 1e3, K = 1e16, dr = 200e3,
                             fluid_class = :inviscid)
            @test fs.core == "liquid" && all(==(:inviscid), fs.grid.types)
            @test seed_rel(SV.face_solve_column(fs; n = n, cell_rule = :simpson).k, 3 / (2(n - 1)) / (1 - x^2)) < 1e-10
        end
    end

    @testset "r0 -> 0 on a smooth sphere: (r0/R)^5 at degree 2, also in rotating chains" begin
        # j = 1, 7, 9: r0 / R = 1e-3, 1e-2, 2.15e-2; the change from 1e-2 to 2.15e-2 is 10^(5/3) = 46 times the change
        # from 1e-3 to 1e-2 if the error is the seed's (r0/R)^5 (measured 46.2 to 46.5)
        Ωf = 0.2 * sqrt(4π / 3 * SVG * 9000.0)
        cases = ((1e-5, false, nothing), (3Ωf, true, SV.rotating_chain(2, 2, 8; Ω = Ωf)))
        for (σ, fluid, ch) in cases
            k = [SV.face_solve_column(seed_smooth(σ, j; fluid = fluid, γ = fluid ? 1e-2Ωf : 0.0); n = 2,
                                      cell_rule = :simpson, chain = ch).k for j in (1, 7, 9)]
            d7, d9 = seed_rel(k[2], k[1]), seed_rel(k[3], k[1])
            @test d7 < 1e-9
            @test 30 < d9 / d7 < 65
        end
        @test seed_smooth(1e-5, 7).core == "inertial" && seed_smooth(1e-5, 7; fluid = true).core == "liquid"
    end

    @testset "layered body: resolved from the seed against the analytic core start" begin
        for inner in (:solid, :liquid)
            a, b = seed_layered(1e-5, :seed; inner = inner), seed_layered(1e-5, :core; inner = inner)
            @test a.core == (inner === :solid ? "inertial" : "liquid") && b.core == a.core
            @test seed_rel(a.M_tot, b.M_tot) < 1e-12
            # no rotation: the same body (measured 5e-13)
            @test seed_rel(SV.face_solve_column(a; n = 2, cell_rule = :slaved).k,
                           SV.face_solve_column(b; n = 2, cell_rule = :slaved).k) < 1e-10
        end
        # rotating: a rigid inner core hardly feels the Coriolis force (1.3e-10); the resolved liquid outer core does,
        # which the analytic core omits (2e-5 at 50, 25, 12.5 km nodes), and agrees again without spin (8e-12)
        ks(inner, Ω) = [SV.face_solve_column(seed_layered(1e-5, s; inner = inner); n = 2, cell_rule = :slaved,
                                             chain = SV.rotating_chain(2, 2, 8; Ω = Ω)).k for s in (:seed, :core)]
        @test seed_rel(ks(:solid, 7.27e-5)...) < 1e-8
        @test seed_rel(ks(:liquid, 1e-9)...) < 1e-9
        @test seed_rel(ks(:liquid, 7.27e-5)...) > 1e-6
    end

    @testset "equilibrium tide of the seeded profile" begin
        # reference: Clairaut-Radau, r η' = n(n+1) - 6 (ρ/ρ̄)(η + 1) - η(η - 1), η = n - 2 at the centre,
        # k = (n + 1 - η_R) / (n + η_R), on the same piecewise-constant density, integrated with scipy DOP853 (rtol 1e-13)
        for (inner, kref) in ((:liquid, 1.05100997225666), (:solid, 1.04402766248873))
            ps = seed_layered(1e-6, :seed; inner = inner).material.p
            k16 = SV.equilibrium_k(ps, 1.0, 2; seed = true, sub = 16)
            @test abs(k16 - kref) < 1e-10
            # the analytic core start on the same body (RK4 at 4 steps per knot interval: measured 4e-11 apart)
            pc = seed_layered(1e-6, :core; inner = inner)
            @test abs(SV.equilibrium_k(ps, 1.0, 2; seed = true) - SV.equilibrium_k(pc.material.p, pc.ρ_core, 2)) < 1e-9
            # guard: half the mass in the core moves k by far more than the tolerance
            pw = seed_layered(1e-6, :core; inner = inner, mc_scale = 0.5)
            @test abs(SV.equilibrium_k(pw.material.p, pw.ρ_core, 2; sub = 16) - kref) > 1e-4
        end
        # smooth profile (linear between centres) from r0 = 1e-2 R: the same integration gives 1.14488763161646
        p = seed_smooth(1e-6, 7).material.p
        @test abs(SV.equilibrium_k(p, 1.0, 2; seed = true, sub = 16) - 1.14488763161646) < 1e-10
        # homogeneous seeded sphere: 3/2 and 3/4, fourth order in the steps (h = 75 km at 4 steps: 7e-7)
        ph = seed_sphere(1e-6, 60e3).material.p
        for n in (2, 3)
            e4 = SV.equilibrium_k(ph, 1.0, n; seed = true) - 3 / (2(n - 1))
            e16 = SV.equilibrium_k(ph, 1.0, n; seed = true, sub = 16) - 3 / (2(n - 1))
            @test abs(e16) < 1e-8 && 100 < e4 / e16 < 400
        end
        # the static response relaxes to the equilibrium tide on a seed whatever `core` says, without it only on a
        # liquid core
        fluid = (μc = zeros(ComplexF64, 3),)
        @test SV.relaxes_static((kw = (core = "inertial", seed = true), moduli = ω -> fluid))
        @test !SV.relaxes_static((kw = (core = "inertial", seed = false), moduli = ω -> fluid))
        @test SV.relaxes_static((kw = (core = "liquid",), moduli = ω -> fluid))
        @test !SV.relaxes_static((kw = (seed = true,), moduli = ω -> (μc = ComplexF64[0, 1e9, 0],)))
    end

    @testset "toroidal seed row, seed class, guards" begin
        # toroidal regular solution in a uniform sphere: T / W from the seed row at r0, carried to 2 r0 by the
        # toroidal equations dW/dr = W/r + T/μ, dT/dr = ((l-1)(l+2) μ / r^2 - ρ σ (σ - i σ_R)) W - 3T/r (RK4, 4000
        # steps), equals the row's formula at 2 r0; |x| = 0.6 -> 1.2 crosses from the continued fraction to the scaled
        # Bessel functions; a lossy modulus makes x complex
        r0, σ, ρ = 100e3, 1e-3, 4000.0
        μs = ρ * σ^2 * r0^2 / 0.36                    # x(r0) = 0.6 at μ = μs
        for μx in (μs + 0im, μs * (1 + 0.5im)), l in (2, 5)
            f0 = seed_sphere(σ, r0; μ = μx, K = 4μs)
            f1 = seed_sphere(σ, 2r0; μ = μx, K = 4μs)
            ratio(f) = (row = SV.seed_toroidal_row(f, l); -row[1] * f.scales.Sd[4] / f.scales.Sd[2])
            mt = f0.mat[1]; kk = ρ * σ * (σ - 1im * mt.σR) / mt.μ
            F(r, y) = (y[1] / r + y[2] / mt.μ, ((l - 1) * (l + 2) * mt.μ / r^2 - mt.μ * kk) * y[1] - 3y[2] / r)
            y = (1.0 + 0im, ratio(f0)); N = 4000; h = r0 / N
            for i in 0:N-1
                r = r0 + i * h
                k1 = F(r, y); k2 = F(r + h / 2, y .+ h / 2 .* k1); k3 = F(r + h / 2, y .+ h / 2 .* k2)
                k4 = F(r + h, y .+ h .* k3)
                y = y .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
            end
            @test seed_rel(y[2] / y[1], ratio(f1)) < 1e-9
            # away from the static limit μ (l - 1) / r0 by about x^2 / ((2l + 3)(l - 1)): the inertia in the row
            @test seed_rel(ratio(f0), μx * (l - 1) / r0) > 1e-3
        end
        # static limit, and a liquid seed takes no traction
        fsl = seed_sphere(1e-12, 1e5)
        @test seed_rel(-SV.seed_toroidal_row(fsl, 3)[1] * fsl.scales.Sd[4] / fsl.scales.Sd[2], 5e10 * 2 / 1e5) < 1e-12
        @test SV.seed_toroidal_row(seed_sphere(1e-5, 1e5; η = 1e3, μ = 1e-2im, K = 1e12), 3) == ComplexF64[0 1]

        # seed class: liquid under fluid, inviscid or shear-free nodes; inertial solid otherwise (a mush: undrained)
        mt(μ) = SV.MaterialAt(5000.0, 1.0, μ, 1e11, 4e10, 0.6, 2e10, 0.1, 1e-12, 3000.0, 1.0, 0.0, 0.0)
        @test SV.seed_core(mt(3e10 + 0im), :fluid) == ("liquid", 5000.0, 0.0im, 1e11 + 0im)
        @test SV.seed_core(mt(3e10 + 0im), :inviscid)[1] == "liquid" && SV.seed_core(mt(0.0im), :solid)[1] == "liquid"
        @test SV.seed_core(mt(3e10 + 0im), :solid) == ("inertial", 5000.0, 3e10 + 0im, 1e11 + 0im)
        cm = SV.seed_core(mt(3e10 + 0im), :mush)
        @test cm[1] == "inertial" && cm[4] ≈ SV.gassmann(4e10, 1e11, 2e10, 0.1) && 4e10 < real(cm[4]) < 1e11

        # guards: a seed needs r0 > 0; the regular solutions at r0 must stay in the Float64 range
        Nl = 3; r = [0.0, 1e6, 2e6, 3e6]
        @test_throws ArgumentError SV.face_spec(1e-5, r, fill(4000.0, Nl), fill(1e30, Nl), fill(5e10 + 0im, Nl),
                                                fill(1e11 + 0im, Nl), fill(1e11 + 0im, Nl), fill(1e11, Nl), 1.0,
                                                zeros(Nl), zeros(Nl), 1.0, 1.0, 0.0im, 0.0im; seed = true)
        fx = seed_sphere(1e-5, 6.0)                   # r0 / R = 1e-6
        @test SV.seed_check(fx, 40) === nothing
        @test_throws ArgumentError SV.seed_check(fx, 60)
        @test_throws ArgumentError SV.face_solve(fx, 60; cell_rule = :slaved)

        # without the keyword: no seed, the same column as `seed = false`
        f0 = seed_sphere(1e-5, 0.3SEED_R; seed = false, mc = 4π / 3 * (0.3SEED_R)^3 * 4000, ρc = 4000.0)
        fd = SV.face_spec(f0.σ, collect(range(0.3SEED_R, SEED_R, length = 11)), fill(4000.0, 10), fill(1e30, 10),
                          fill(5e10 + 0im, 10), fill(1e11 + 0im, 10), fill(1e11 + 0im, 10), fill(1e11, 10), 1.0,
                          zeros(10), zeros(10), 4π / 3 * (0.3SEED_R)^3 * 4000, 4000.0, 0.0im, 0.0im; dr_min = 100000,
                          dr_max = 100001, profile = :interpolated, porosity_thresh = 1.0, σ_R = 0.0)
        @test !fd.seed && !SV.seeded(fd) && !SV.seeded((core = "liquid",))
        @test SV.face_solve(fd, 2; cell_rule = :slaved).k === SV.face_solve(f0, 2; cell_rule = :slaved).k
    end
end
