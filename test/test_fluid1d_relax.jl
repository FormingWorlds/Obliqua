using Test
using LinearAlgebra
using JSON
using Obliqua
using Obliqua.constants

# Tests of the whole-column model (module_fluid = "fluid1d-relax", src/models/fluid1d_relax.jl), against
#   1. the interface table of the paper appendix (number and kind of conditions per face);
#   2. analytic solutions: homogeneous viscoelastic sphere (exact I_C(R) solution, Love's incompressible static k2)
#      with second-order convergence in dr, and a uniform fluid layer on a liquid core against the static
#      (equipotential) fluid k2;
#   3. the interface closure: every face condition holds to round-off in the solved states;
#   4. the energy theorem (heating = tidal work) and passivity (Im k <= 0 for w > 0) on the paper stacks;
#   5. the heating maps against the analytic angular integrals, the fluid classification (fluid_mask), the
#      sub-layer refinement and the fluid moduli;
#   6. run_tides with module_fluid = "fluid1d-relax", the bulk viscosity / melt bulk modulus profiles, and layers
#      below the porosity threshold (melt fraction kept, undrained modulus).

const F1R = Obliqua.fluid1d_relax
const CMN1 = Obliqua.fluid1d_relax.common
const Gc1 = Float64(Obliqua.constants.G)

maxwell1(μ, η, ω) = μ * (1im * ω * η) / (μ + 1im * ω * η)
reldiff1(a, b) = abs(a - b) / abs(b)
# fluid class by the viscosity cutoff (fluid_measure ignores μ for this criterion)
vmask(η; visc_fluid = 1e8) = F1R.fluid_mask(F1R.fluid_measure(η, zeros(ComplexF64, length(η)); visc_fluid = visc_fluid))
# fluid class of every input layer of a layered column (its nodes are all fluid or all not)
layer_fluid(cs) = [any(cs.fluid[cs.lay .== L]) for L in 1:maximum(cs.lay)]

"""Test planet of the paper appendix (R = 6000 km, core 3000 km, uniform dr): layers [(type, km), ...] from the core."""
function column1(layers; ω = 1e-5, dr = 3e3, R = 6000e3, rc = 3000e3, core = "liquid", slip = :noslip, pores = :closed,
                 σR = 1e-4)
    N = round(Int, (R - rc) / dr)
    r_grid = collect(range(rc, R, length = N + 1)); r_c = 0.5 .* (r_grid[1:end-1] .+ r_grid[2:end])
    tops = rc .+ 1e3 .* cumsum(last.(layers))
    types = [first(layers[findfirst(>(x), tops)]) for x in r_c]
    ρ = zeros(N); μ = zeros(ComplexF64, N); κs = zeros(ComplexF64, N); κd = zeros(ComplexF64, N); α = zeros(ComplexF64, N)
    ϕ = zeros(N); k = zeros(N); ηl = fill(1.0, N); κl = fill(1e9, N); σ = zeros(N)
    for i in 1:N
        if types[i] === :solid
            ρ[i] = 4000; μ[i] = maxwell1(5e10, 1e20, ω); κs[i] = κd[i] = 1e11
        elseif types[i] === :mush
            ρ[i] = 3500; μ[i] = maxwell1(1e9, 1e17, ω); κs[i] = 1e11; κd[i] = 5e9; α[i] = 1 - κd[i] / κs[i]
            ϕ[i] = 0.2; k[i] = 1e-8
        else
            ρ[i] = 3000; μ[i] = 10 + 1im * ω * 100; κs[i] = κd[i] = 1e11; σ[i] = σR
        end
    end
    ρ_core = 10000.0
    g, M_tot = CMN1.get_g(r_grid, ρ, 4π / 3 * rc^3 * ρ_core)
    μ_core, κ_core = core in ("liquid", "inertial-liquid") ? (0.1 + 0im, 5e11 + 0im) : (1e11 + 0im, 2e11 + 0im)
    # melt density ρϕ (zero in dry nodes, which have no melt flow): the input of the earlier implementations whose
    # values the tests pin, which cannot be run again with another melt density
    return (σ = Float64(ω), r_grid = r_grid, r_c = r_c, ρ = ρ, g = g, μ = μ, κs = κs, κl = κl, κd = κd, α = α, ηl = ηl,
            ϕ = ϕ, k = k, ρl = ρ .* ϕ, scales = [R, M_tot, Gc1], ρ_core = ρ_core, μ_core = μ_core, κ_core = κ_core,
            core = core, inertial_terms = true, fluid = types .=== :fluid, σR = σ, types = types, slip = slip, pores = pores)
end

"""Uniform column on a core of the same material ("inertial" I_C), or a uniform fluid layer on a liquid core."""
function uniform1(dr; R = 6000e3, rc = 3000e3, ρ = 4000.0, μ = 5e10 + 0im, K = 1e11 + 0im, ω = 1e-5, type = :solid,
                  core = "inertial", ρ_core = ρ, σR = 0.0)
    N = round(Int, (R - rc) / dr)
    r_grid = collect(range(rc, R, length = N + 1)); r_c = 0.5 .* (r_grid[1:end-1] .+ r_grid[2:end])
    ρv = fill(ρ, N)
    g, M_tot = CMN1.get_g(r_grid, ρv, 4π / 3 * rc^3 * ρ_core)
    z = zeros(N)
    μc, κc = core == "liquid" ? (0.1 + 0im, 5e11 + 0im) : (μ, K)
    return (σ = Float64(ω), r_grid = r_grid, r_c = r_c, ρ = ρv, g = g, μ = fill(ComplexF64(μ), N),
            κs = fill(ComplexF64(K), N), κl = fill(1e9, N), κd = fill(ComplexF64(K), N), α = zeros(ComplexF64, N),
            ηl = ones(N), ϕ = z, k = z, ρl = z, scales = [R, M_tot, Gc1], ρ_core = ρ_core, μ_core = μc, κ_core = κc,
            core = core, inertial_terms = true, fluid = fill(type === :fluid, N), σR = fill(σR, N), types = fill(type, N),
            slip = :noslip, pores = :closed)
end

"""Exact k of the homogeneous compressible inertial sphere: y(R) = I_C(R) c with X = Y = 0, Psi = (2n+1)/R."""
function sphere_exact1(cs; n = 2)
    Y8 = [1, 2, 5, 6, 3, 7, 4, 8]; Y6 = [1, 2, 4, 5, 3, 6]
    R0, M0, ω0, ρ0, G0, g0, μ0, S, _ = CMN1.get_scales(cs.scales...; Y = Y8)
    R = cs.r_grid[end]; gR = cs.g[end]
    Ic = CMN1.get_Ic(cs.σ / ω0, R / R0, cs.ρ[end] / ρ0, gR / g0, cs.μ[end] / μ0, cs.κs[end] / μ0, "inertial", n;
                     G0 = G0, Y = Y6)
    Sd = [S[i, i] for i in 1:8]; std_of = [findfirst(==(s), Y8) for s in 1:8]
    Yp = [Sd[std_of[s]] for s in (1, 2, 3, 5, 6, 7)] .* Ic
    c = Yp[4:6, :] \ ComplexF64[0, 0, (2n + 1) / R]
    return sum(Yp[3, :] .* c) - 1
end

"""Static degree-n k of a uniform fluid layer (ρ) on a uniform core (ρc): CMB and surface on the equipotential."""
function fluid_static_k1(rc, R, ρc, ρ; n = 2)
    rj = [rc, R]; drho = [ρc - ρ, ρ]
    M = [4π / 3 * rc^3 * ρc, 4π / 3 * rc^3 * ρc + 4π / 3 * (R^3 - rc^3) * ρ]; g = Gc1 .* M ./ rj .^ 2
    P = [4π * Gc1 * rj[j] * drho[j] / (2n + 1) * (rj[i] <= rj[j] ? (rj[i] / rj[j])^n : (rj[j] / rj[i])^(n + 1))
         for i in 1:2, j in 1:2]
    u = (Diagonal(g) - P) \ ((rj ./ R) .^ n)
    return P[2, :] ⋅ u
end

"""Observed order of convergence between successive grid spacings."""
order1(h, e) = [log(e[i+1] / e[i]) / log(h[i+1] / h[i]) for i in 1:length(h)-1]

stack_layers1(d) = [(Symbol(l[1]), Float64(l[2])) for l in d["layers"]]
cplx1(v) = complex(v[1], v[2])


@testset "fluid1d_relax" begin

    # =========================================================================
    # 1. interface table (tab:interface_conditions)
    # =========================================================================
    @testset "interface conditions" begin
        # number of conditions x = (M- + M+)/2 for every pair of node types
        for lo in (:solid, :mush, :fluid), hi in (:solid, :mush, :fluid)
            lo === hi && continue
            lo === :fluid && hi === :fluid && continue
            up, low = F1R.interface_conditions(lo, hi; slip = :freeslip, pores = :open)
            Mlo, Mhi = length(F1R.node_slots(lo)), length(F1R.node_slots(hi))
            @test length(up) == Mlo ÷ 2
            @test length(low) == Mhi ÷ 2
            @test length(up) + length(low) == (Mlo + Mhi) ÷ 2
        end
        e(s) = (v = zeros(8); v[s] = 1.0; v)
        z8 = zeros(8)
        # mush -> solid, closed pores: R- = 0 in slot 4 of block row n, everything else continuous
        up, low = F1R.interface_conditions(:mush, :solid)
        @test up[4] == (e(8), z8)
        @test all(up[i] == (e(s), e(s)) for (i, s) in enumerate((1, 2, 3)))
        @test all(low[i] == (e(s), e(s)) for (i, s) in enumerate((5, 6, 7)))
        # solid -> fluid, free slip: Y- = 0 in the V row, Y+ = 0 in the Y row
        up, low = F1R.interface_conditions(:solid, :fluid; slip = :freeslip)
        @test up[2] == (e(6), z8)
        @test low[2] == (z8, e(6))
        @test up[1] == (e(1), e(1))                      # U continuous (no melt)
        # with no slip the same face is plain continuity
        up_ns, low_ns = F1R.interface_conditions(:solid, :fluid; slip = :noslip)
        @test up_ns[2] == (e(2), e(2)) && low_ns[2] == (e(6), e(6))
        # mush -> fluid, open pores: U- + W- = U+ (slot 8 holds the melt flux W = phi R) and P- + X+ = 0
        up, low = F1R.interface_conditions(:mush, :fluid; slip = :freeslip, pores = :open)
        @test up[1] == (e(1) + e(8), e(1))
        @test up[4] == (e(4), -e(5))
        # fluid -> mush, open pores (mirror): U- = U+ + W+ and P+ + X- = 0 in slot 8 of block row n+1
        up, low = F1R.interface_conditions(:fluid, :mush; slip = :freeslip, pores = :open)
        @test up[1] == (e(1), e(1) + e(8))
        @test low[4] == (-e(5), e(4))
        # solid -> mush is always closed (open pores apply to mush <-> fluid only)
        up, low = F1R.interface_conditions(:solid, :mush; pores = :open)
        @test low[4] == (z8, e(8))
        @test up[1] == (e(1), e(1))
        # a porosity change is not a face in the W state: equal node types never meet at a face
        @test_throws ArgumentError F1R.interface_conditions(:mush, :mush)
        @test_throws ArgumentError F1R.interface_conditions(:fluid, :fluid)
    end

    # =========================================================================
    # 2a. homogeneous sphere: exact solution and second-order convergence
    # =========================================================================
    @testset "homogeneous sphere, second order" begin
        ω = 1e-5
        μ = maxwell1(5e10, 1e20, ω)
        kex = sphere_exact1(uniform1(10e3; μ = μ, ω = ω))
        hs = [1e3, 3e3, 10e3]
        ks = [F1R.column_solve(uniform1(h; μ = μ, ω = ω)).k for h in hs]
        e_re = abs.(real.(ks) .- real(kex)) ./ abs(kex)
        e_im = abs.(imag.(ks) .- imag(kex)) ./ abs(kex)
        @test e_re[1] < 1e-7                              # 3.1e-8 at 1 km
        @test all(1.8 .< order1(hs, e_re) .< 2.2)
        @test all(1.8 .< order1(hs, e_im) .< 2.2)
        # Obliqua's former convention (boundary rows at the end nodes, gravity of the outer face) is first order:
        # the second-order test above must fail for it
        kl = [F1R.column_solve(uniform1(h; μ = μ, ω = ω); bc_at = :node, g_at = :outer).k for h in hs]
        e_l = abs.(real.(kl) .- real(kex)) ./ abs(kex)
        @test all(order1(hs, e_l) .< 1.3)
        @test e_l[1] > 100 * e_re[1]
    end

    @testset "incompressible static limit: Love's k2" begin
        # exact solution in the limit K/mu -> infinity, w -> 0 against k2 = (3/2) / (1 + 19 mu / (2 rho g R))
        μ = 5e10 + 0im
        cs = uniform1(10e3; μ = μ, K = 5e10 * 1e6 + 0im, ω = 1e-8)
        love = 1.5 / (1 + 19 * real(μ) / (2 * 4000.0 * cs.g[end] * cs.r_grid[end]))
        @test abs(real(sphere_exact1(cs)) / love - 1) < 1e-5
        kn = F1R.column_solve(uniform1(1e3; μ = μ, K = 5e10 * 1e6 + 0im, ω = 1e-8)).k
        @test abs(real(kn) / love - 1) < 1e-5
        # a 10 % error in the rigidity term (the most plausible formula slip) is far outside this tolerance
        @test abs(1.5 / (1 + 1.1 * 19 * real(μ) / (2 * 4000.0 * cs.g[end] * cs.r_grid[end])) / love - 1) > 1e-2
    end

    # =========================================================================
    # 2b. fluid layer on a liquid core: static fluid k2
    # =========================================================================
    @testset "fluid layer, static k2" begin
        ks = fluid_static_k1(3000e3, 6000e3, 10000.0, 3000.0)
        # nearly incompressible fluid at very low frequency, static liquid core as an interface, with drag
        k_of(h) = F1R.column_solve(uniform1(h; ρ = 3000.0, μ = 10 + 1im * 1e-8 * 100, K = 1e18 + 0im, ω = 1e-8,
                                            type = :fluid, core = "liquid", ρ_core = 10000.0, σR = 1e-4)).k
        hs = [1e3, 3e3, 10e3]
        kk = [k_of(h) for h in hs]
        err = abs.(real.(kk) .- ks) ./ ks
        @test err[1] < 2e-5                               # static fluid k2 matched to 2e-5
        @test all(err .< 1e-3)
        @test all(imag.(kk) .<= 0)                        # drag and viscosity only dissipate
        # the homogeneous-planet value 3/2 (the wrong answer if the density jump at the CMB were ignored) is excluded
        @test abs(real(kk[1]) - 1.5) > 0.1
    end

    # =========================================================================
    # 3.-4. paper stacks: residuals, closure, passivity
    # =========================================================================
    @testset "liquid core: inertial, static far below the tidal band" begin
        # a liquid core is solved as inertial-liquid; far below the tidal band (|ω| ~ 1e-13 rad/s) its solution is the
        # static one. Both cover the free slip of the mantle with their tangential-slip column.
        for layers in ([(:solid, 3000.0)], [(:mush, 3000.0)], [(:fluid, 3000.0)])
            a = F1R.column_solve(column1(layers; ω = 1e-5))
            b = F1R.column_solve(column1(layers; ω = 1e-13))
            @test a.core == b.core == "inertial-liquid"
            @test a.finite && b.finite
        end
        # a fluid column has one static k: from the static core at 1e-13 rad/s and the inertial one at 1e-10 rad/s
        k_fluid(ω) = real(F1R.column_solve(column1([(:fluid, 3000.0)]; ω)).k)
        @test k_fluid(1e-13) ≈ k_fluid(1e-10) rtol = 1e-9
        # the inertial core tends to the static one as ω -> 0: at 1e-8 rad/s it reproduces k of the static core of
        # the previous implementation (interface route, 4x2 core solution), measured 1e-9 to 1.2e-7 (largest with the
        # ocean); at 1e-5 the core inertia already
        # moves k by 4e-6 to 5e-4 (guard: the static k at 1e-8 is far from the 1e-5 value)
        k_static = Dict([(:solid, 3000.0)] => 5.3478416526363226e-01 - 1.2372578305919413e-02im,
                        [(:mush, 3000.0)] => 9.9114224558404040e-01 - 3.1807257232273387e-02im,
                        [(:solid, 2400.0), (:fluid, 600.0)] => 8.6623350984426462e-01 - 2.4269973416313922e-03im)
        for (layers, ks) in k_static
            sol = F1R.column_solve(column1(layers; ω = 1e-8))
            @test sol.core == "inertial-liquid"
            @test isapprox(sol.k, ks; rtol = 3e-7)
            @test abs(F1R.column_solve(column1(layers; ω = 1e-5)).k - ks) > 1e-4 * abs(ks)
        end
        Bi, used = F1R.core_rows("liquid", :mush, 1e-3, 0.5, 2.0, 0.8, ComplexF64(1e-12), ComplexF64(1.0), 2; G0 = 1.0)
        @test used == "inertial-liquid" && size(Bi) == (4, 8)           # mush on the core: four rows, W = 0 at the CMB
        @test_throws ArgumentError F1R.column_solve(merge(column1([(:solid, 3000.0)]), (r_grid = [0.0, 1.0],)))
    end

    @testset "core rows at high degree" begin
        # inertial-liquid core: 1 / j_n and j_{n+1} / j_n of the core solution come from exponentially scaled Bessel
        # functions (common.sbessel_inv_ratio). The unscaled j_n overflowed from degree 6 on at tidal frequencies
        # (|Im x| > ~700, Amos error); the result is unchanged where it did not overflow.
        ks = ComplexF64[]
        for (ω, n) in ((1e-5, 2), (1e-5, 6), (1e-5, 12), (3e-6, 20))
            sol = F1R.column_solve(column1([(:solid, 3000.0)]; ω = ω, core = "inertial-liquid"), n)
            @test sol.finite
            push!(ks, sol.k)
        end
        # value of the unscaled formula at degree 2, where it does not overflow (1.4e-16 apart)
        @test isapprox(ks[1], 0.5345801117503073 - 1.2383605400307716e-5im; rtol = 1e-12)
        # passivity and the decay of k with degree (k_n ~ (2n + 1)^-1 for a homogeneous mantle)
        @test all(imag.(ks) .< 0)
        @test all(diff(abs.(ks)) .< 0) && abs(ks[4]) < abs(ks[1]) / 50
        # left_null_rows: the left null space of a full-column-rank J whose columns differ in norm by ~ (r_C / R)^n
        # (a small core at high degree). The unscaled nullspace drops the small column (one row too many); with unit
        # columns the count is size(J, 1) - size(J, 2).
        J = ComplexF64[1 2; 3 -1; 0.5 4; 2 1] .* transpose([1.0, 1e-20])
        @test size(nullspace(transpose(J)), 2) == 3                 # the failure: rank 1 seen, three rows
        B = F1R.left_null_rows(J)
        @test size(B) == (2, 4)
        @test opnorm(B * (J ./ transpose(norm.(eachcol(J))))) < 1e-14
        @test_throws ErrorException F1R.left_null_rows(ComplexF64[1 2; 2 4; 3 6])   # rank-deficient J is refused
    end

    @testset "porosity jump inside a mush: melt flux continuity" begin
        # R-state reference (melt displacement R with the face condition phi- R- = phi+ R+, the formulation this
        # module used before the flux state W; inertial-liquid core): k and total heating at a 0.2 -> 0.4 jump
        refR = Dict(3e3 => (9.6364571321320547e-01 - 5.8307114101607573e-05im, 1.0425153467888087e7),
                    1e3 => (9.6364586539467223e-01 - 5.8307149318177813e-05im, 1.0427205866970772e7))
        for ϕ2 in (0.25, 0.4), dr in (3e3, 1e3)
            cs = column1([(:mush, 3000.0)]; dr = dr)
            cs = merge(cs, (k = fill(1e-6, length(cs.k)),))
            up = cs.r_c .> 4500e3
            ϕ = copy(cs.ϕ); ϕ[up] .= ϕ2
            cs = merge(cs, (ϕ = ϕ, ρl = cs.ρ .* ϕ))     # melt density ρϕ, as in column1
            res = F1R.solve_column(cs)
            @test abs(res.closure - 1) < 5e-4
            @test res.passive
            # the porosity change is an ordinary cell (W continuous): no face, no face condition
            @test isempty(res.sol.faces) && isempty(F1R.face_residuals(res.sol))
            # across the jump the returned melt flux W = y8 is continuous and R = W / phi jumps by about the porosity
            # ratio (the node values sit half a cell from the jump, the pressure-diffusion length is ~ 20 km)
            j = findfirst(up) - 1
            W1, W2 = res.sol.y[8, j], res.sol.y[8, j+1]
            @test abs(W1 / W2 - 1) < 0.25
            @test abs((W1 / 0.2) / (W2 / ϕ2)) > 1 + 0.5 * (ϕ2 / 0.2 - 1)
            if ϕ2 == 0.4
                # same solution as the R state with its flux condition (rounding: 4e-14 in k, 4e-13 in heating)
                kR, PR = refR[dr]
                @test isapprox(res.k, kR; rtol = 1e-10)
                @test isapprox(res.heating.P_total, PR; rtol = 1e-9)
                # guard: without the jump (phi = 0.2 throughout) k differs far beyond that tolerance
                k0 = F1R.solve_column(merge(cs, (ϕ = fill(0.2, length(ϕ)), ρl = cs.ρ .* 0.2))).k
                @test abs(k0 - kR) > 1e-6 * abs(kR)
            end
        end
        # boundary-layer diagnostic: delta / dr per mush node, larger on the finer grid
        b3 = F1R.boundary_layer_resolution(column1([(:mush, 3000.0)]; dr = 3e3))
        b1 = F1R.boundary_layer_resolution(column1([(:mush, 3000.0)]; dr = 1e3))
        @test isapprox(b1.min_ratio, 3 * b3.min_ratio; rtol = 1e-6)
        # closed form for the test-planet mush: K_d = 5e9, K_s = 1e11, K_l = 1e9 Pa, phi = 0.2, k = 1e-8 m^2,
        # eta_l = 1 Pa s, omega = 1e-5 rad/s, mu = Maxwell(1e9 Pa, 1e17 Pa s)
        μm = maxwell1(1e9, 1e17, 1e-5); αm = 1 - 5e9 / 1e11
        MB = 1 / (0.2 / 1e9 + (αm - 0.2) / 1e11 + αm^2 / (5e9 + 4μm / 3))
        @test isapprox(b3.min_ratio, sqrt(2 * 1e-8 * abs(MB) / (1.0 * 1e-5)) / 3e3; rtol = 1e-10)
        @test b3.n_under == count(x -> !isnan(x) && x < 2, b3.ratio)
    end

    @testset "layered profile" begin
        # column_spec keeps the material constant per input layer: splitting layers into identical halves leaves the
        # column unchanged, so Im k does not depend on the input layer spacing
        ω = 1e-4
        r = Float64[3000e3, 4000e3, 5000e3, 6000e3]
        ρ = Float64[4000, 3500, 3000]; η = Float64[1e18, 1e16, 1e16]
        μc = ComplexF64[maxwell1(5e10, 1e18, ω), maxwell1(1e10, 1e16, ω), maxwell1(1e10, 1e16, ω)]
        κc = ComplexF64[2e11, 1e11, 1e11]; κdc = ComplexF64[5e10, 5e9, 5e9]
        κl = Float64[1e11, 5e10, 5e10]; ϕ = Float64[0.05, 0.1, 0.3]; k = fill(1e-8, 3)
        αB = 1.0 .- κdc ./ κc
        core = (4π / 3 * r[1]^3 * 1e4, 1e4, 0.1 + 0im, 5e11 + 0im)
        kw = (σ_R = 1e-3, dr_min = 1000, dr_max = 3000, porosity_thresh = 1e-5, visc_fluid = 1e5)
        spec(; o...) = F1R.column_spec(ω, r, ρ, ρ, η, μc, κc, κdc, αB, κl, 1.0, ϕ, k, core...; kw..., o...)
        cl = spec()
        @test all(==(:mush), cl.types)
        @test cl.r_grid ≈ F1R.solver_grid(r[1], r[end], 1000, 3000) rtol = 1e-14
        rc = 0.5 .* (r[1:end-1] .+ r[2:end])
        q = findall(x -> rc[2] < x < rc[3], cl.r_c)
        @test length(unique(cl.ϕ[q])) == 2                          # the two layer values, a step at 5000 km
        rl = F1R.solve_column(cl)
        @test rl.passive
        @test isempty(rl.sol.faces)                                  # porosity steps are ordinary cells in W
        # All three layers have equal grain and melt densities within each layer.
        @test isapprox(rl.k, 0.5591839728310037 - 0.0009407321918662992im; rtol = 1e-10)
        @test isapprox(rl.heating.P_total, 1682366247.892382; rtol = 1e-9)
        # the same column given as six half-layers: the nodes see the same material, so k agrees to rounding
        r2 = sort(vcat(r, rc)); dup(v) = repeat(v; inner = 2)
        c2 = F1R.column_spec(ω, r2, dup(ρ), dup(ρ), dup(η), dup(μc), dup(κc), dup(κdc), dup(αB), dup(κl), 1.0, dup(ϕ), dup(k),
                             core...; kw...)
        @test c2.ϕ == cl.ϕ && c2.μ == cl.μ
        r2s = F1R.solve_column(c2)
        @test isapprox(r2s.k, rl.k; rtol = 1e-12)
        @test abs(r2s.k - rl.k) < 1e-9 * abs(imag(rl.k))           # well below the 1e-3 level of Im k
        # n_sub interpolates sub-layers between the layer centres: two porosity levels per layer
        @test length(unique(spec(n_sub = 2).ϕ)) == 6
        # the removed profile keyword is rejected
        @test_throws MethodError spec(profile = :nodes)
    end

    @testset "non-porous node: heating uses the bulk modulus of its motion matrix" begin
        # a solid node is solved with the 6x6 matrix and K = κs; a lossy κd ≠ κs on it (as the SCS profile gives
        # below the porosity threshold) must not add bulk dissipation. With Im(κd) counted, the budget of this
        # stack exceeds the tidal work by a large factor (most of the dissipation would be the fictitious bulk term).
        cs = column1([(:solid, 2580.0), (:mush, 210.0), (:fluid, 210.0)]; slip = :freeslip, pores = :open)
        sol = cs.types .=== :solid
        κd = copy(cs.κd); κd[sol] .= ComplexF64(5e10, 5e9)
        res0 = F1R.solve_column(cs)
        res = F1R.solve_column(merge(cs, (κd = κd,)))
        @test res.k == res0.k                         # κd of a solid node does not enter the solution
        @test abs(res.closure - 1) < 1e-3
        @test res.closure == res0.closure
    end

    @testset "interface residuals at several dr" begin
        for dr in (1e3, 10e3)
            cs = column1([(:mush, 2400.0), (:fluid, 300.0), (:mush, 300.0)]; dr = dr, slip = :freeslip, pores = :open)
            fr = F1R.face_residuals(F1R.column_solve(cs))
            @test length(fr) == 2 * 7                     # two faces, x = 7 conditions each
            @test maximum(f.residual for f in fr) < 1e-10
        end
    end

    # =========================================================================
    # 5. driver and run_tides
    # =========================================================================
    @testset "run_fluid1d_relax driver" begin
        # three-layer planet: solid, mush, melt on a liquid core, layer boundaries on round radii
        r = Float64[3000e3, 4800e3, 5400e3, 6000e3]
        ρ = Float64[4000, 3500, 3000]; η = Float64[1e20, 1e17, 100.0]
        ϕ = Float64[0.0, 0.2, 1.0]; k = Float64[0.0, 1e-8, 0.0]
        ω = 1e-5
        μ0 = [5e10, 1e9, 1e10]
        mods(w) = (ComplexF64[maxwell1(μ0[i], η[i], w) for i in 1:3], ComplexF64[1e11, 1e11, 1e11],
                   ComplexF64[1e11, 5e9, 1e11])
        μc, κc, κdc = mods(ω); αB = 1.0 .- κdc ./ κc
        κl = fill(1e9, 3)
        R = r[end]
        core = (4π / 3 * r[1]^3 * 1e4, 1e4, 0.1 + 0im, 5e11 + 0im)
        args = (ρ, ρ, r, η, μc, κc, κdc, αB, ϕ, k, κl, R, core...)
        kw = (dr_min = 1000, dr_max = 3000, sigma_R = 1e-4, visc_l = 1.0, porosity_thresh = 1e-5)
        prf, Eμ, Eκ, El, Ed, kT, kL = Obliqua.run_fluid1d_relax(ω, args...; kw...)
        # heating on the input layers integrates to the tidal work (closure of the solution itself, no rescaling)
        dv = 4π / 3 .* (r[2:end] .^ 3 .- r[1:end-1] .^ 3)
        P_tide = 5 * R * ω / (8π * Gc1) * (-imag(kT))
        @test abs(sum(prf .* dv) / P_tide - 1) < 2e-3
        @test -imag(kT) > 0 && kL == 0
        @test all(prf .>= 0)
        # the angular integral of the four channel maps is the profile (maps rescaled to the analytic integrals)
        wgt = sin.(Obliqua.fluid1d_relax.define_spherical_grid(Obliqua.constants.res, 2, 2).clats) .*
              deg2rad(Obliqua.constants.res)^2
        ang(M) = dropdims(sum(M .* wgt, dims = (1, 2)), dims = (1, 2))
        @test ang(Eμ) .+ ang(Eκ) .+ ang(El) .+ ang(Ed) ≈ prf rtol = 1e-10
        # on the solver cells: the melt layer is fluid, drag only in fluid cells, Darcy only in mush cells (on the
        # input layers a solver cell that straddles a layer boundary is shared by cell_average)
        cs = F1R.column_spec(ω, r, ρ, ρ, η, μc, κc, κdc, αB, κl, 1.0, ϕ, k, core...; σ_R = 1e-4, dr_min = 1000,
                             dr_max = 3000, porosity_thresh = 1e-5)
        @test layer_fluid(cs) == [false, false, true]
        hc = F1R.solve_column(cs).heating
        @test all(hc.drag[cs.types .!== :fluid] .== 0) && all(hc.drag[cs.types .=== :fluid] .> 0)
        @test all(hc.darcy[cs.types .!== :mush] .== 0) && sum(hc.darcy) > 0
        @test Set(cs.types) == Set([:solid, :mush, :fluid])
        # the deepest layer, two cells away from any fluid, has no drag; the fluid layer does
        @test ang(Ed)[1] == 0 && ang(Ed)[3] > 0
        # negative frequency with the conjugate moduli: conjugate Love number and the same heating, solved directly
        μm, κm, κdm = mods(-ω)
        @test μm ≈ conj.(μc)
        outm = Obliqua.run_fluid1d_relax(-ω, ρ, ρ, r, η, μm, κm, κdm, 1.0 .- κdm ./ κm, ϕ, k, κl, R, core...; kw...)
        @test outm[6] ≈ conj(kT) rtol = 1e-9
        @test outm[1] ≈ prf rtol = 1e-7
        # zero frequency is not a column solve: run_tides sends it to the equilibrium tide
        @test_throws ArgumentError Obliqua.run_fluid1d_relax(0.0, ρ, ρ, r, η, mods(1e-14)..., αB, ϕ, k, κl, R,
                                                             core...; kw...)
        # more drag, more drag heating in the fluid layer
        out2 = Obliqua.run_fluid1d_relax(ω, args...; kw..., sigma_R = 2e-4)
        @test ang(out2[5])[3] > ang(Ed)[3]
    end

    @testset "nodal heating: maps against the analytic angular integrals" begin
        # grid quadrature of the strain of strain_on_grid! converges to shear_integral for every component
        n = 2; L = n * (n + 1)
        for (m, amp) in ((2, (0.3 + 0.1im, 0.0, 0.0, 0.0)), (2, (0.0, 0.7im, 0.0, 0.0)), (0, (0.0, 0.0, 1.0, 0.0)),
                         (2, (0.0, 0.0, 0.0, 0.4 - 0.2im)), (1, (0.2, 0.1im, -0.3, 0.5)))
            SG = CMN1.define_spherical_grid(2.0, n, m)
            ϵ = zeros(ComplexF64, size(SG.Y, 2), size(SG.Y, 3), 6)
            CMN1.strain_on_grid!(ϵ, amp..., SG)
            tr = sum(ϵ[:, :, 1:3], dims = 3)[:, :, 1]
            loc = sum(abs2.(ϵ[:, :, 1:3]), dims = 3)[:, :, 1] .+ 2sum(abs2.(ϵ[:, :, 4:6]), dims = 3)[:, :, 1] .-
                  abs2.(tr) ./ 3
            quad = sum(loc .* sin.(SG.clats) .* deg2rad(2.0)^2)
            @test quad ≈ CMN1.shear_integral(amp..., L) rtol = 2e-3
        end
        # the full column: maps of each channel integrate to the analytic profile on a fine grid
        cs = column1([(:solid, 2400.0), (:mush, 300.0), (:fluid, 300.0)]; slip = :freeslip, pores = :open)
        res = F1R.solve_column(cs)
        SG = CMN1.define_spherical_grid(3.0, 2, 2)
        maps = F1R.column_heating_map(cs, res.sol.y, 2, cs.σ, SG; solid = res.heating.solid_method)
        h = res.heating
        for (M, E) in zip(maps, (h.shear, h.bulk, h.darcy, h.drag))
            A = dropdims(sum(M .* sin.(SG.clats) .* deg2rad(3.0)^2, dims = (1, 2)), dims = (1, 2))
            @test sum(abs.(A .- E)) <= 5e-3 * sum(abs.(E)) + 1e-300
        end
        # the 60 degree grid of the former default is far off, so the test above would catch a quadrature at it
        SG60 = CMN1.define_spherical_grid(60.0, 2, 2)
        M60 = F1R.column_heating_map(cs, res.sol.y, 2, cs.σ, SG60; solid = res.heating.solid_method)[1]
        A60 = dropdims(sum(M60 .* sin.(SG60.clats) .* deg2rad(60.0)^2, dims = (1, 2)), dims = (1, 2))
        @test sum(abs.(A60 .- h.shear)) > 5e-2 * sum(abs.(h.shear))
    end

    @testset "fluid_mask: low-viscosity layers connected to the surface, at every frequency" begin
        ηm = [1e9, 1e20, 1e7, 100.0, 100.0]
        @test vmask(ηm) == [false, false, true, true, true]           # layer 1 is below the cutoff but buried
        @test vmask(ηm; visc_fluid = 1e6) == [false, false, false, true, true]
        @test vmask(ηm[1:2]) == [false, false]                       # viscous surface layer: no ocean
        @test vmask(fill(100.0, 3)) == trues(3)                      # fully molten
        @test vmask(Float64[]) == Bool[]
        @test vmask([1e8]) == [false]                                # the cutoff itself is not fluid

        ω = 1e-5
        # planet: solid, viscous mush (omega eta / mu = 1e-8) and melt on a liquid core. A fluid layer with
        # eta ~ 1e10 Pa s closes the energy budget only to 5-8 % (hence the default cutoff visc_fluid = 1e8)
        r = Float64[3000e3, 4800e3, 5400e3, 6000e3]
        ρ = Float64[4000, 3500, 3000]; η = Float64[1e20, 1e7, 100.0]
        ϕ = Float64[0.0, 0.2, 1.0]; k = Float64[0.0, 1e-8, 0.0]
        μc = ComplexF64[maxwell1(5e10, 1e20, ω), maxwell1(1e10, 1e7, ω), maxwell1(1e10, 100.0, ω)]
        κc = ComplexF64[1e11, 1e11, 1e11]; κdc = ComplexF64[1e11, 5e9, 1e11]; αB = 1.0 .- κdc ./ κc
        κl = fill(1e9, 3)
        core = (4π / 3 * r[1]^3 * 1e4, 1e4, 0.1 + 0im, 5e11 + 0im)
        # layered profile: the mask is a property of the input layers
        kw = (σ_R = 1e-3, dr_min = 1000, dr_max = 3000, porosity_thresh = 1e-5)
        spec(; o...) = F1R.column_spec(ω, r, ρ, ρ, η, μc, κc, κdc, αB, κl, 1.0, ϕ, k, core...; kw..., o...)
        cs_on = spec()
        cs_off = spec(visc_fluid = 1e6)                      # eta = 1e7 above the cutoff: the mush stays a mush
        @test layer_fluid(cs_on) == [false, true, true] && layer_fluid(cs_off) == [false, false, true]
        # the fluid mush carries drag; energy theorem and passivity hold, and the Love number changes
        r_on = F1R.solve_column(cs_on); r_off = F1R.solve_column(cs_off)
        @test sum(r_on.heating.drag[cs_on.lay .== 2]) > 0 && sum(r_off.heating.drag[cs_off.lay .== 2]) == 0
        @test abs(r_on.closure - 1) < 2e-3 && r_on.passive
        @test abs(r_on.k - r_off.k) > 1e-3 * abs(r_off.k)
        # the layering is the same at every frequency: at 1e-7 rad/s and at 1e-2 rad/s (moduli at that frequency)
        for w in (1e-7, 1e-2)
            μw = ComplexF64[maxwell1(5e10, 1e20, w), maxwell1(1e10, 1e7, w), maxwell1(1e10, 100.0, w)]
            @test layer_fluid(F1R.column_spec(w, r, ρ, ρ, η, μw, κc, κdc, αB, κl, 1.0, ϕ, k, core...; kw...)) ==
                  layer_fluid(cs_on)
        end
        @test_throws ArgumentError spec(visc_fluid = 0.0)
    end

    @testset "fluid_measure: loss-storage crossover (base of the drag) follows the forcing frequency" begin
        # Maxwell layers mu = 6e10 Pa: omega tau_M = omega eta / mu; crossover (Im = Re) at omega tau_M = 1
        ηx = [1e21, 1e15, 1e13, 1e8, 1e2]
        w = 4.7e-4
        μx = ComplexF64[maxwell1(6e10, η, w) for η in ηx]
        x = F1R.fluid_measure(ηx, μx; criterion = :loss)
        @test x ≈ log.(w .* ηx ./ 6e10) rtol = 1e-10               # log(Re/Im) = log(omega tau_M) for Maxwell
        @test F1R.fluid_mask(x) == [false, false, true, true, true]  # 1e13: omega tau = 0.08 -> fluid-like
        # tenfold higher frequency: the 1e13 layer (omega tau = 0.8) stays fluid, 1e14 would not; a fixed cutoff
        # (viscosity criterion) gives the same mask at every frequency
        μ10 = ComplexF64[maxwell1(6e10, η, 10w) for η in ηx]
        @test F1R.fluid_mask(F1R.fluid_measure(ηx, μ10; criterion = :loss)) == [false, false, true, true, true]
        μ100 = ComplexF64[maxwell1(6e10, η, 100w) for η in ηx]
        @test F1R.fluid_mask(F1R.fluid_measure(ηx, μ100; criterion = :loss)) == [false, false, false, true, true]
        xv = F1R.fluid_measure(ηx, μx; criterion = :viscosity, visc_fluid = 1e8)
        @test F1R.fluid_mask(xv) == vmask(ηx; visc_fluid = 1e8) == [false, false, false, false, true]
        # conjugate moduli (omega < 0) give the same class
        @test F1R.fluid_measure(ηx, conj.(μx); criterion = :loss) ≈ x
        @test_throws ArgumentError F1R.fluid_measure(ηx, μx; criterion = :other)
    end

    @testset "fluid_measure: skeleton failure from the vanishing frame modulus" begin
        # Nur frame with v = ϕ: κd = κs (1 - ϕ/0.6) below the critical fraction 0.6, zero above it
        κs = fill(ComplexF64(1.3e11), 6)
        ϕs = [0.0, 0.3, 0.5, 0.58, 0.7, 1.0]
        κd = ComplexF64[1.3e11 * max(1 - p / 0.6, 0.0) for p in ϕs]
        x = F1R.skeleton_measure(κd, κs, ϕs)
        # framed layers carry 1 - v/v_c, the failed ones its extrapolation (exact here, v/ϕ = 1 in every layer)
        @test x ≈ 1 .- ϕs ./ 0.6 rtol = 1e-12
        @test F1R.fluid_mask(x) == [false, false, false, false, true, true]
        @test x == F1R.fluid_measure(zeros(6), κs; criterion = :skeleton, κdc = κd, κc = κs, ϕ = ϕs)
        # the zero crossing between the top framed and the first failed layer sits at v = v_c (linear in ϕ)
        @test x[4] / (x[4] - x[5]) ≈ (0.6 - 0.58) / (0.7 - 0.58) rtol = 1e-12
        # a viscous drained modulus (Kelvin-Voigt) with no frame has Re κd = 0 and is still failed
        κdv = copy(κd); κdv[5] = 1im * 1e9
        @test F1R.fluid_mask(F1R.skeleton_measure(κdv, κs, ϕs)) == [false, false, false, false, true, true]
        @test_throws ArgumentError F1R.fluid_measure(zeros(6), κs; criterion = :skeleton)
    end

    @testset "skeleton criterion: drag on the mush motion closes the energy budget" begin
        # drag on the mush nodes of the test planet (sigma_R = 1e-2 s^-1): the matrix term and the drag heating must
        # agree; the mush drag is 45 % of the heating, so without one of them the budget is off by that share
        cs = column1([(:solid, 1500.0), (:mush, 1200.0), (:fluid, 300.0)]; slip = :freeslip, pores = :open)
        σm = copy(cs.σR); σm[cs.types .=== :mush] .= 1e-2
        csd = merge(cs, (σR = σm,))
        r0 = F1R.solve_column(cs); rd = F1R.solve_column(csd)
        @test rd.passive && abs(rd.closure - 1) < 1e-3
        mush = cs.types .=== :mush
        dv = 4π / 3 .* (cs.r_grid[2:end] .^ 3 .- cs.r_grid[1:end-1] .^ 3)
        drag_mush = sum((rd.heating.drag .* dv)[mush]) / rd.heating.P_total
        @test drag_mush > 0.3                        # the closure test above resolves a missing term
        @test reldiff1(rd.k, r0.k) > 1e-3            # the drag changes the solution
        # sigma_R = 0 on the mush reproduces the solution without drag exactly
        @test F1R.solve_column(merge(cs, (σR = copy(cs.σR),))).k == r0.k
    end

    @testset "skeleton criterion in column_spec: fluid above the failed frame, drag down to loss = storage" begin
        ω = 1e-4
        r = Float64[3000e3, 4000e3, 4500e3, 5000e3, 5500e3, 6000e3]
        ρ = Float64[4000, 3600, 3500, 3400, 3000]
        η = Float64[1e20, 1e16, 1e8, 1e4, 100.0]
        ϕ = Float64[0.0, 0.4, 0.5, 0.65, 1.0]
        μc = ComplexF64[maxwell1(5e10, x, ω) for x in η]
        κc = fill(ComplexF64(1.3e11), 5)
        κdc = ComplexF64[1.3e11 * max(1 - p / 0.6, 0.0) for p in ϕ]; κdc[1] = 1.3e11
        κl = fill(5e10, 5); k = Float64[0.0, 1e-8, 1e-7, 1e-6, 0.0]
        αB = 1.0 .- κdc ./ κc
        core = (4π / 3 * r[1]^3 * 1e4, 1e4, 0.1 + 0im, 5e11 + 0im)
        kw = (σ_R = 1e-2, dr_min = 1000, dr_max = 3000, porosity_thresh = 1e-5)
        cs = F1R.column_spec(ω, r, ρ, ρ, η, μc, κc, κdc, αB, κl, 1.0, ϕ, k, core...; kw..., fluid_criterion = :skeleton)
        # fluid nodes: the failed frame (layers 4, 5); mush nodes with drag: omega tau_M < 1 (layer 3, 1e8 Pa s);
        # layer 2 (1e16 Pa s, omega tau_M = 20) is mush without drag
        L = cs.lay
        @test all(cs.fluid[L .>= 4]) && !any(cs.fluid[L .<= 3])
        @test all(cs.types[(L .== 2) .| (L .== 3)] .=== :mush)
        @test all(cs.σR[L .>= 3] .== 1e-2) && all(cs.σR[L .<= 2] .== 0)
        res = F1R.solve_column(cs)
        @test res.passive && abs(res.closure - 1) < 2e-3
        # the viscosity criterion at 1e8 keeps layer 3 undragged mush; the loss measure is not a fluid criterion
        cv = F1R.column_spec(ω, r, ρ, ρ, η, μc, κc, κdc, αB, κl, 1.0, ϕ, k, core...; kw..., visc_fluid = 1e8)
        @test all(cv.σR[L .== 3] .== 0)
        @test_throws ArgumentError F1R.column_spec(ω, r, ρ, ρ, η, μc, κc, κdc, αB, κl, 1.0, ϕ, k, core...; kw...,
                                                   fluid_criterion = :loss)
    end

    @testset "refine_layers: interpolated sub-layers and a moving fluid interface" begin
        ω = 1e-4
        r = Float64[3000e3, 4000e3, 5000e3, 6000e3]
        ρ = Float64[4000, 3500, 3000]; η = Float64[1e20, 1e10, 100.0]
        μc = ComplexF64[maxwell1(5e10, 1e20, ω), maxwell1(1e10, 1e10, ω), maxwell1(1e10, 100.0, ω)]
        κc = ComplexF64[2e11, 1e11, 5e10]; κdc = ComplexF64[2e11, 5e9, 5e10]
        κl = Float64[1e11, 5e10, 5e10]; ϕ = Float64[0.0, 0.3, 1.0]; k = Float64[0.0, 1e-8, 0.0]
        ref(n; ηv = η, μv = μc) = F1R.refine_layers(n, r, ρ, ρ, ηv, μv, κc, κdc, κl, ϕ, k)

        # one sub-layer is the input
        s1 = ref(1)
        @test s1.r == r && s1.ρ == ρ && s1.η == η && s1.μc == μc

        # odd n_sub: the middle sub-layer of each layer sits at the layer centre and keeps the layer values
        s5 = ref(5)
        @test length(s5.ρ) == 15 && length(s5.r) == 16 && s5.parent == repeat(1:3, inner = 5)
        mid = 3:5:15
        @test s5.ρ[mid] ≈ ρ rtol = 1e-12
        @test s5.η[mid] ≈ η rtol = 1e-12
        @test s5.μc[mid] ≈ μc rtol = 1e-12
        # viscosity is log-linear in radius between two centres (second difference of log eta vanishes)
        lη = log.(s5.η[3:8])
        @test maximum(abs.(diff(diff(lη)))) < 1e-10 * maximum(abs.(lη))
        # flat beyond the first and last centre
        @test all(isapprox.(s5.ρ[1:3], ρ[1]; rtol = 1e-12)) && all(isapprox.(s5.ρ[13:15], ρ[3]; rtol = 1e-12))
        # passive moduli stay passive, a zero imaginary part between two elastic values stays zero, and the
        # sub-layers at -omega are the conjugates of those at +omega
        @test all(imag.(s5.μc) .>= 0) && all(imag.(s5.κc) .== 0)
        @test ref(5; μv = conj.(μc)).μc ≈ conj.(s5.μc) rtol = 1e-12
        @test_throws ArgumentError ref(0)

        # the fluid interface sits where the interpolated viscosity crosses visc_fluid between the two centres
        ηf = 1e5
        fl20 = vmask(ref(20).η; visc_fluid = ηf)
        rc = 0.5 .* (r[1:end-1] .+ r[2:end])
        r_exp = rc[2] + (log(ηf) - log(η[2])) / (log(η[3]) - log(η[2])) * (rc[3] - rc[2])
        @test abs(ref(20).r[findfirst(fl20)] - r_exp) <= (r[2] - r[1]) / 20
        @test all(fl20[findfirst(fl20):end])                     # one contiguous ocean

        # the ocean thickness follows the mush viscosity continuously: a 0.1 dex change in the mush viscosity moves
        # the interface by a fraction of a layer, never by a whole layer (the jump of the unrefined column)
        function H(ηm)
            ηv = [1e20, ηm, 100.0]; μv = ComplexF64[μc[1], maxwell1(1e10, ηm, ω), μc[3]]
            s = ref(20; ηv = ηv, μv = μv)
            return r[end] - s.r[findfirst(vmask(s.η; visc_fluid = ηf))]
        end
        Hs = [H(x) for x in 10 .^ range(6, 10, length = 41)]
        @test all(diff(Hs) .<= 0)                              # stiffer mush, shallower interface
        @test Hs[1] - Hs[end] > 0.1 * (r[2] - r[1])            # and it does move
        @test maximum(abs.(diff(Hs))) < 0.25 * (r[2] - r[1])

        # column_spec with sub-layers: the Love number of a smooth column barely changes, the solution is passive
        # and closes, and the fluid nodes follow the sub-layer mask
        core = (4π / 3 * r[1]^3 * 1e4, 1e4, 0.1 + 0im, 5e11 + 0im)
        kw = (σ_R = 1e-3, dr_min = 1000, dr_max = 3000, porosity_thresh = 1e-5, visc_fluid = ηf)
        αB = 1.0 .- κdc ./ κc
        column(ρl = ρ; opts...) = F1R.column_spec(ω, r, ρ, ρl, η, μc, κc, κdc, αB, κl, 1.0, ϕ, k, core...; kw..., opts...)
        cs1 = column()
        cs4 = column(; n_sub=4)
        @test_throws "rho_liq" column(ρ[1:2])
        @test_throws ArgumentError column([3000., NaN, 3000.])
        melt = [3200., 2800., 3000.]
        @test column(melt).ρl == melt[cs1.lay]
        fine = column(melt; n_sub=4)
        @test minimum(fine.ρl) < 2900 && maximum(fine.ρl) == 3200
        @test length(unique(fine.ρl)) > 3 && fine.ρ == cs4.ρ
        # every node takes the fluid class of its sub-layer
        s4 = ref(4); fl4 = vmask(s4.η; visc_fluid = ηf)
        @test cs4.fluid == [fl4[clamp(searchsortedfirst(s4.r, x) - 1, 1, 12)] for x in cs4.r_c]
        r1 = F1R.solve_column(cs1); r4 = F1R.solve_column(cs4)
        @test r4.passive && abs(r4.closure - 1) < 2e-3
        @test abs(r4.k - r1.k) < 0.2 * abs(r1.k)
        # interface within one sub-layer (250 km) of the threshold crossing, not at the layer face (5000 km)
        @test abs(cs4.r_grid[findfirst(cs4.fluid)] - r_exp) < 250e3 + 3e3
        @test abs(cs1.r_grid[findfirst(cs1.fluid)] - r[3]) < 3e3
        @test_throws ArgumentError column(; n_sub=0)
    end

    @testset "fluid moduli: the layer's own shear and the undrained bulk modulus" begin
        ω = 1e-4
        r = Float64[3000e3, 4800e3, 5400e3, 6000e3]
        ρ = Float64[4000, 3500, 3000]; η = Float64[1e20, 1e20, 100.0]
        # the fluid layer carries the Maxwell modulus of the melt (G_inf 1e10 Pa) and a melt bulk modulus
        μc = ComplexF64[maxwell1(5e10, 1e20, ω), maxwell1(5e10, 1e20, ω), maxwell1(1e10, 100.0, ω)]
        κc = ComplexF64[2e11, 2e11, 3e11]; αB = zeros(ComplexF64, 3)
        κl = Float64[8e10, 8e10, 8e10]; k = zeros(3)
        core = (4π / 3 * r[1]^3 * 1e4, 1e4, 0.1 + 0im, 5e11 + 0im)
        kw = (σ_R = 1e-3, dr_min = 1000, dr_max = 3000)
        # a melt layer (empty frame, porosity 0.9) gets the Reuss average of melt and grain, a pure melt (porosity 1)
        # the melt modulus; neither is the grain modulus. Shear is the layer's own modulus, porosity and alpha vanish
        κdu = ComplexF64[2e11, 2e11, 0]
        cu = F1R.column_spec(ω, r, ρ, ρ, η, μc, κc, κdu, αB, κl, 1.0, [0.0, 0.0, 0.9], k, core...; kw...)
        q = findfirst(cu.fluid)
        @test layer_fluid(cu) == [false, false, true]
        @test cu.μ[q] == μc[3]
        @test cu.κs[q] ≈ 1 / (0.9 / κl[3] + 0.1 / real(κc[3])) rtol = 1e-12
        @test cu.κd[q] == cu.κs[q] && cu.α[q] == 0 && cu.ϕ[q] == 0
        @test abs(cu.κs[q] - κc[3]) > 0.5 * real(κc[3])
        c1 = F1R.column_spec(ω, r, ρ, ρ, η, μc, κc, κdu, αB, κl, 1.0, [0.0, 0.0, 1.0], k, core...; kw...)
        @test c1.κs[q] ≈ κl[3] rtol = 1e-12
        res_u = F1R.solve_column(cu)
        @test res_u.passive && abs(res_u.closure - 1) < 1e-2
        # a fluid node with a lossy frame keeps the bulk loss: its modulus is the complex Gassmann modulus of the frame
        κdf = ComplexF64[2e11, 2e11, 5e10 + 2e10im]
        cf = F1R.column_spec(ω, r, ρ, ρ, η, μc, κc, κdf, 1.0 .- κdf ./ κc, κl, 1.0, [0.0, 0.0, 0.3], k, core...; kw...)
        Kf = CMN1.gassmann(κdf[3], κc[3], κl[3], 0.3)
        @test cf.κs[q] == Kf && cf.κd[q] == Kf && cf.ϕ[q] == 0
        @test imag(Kf) > 1e-2 * real(Kf)                            # a real loss part, not rounding
        @test abs(Kf - cu.κs[q]) > 0.1 * abs(cu.κs[q])             # not the drained-free (Reuss) value of cu
        res_f = F1R.solve_column(cf)
        @test res_f.passive && abs(res_f.closure - 1) < 1e-2
        # an external undrained modulus is no longer accepted
        @test_throws MethodError F1R.column_spec(ω, r, ρ, ρ, η, μc, κc, κdf, 1.0 .- κdf ./ κc, κl, 1.0, [0.0, 0.0, 0.3], k,
                                                 core...; kw..., κu = fill(6e10, 3))
        # below the porosity threshold the node keeps the bulk loss of its viscoelastic frame
        κdv = ComplexF64[2e11, 5e10 + 2e10im, 0]               # lossy drained frame in layer 2 (Im K_d > 0)
        ϕv = [0.0, 0.029, 1.0]
        κlv = [8e10, 1e10, 8e10]                                # melt modulus of a silicate melt in layer 2
        cb = F1R.column_spec(ω, r, ρ, ρ, η, μc, κc, κdv, 1.0 .- κdv ./ κc, κlv, 1.0, ϕv, [0.0, 1e-8, 0.0], core...; kw...,
                             porosity_thresh = 0.03)
        L2 = cb.lay .== 2; q2 = findfirst(L2)
        Kg = CMN1.gassmann(κdv[2], κc[2], κlv[2], 0.029)
        @test cb.types[q2] === :solid && cb.ϕ[q2] == 0 && cb.α[q2] == 0
        @test cb.κs[q2] == Kg && cb.κd[q2] == Kg                   # the complex Gassmann modulus
        @test imag(Kg) > 1e-2 * real(Kg)                            # 2.6 % loss part, not rounding
        hb = F1R.solve_column(cb)
        dv = 4π / 3 .* diff(cb.r_grid .^ 3)
        Pb2, Ps2 = sum(hb.heating.bulk[L2] .* dv[L2]), sum(hb.heating.shear[L2] .* dv[L2])
        @test hb.passive && abs(hb.closure - 1) < 1e-3
        @test Pb2 > 1e3 * Ps2                                       # bulk loss dominates layer 2 (1.9e9 vs 1e5)
        # a fluid layer resolved by a single solver node is rejected (its heating needs node differences)
        r1n = Float64[3000e3, 5999.2e3, 6000e3]               # 0.8 km melt: one 1 km surface cell
        @test_throws ArgumentError F1R.column_spec(ω, r1n, ρ[[1, 3]], ρ[[1, 3]], η[[1, 3]], μc[[1, 3]], κc[[1, 3]], κdu[[1, 3]],
                                                   αB[[1, 3]], κl[[1, 3]], 1.0, [0.0, 1.0], [0.0, 0.0], core...; kw...)
        # a fluid layer needs a shear modulus: zero would make its motion matrix singular
        μ0 = copy(μc); μ0[3] = 0
        @test_throws ArgumentError F1R.column_spec(ω, r, ρ, ρ, η, μ0, κc, κdu, αB, κl, 1.0, [0.0, 0.0, 1.0], k, core...; kw...)
    end

    @testset "run_tides: whole column and new profiles" begin
        interior_json_path = joinpath(RES_DIR, "interior_data", "runtests_mantle.json")
        cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
        cfg["orbit"]["obliqua"]["spectrum"] = "adaptive"
        cfg["orbit"]["obliqua"]["s_min"] = "none"
        cfg["orbit"]["obliqua"]["s_max"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"
        # viscoelastic drained frame, so that the bulk viscosity enters the complex bulk moduli
        cfg["orbit"]["obliqua"]["material_k"] = "andrade"
        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)
        perm = Obliqua.interior.get_permeability(phi, cfg)
        perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
        bulkd = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)
        bulk_l = 1e9  # melt bulk modulus [Pa] in every layer

        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d-mush-relax"
        cfg["orbit"]["obliqua"]["module_fluid"] = "fluid0d"
        out_ref = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, visc ./ (phi .+ 1e-15), shear,
                                    bulk, bulkd, fill(bulk_l, length(rho)), phi, perm, cfg)

        # the melt bulk modulus profile enters the mush solver: a softer melt changes k where a layer is porous
        # (the test interior has porous layers, so the comparison cannot pass by being skipped)
        @test any(phi .> Float64(cfg["orbit"]["obliqua"]["solid"]["porosity_thresh"]))
        outKl = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, visc ./ (phi .+ 1e-15), shear,
                                  bulk, bulkd, fill(bulk_l / 10, length(rho)), phi, perm, cfg)
        @test maximum(abs.(outKl[5] .- out_ref[5])) > 0
        # the bulk viscosity profile enters the complex bulk moduli
        outζ = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, 1e-3 .* visc ./ (phi .+ 1e-15),
                                 shear, bulk, bulkd, fill(bulk_l, length(rho)), phi, perm, cfg)
        @test maximum(abs.(outζ[5] .- out_ref[5])) > 0
        # a zero bulk viscosity (PROTEUS without an elastic profile) falls back to the former law visc / phi
        out0 = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, zeros(length(rho)), shear, bulk,
                                 bulkd, fill(bulk_l, length(rho)), phi, perm, cfg)
        @test out0[5] == out_ref[5]
        # a bulk viscosity profile of the wrong length is refused
        @test_throws ArgumentError Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, zeros(2), shear,
                                                     bulk, bulkd, fill(bulk_l, length(rho)), phi, perm, cfg)
        # the two-phase solvers need a positive melt bulk modulus in every layer: zeros or a wrong length are refused
        @test_throws ArgumentError Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc,
                                                     visc ./ (phi .+ 1e-15), shear, bulk, bulkd,
                                                     zeros(length(rho)), phi, perm, cfg)
        @test_throws ArgumentError Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc,
                                                     visc ./ (phi .+ 1e-15), shear, bulk, bulkd,
                                                     fill(bulk_l, 2), phi, perm, cfg)
        # a one-phase solver does not read the two-phase profiles: zeros (a one-phase rheology) give no message about them
        # and the same Love numbers as a positive melt modulus. The one warning is about the mush without a model.
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d-relax"
        run_one(kl, kd) = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, visc ./ (phi .+ 1e-15),
                                            shear, bulk, kd, kl, phi, perm, cfg)
        out_pos = run_one(fill(bulk_l, length(rho)), bulkd)
        out_nil = @test_logs (:warn, r"no tidal model") min_level=Logging.Warn run_one(zeros(length(rho)), zeros(length(rho)))
        @test out_nil[5] == out_pos[5]
        @test out_nil[2] == out_pos[2]
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d-mush-relax"

        # whole-column model: one fluid segment spanning the interior, layers classified by fluid1d_relax itself
        cfg["orbit"]["obliqua"]["module_fluid"] = "fluid1d-relax"
        # with the segments of test.toml's interfaces it refuses to run
        @test_throws ArgumentError Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc,
                                                     visc ./ (phi .+ 1e-15), shear, bulk, bulkd,
                                                     fill(bulk_l, length(rho)), phi, perm, cfg)
        cfg["orbit"]["obliqua"]["interfaces"] = visc_interfaces(1e30, 1e30)
        cfg["orbit"]["obliqua"]["enforce_ec"] = false
        # m = 0 adds modes with negative (and zero) forcing frequency, sigma = -s * omega
        cfg["orbit"]["obliqua"]["m"] = [0, 2]
        # resolve the poroelastic boundary layer at the solid -> mush front near the CMB (with the front an exact grid
        # face, test.toml's 300/3000 m grid leaves a ~4 % closure error there; 100/1000 m: < 0.5 %)
        cfg["orbit"]["obliqua"]["solid"]["dr_min"] = 100
        cfg["orbit"]["obliqua"]["solid"]["dr_max"] = 1000
        run_col(melt=rho) = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, melt, radius, visc, visc ./ (phi .+ 1e-15), shear,
                                      bulk, bulkd, fill(bulk_l, length(rho)), phi, perm, cfg)
        dv = 4π / 3 .* (radius[2:end] .^ 3 .- radius[1:end-1] .^ 3)
        # without rescaling, the heating of the solution itself closes the energy budget to the discretisation error
        prf_raw, blk_raw, _, _, _ = run_col()
        @test abs(sum(prf_raw .* rho .* dv) / blk_raw - 1) < 2e-2
        @test_throws "rho_liq" run_col(rho[1:end-1])
        # Keep the bulk density and set the melt density to 80 % of the grain density.
        light = rho .* (0.8 ./ (1 .- 0.2 .* phi))
        prf_light, blk_light, _, _, _ = run_col(light)
        @test abs(sum(prf_light .* rho .* dv) / blk_light - 1) < 2e-2
        @test !isapprox(blk_light, blk_raw)
        cfg["orbit"]["obliqua"]["enforce_ec"] = true
        # the caller's arrays are not changed: the radius keeps its CMB value
        r_in = copy(radius)
        power_prf, power_blk, nmk, σ_range, LNk = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc,
                                                                   visc ./ (phi .+ 1e-15), shear, bulk, bulkd,
                                                                   fill(bulk_l, length(rho)), phi, perm, cfg)
        @test radius == r_in
        @test all(isfinite, LNk)
        @test any(σ_range .< 0) && any(σ_range .> 0)
        # strictly dissipative at every non-zero forcing frequency of either sign (a mode clamped by the final
        # passivity backstop would have Im k = 0 exactly and fail here)
        @test all(sign.(σ_range[.!iszero.(σ_range)]) .* imag.(LNk[.!iszero.(σ_range)]) .< 0)
        @test all(imag.(LNk[iszero.(σ_range)]) .== 0)                         # real k at zero frequency
        # pinned whole-column Love numbers (layered profile, 100/1000 m grid): the equilibrium tide and the (2, 2, 1)
        # mode; rtol 1e-8 leaves room for BLAS rounding only
        @test nmk[1] == (2, 0, 0) && nmk[6] == (2, 2, 1)
        @test isapprox(LNk[1], 0.9022678249072711; rtol = 1e-8)
        @test isapprox(LNk[6], 0.8959699791265827 - 0.00045122498298185055im; rtol = 1e-8)
        @test isapprox(power_blk, 131038706.83438176; rtol = 1e-8)
        # The imaginary part sets the tidal power and needs its own relative tolerance.
        @test isapprox(imag(LNk[6]), -0.00045122498298185055; rtol = 1e-6)
        # a non-finite column solution stops the run (finite inputs never reach it: LAPACK refuses Inf/NaN first)
        @test_throws ErrorException Obliqua.check_finite((sol = (finite = false,),), 1e-5, "liquid")
        @test Obliqua.check_finite((sol = (finite = true,),), 1e-5, "liquid")
    end

    @testset "run_tides: melt below porosity_thresh keeps its fraction (Gassmann layers)" begin
        # limit_porosity zeroes only the permeability, so a layer with 0 < phi < porosity_thresh reaches the solver with
        # its melt fraction and is solved as non-porous with the undrained (Gassmann) modulus of its frame, not K_s.
        # Frame from the caller (K_d < K_s at any melt, as the PROTEUS rheology profiles give); elastic, so K_u is one
        # number per layer and the reference can pass it directly.
        interior_json_path = joinpath(RES_DIR, "interior_data", "runtests_mantle.json")
        cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
        o = cfg["orbit"]["obliqua"]
        o["spectrum"] = "adaptive"; o["s_min"] = "none"; o["s_max"] = "none"
        o["module_mushy"] = "none"; o["material_k"] = "elastic"; o["enforce_ec"] = false
        o["module_solid"] = "solid1d-mush-relax"; o["module_fluid"] = "fluid1d-relax"
        o["interfaces"] = visc_interfaces(1e30, 1e30); o["m"] = [0, 2]
        o["solid"]["dr_min"] = 100; o["solid"]["dr_max"] = 1000
        thr = 0.03; o["solid"]["porosity_thresh"] = thr
        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)
        N = length(rho); kl = fill(1e9, N)
        dv = 4π / 3 .* (radius[2:end] .^ 3 .- radius[1:end-1] .^ 3)
        perm, phi_l = Obliqua.interior.limit_porosity(Obliqua.interior.get_permeability(phi, cfg), copy(phi), cfg)
        sub = findall(0 .< phi .< thr)
        @test length(sub) == 2                                   # two such layers (phi 1.3e-4 and 8.3e-3)
        @test phi_l == phi                                       # the melt fraction is not zeroed
        @test all(iszero, perm[phi .< thr]) && all(perm[phi .>= thr] .> 0)
        bulkd = bulk .* (1 .- phi ./ 0.9)                        # Nur-type frame, v_c = 0.9
        Ku(b, bd, p, idx) = [real(CMN1.gassmann(complex(bd[i]), complex(b[i]), 1e9, p[i])) for i in idx]
        @test all(bulkd[sub] .< Ku(bulk, bulkd, phi, sub) .< bulk[sub])   # undrained: between frame and grain
        ζ = visc ./ (ifelse.(phi .< thr, 0.0, phi) .+ 1e-15)
        col(p, b, bd, k) = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, ζ, shear, b, bd, kl,
                                             p, k, cfg)
        # reference: the same layers passed as non-porous with bulk = bulkd = K_u; former behaviour: phi zeroed (K_s)
        function as_nonporous(b, bd, p, idx; undrained = true)
            pR = copy(p); bR = copy(b); bdR = copy(bd)
            if undrained
                bR[idx] .= bdR[idx] .= Ku(b, bd, p, idx)
            end
            pR[idx] .= 0
            return pR, bR, bdR
        end
        new = col(phi_l, bulk, bulkd, perm)
        ref = col(as_nonporous(bulk, bulkd, phi, sub)..., perm)
        old = col(as_nonporous(bulk, bulkd, phi, sub; undrained = false)..., perm)
        @test isapprox(new[5], ref[5]; rtol = 1e-12) && isapprox(new[2], ref[2]; rtol = 1e-12)
        # discriminating: K_s instead of K_u moves k(2,2,1) by 7e-4 of Im k
        dk(a, b) = (i = findfirst(==((2, 2, 1)), b[3]); abs(a[5][i] - b[5][i]) / abs(imag(b[5][i])))
        @test dk(old, ref) > 3e-4
        nz = .!iszero.(new[4])
        @test all(sign.(new[4][nz]) .* imag.(new[5][nz]) .< 0)                 # passive
        @test abs(sum(new[1] .* rho .* dv) / new[2] - 1) < 2e-3                 # closure as with K_s (5e-4)
        # continuity at the threshold: just below layer 2's melt fraction the layer is porous with its own permeability.
        # It is undrained at the tidal frequency, so k is within 1e-5 of the Gassmann layer; K_s is 7e-4 off.
        o["solid"]["porosity_thresh"] = 0.008
        perm8, _ = Obliqua.interior.limit_porosity(Obliqua.interior.get_permeability(phi, cfg), copy(phi), cfg)
        porous = col(phi, bulk, bulkd, perm8)
        @test dk(new, porous) < 5e-5
        @test dk(old, porous) > 3e-4

        # solid1d-mush: a mush layer (top of the solid segment) below the threshold gets the same treatment
        o["solid"]["porosity_thresh"] = thr
        o["module_solid"] = "solid1d-mush"; o["module_fluid"] = "fluid0d"
        o["interfaces"] = visc_interfaces(5e13, 5e5)
        phiS = copy(phi); phiS[8] = 0.01                         # layer 8: top of the solid segment
        bdS = bulk .* (1 .- phiS ./ 0.9)
        permS, _ = Obliqua.interior.limit_porosity(Obliqua.interior.get_permeability(phiS, cfg), copy(phiS), cfg)
        newS = col(phiS, bulk, bdS, permS)
        refS = col(as_nonporous(bulk, bdS, phiS, [8])..., permS)
        oldS = col(as_nonporous(bulk, bdS, phiS, [8]; undrained = false)..., permS)
        @test isapprox(newS[5], refS[5]; rtol = 1e-12) && isapprox(newS[2], refS[2]; rtol = 1e-12)
        @test dk(oldS, refS) > 3e-4                              # 4.4e-4
    end

    @testset "run_tides: zero-frequency switch stays local" begin
        # solid - fluid - solid column with the segment models: the zero-frequency mode switches solid1d-relax to the
        # equilibrium model for that mode only. Formerly the switch survived the fluid segment and changed the first
        # m = 2 mode of the upper solid segment (k by 1e-6 relative), so the m = 2 modes depended on the m = 0 modes.
        interior_json_path = joinpath(RES_DIR, "interior_data", "runtests_mantle.json")
        cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
        cfg["orbit"]["obliqua"]["spectrum"] = "adaptive"
        cfg["orbit"]["obliqua"]["s_min"] = "none"
        cfg["orbit"]["obliqua"]["s_max"] = "none"
        cfg["orbit"]["obliqua"]["module_mushy"] = "none"
        cfg["orbit"]["obliqua"]["material_k"] = "andrade"
        cfg["orbit"]["obliqua"]["module_solid"] = "solid1d-relax"
        cfg["orbit"]["obliqua"]["module_fluid"] = "fluid0d"
        omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
            load.load_interior_mush_full(interior_json_path, false)
        perm = Obliqua.interior.get_permeability(phi, cfg)
        perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
        bulkd = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)
        N = length(rho)
        v2 = copy(visc); v2[end-9:end] .= 1e20; v2[div(N, 2):div(N, 2)+10] .= 1e3   # melt band under a solid lid
        run_m(m) = (cfg["orbit"]["obliqua"]["m"] = m;
                    Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, v2, v2 ./ (phi .+ 1e-15), shear,
                                      bulk, bulkd, fill(1e9, N), phi, perm, cfg))
        a = run_m([2]); b = run_m([2, 0])
        @test b[3][1:6] == a[3] && b[3][7] == (2, 0, 0)          # the m = 2 modes come first, then sigma = 0
        @test b[5][1:6] == a[5]                                  # identical, not only close
        @test b[5][7] isa ComplexF64 && imag(b[5][7]) == 0       # the equilibrium mode itself: real k
    end
end
