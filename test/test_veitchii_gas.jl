using Test
using LinearAlgebra
using Obliqua
using Obliqua.constants

# Tests of the gas class of the Veitchii column (src/veitchii/gas.jl): a hydrostatic ideal-gas piece on a rigid
# ground (a stiff homogeneous interior), against
#   1. the background: the monotone interpolant (SciPy's PCHIP) and the exact radius of an isothermal column;
#   2. the gas law: its adiabatic and isothermal limits, the node matrix against the inviscid class (σ_C = 0, no
#      centrifugal term) and the centrifugal term ρ δ U of the radial momentum row;
#   3. the Python prototype of the gas column (Paper 3; DOP853 from the top, rtol 1e-11, same equations and boundary
#      conditions, drag on the radial motion as well) on isothermal (Earth-like, steam-like) and smooth
#      non-isothermal columns, both relaxation laws: pressure and potential at the ground;
#   4. fourth-order convergence, the energy balance (dissipation plus the energy through the top equals the tidal
#      work of the Love number at R), the radiative damping against its own quadrature, the σ -> -σ symmetry and the
#      static limit k / k_g = 1 + (2n+1) H / R + O((H / R)^2);
#   5. argument checks.

const GF = Obliqua.Veitchii
const R_G = 6.371e6
const GS = 9.81
const RHO_I = 3GS / (4π * G * R_G)            # interior density with g = 9.81 m s^-2 at R

"""Stiff homogeneous interior (μ = 1e22 Pa): its ground moves by ~1e-13 of the gas at the top."""
function stiff_interior(σ; Nl = 10, μ = 1e22)
    r = collect(range(0.1R_G, R_G, length = Nl + 1))
    return GF.face_spec(σ, r, fill(RHO_I, Nl), fill(1e30, Nl), fill(ComplexF64(μ), Nl), fill(ComplexF64(μ), Nl),
                        fill(ComplexF64(μ), Nl), fill(μ, Nl), 1.0, zeros(Nl), zeros(Nl), 4π / 3 * (0.1R_G)^3 * RHO_I,
                        RHO_I, ComplexF64(μ), ComplexF64(μ); σ_R = 0.0, dr_min = 300000, dr_max = 300001,
                        core = "solid", porosity_thresh = 1.0, visc_fluid = 1e8, profile = :interpolated)
end
const GM_G = G * stiff_interior(1e-4).M_tot

"""Gas profile and the Lamb frequency (Γ1 g H Λ)^1/2 / R of its ground: isothermal Earth-like or steam-like, or the
smooth column T = 200 + 100 exp(-x/2) K with ∇ = -dlnT/dx."""
function gas_case(name::Symbol; cent = 0.0)
    if name === :smooth
        x = collect(range(0, 40, length = 8001)); T = 200 .+ 100 .* exp.(-x ./ 2); nab = 50 .* exp.(-x ./ 2) ./ T
        Rs, g1, ps = 287.0, 1.4, 1e5
    else
        Ts, Rs, g1, ps = name === :earth ? (250.0, 287.0, 1.4, 1e5) : (1500.0, 461.5, 1.3, 2.6e7)
        x = collect(range(0, 60, length = 601)); T = fill(Ts, 601); nab = zeros(601)
    end
    gp = GF.gas_profile(ps .* exp.(-x), T; Rs = Rs, Γ1 = g1, nabla = nab, R = R_G, GM = GM_G, cent = cent)
    return gp, sqrt(g1 * Rs * T[1] * 6) / R_G
end

gas_column(gp, σ, σL; law = :fixed_p, per_H = 20, x_top = 15.0, σ_Rr = 0.05σL) =
    GF.with_gas(stiff_interior(σ), gp; σ_C = 0.1σL, σ_R = 0.05σL, σ_Rr = σ_Rr, law = law, x_top = x_top, per_H = per_H)

reldiff(a, b) = abs(a - b) / abs(b)

@testset "veitchii gas" begin

    @testset "background: interpolant and hydrostatic radius" begin
        # SciPy PchipInterpolator on x = (0, 1, 2, 4, 5), y = (0, 1, 1.5, 1.4, 3): values and slopes (a local maximum
        # at x = 2 and a sign change of the slope at x = 4, where the end and extremum rules act)
        f = GF.Pchip([0.0, 1, 2, 4, 5], [0.0, 1, 1.5, 1.4, 3])
        @test f.d ≈ [1.25, 2 / 3, 0.0, 0.0, 2.15] atol = 1e-14
        @test [f(t) for t in (0.3, 1.7, 2.5, 4.6)] ≈ [0.35775, 1.434, 1.484375, 2.1272] rtol = 1e-14
        # the interpolant stays within the data between a maximum and a minimum (no overshoot)
        @test all(1.4 - 1e-15 <= f(t) <= 1.5 + 1e-15 for t in range(2, 4, length = 41))
        # isothermal column under GM / r^2: 1/r = 1/R - Rs T x / GM, here 110 km up at x = 15 (H = 7.3 km)
        gp, _ = gas_case(:earth)
        for x in (0.05, 7.31, 15.0, 59.9)
            @test reldiff(GF.gas_radius(gp, x), 1 / (1 / R_G - 287.0 * 250.0 * x / GM_G)) < 1e-12
            @test abs(GF.gas_x(gp, GF.gas_radius(gp, x)) - x) < 1e-10
        end
        b = GF.gas_background(gp, 15.0)
        @test b.ρ ≈ 1e5 * exp(-15) / (287.0 * 250.0) rtol = 1e-14
        @test b.H ≈ 287.0 * 250.0 / (GM_G / b.r^2) rtol = 1e-14
        # the centrifugal term lowers the net gravity, so the column is taller: dr/dx = H grows as a falls
        gc, _ = gas_case(:earth; cent = 1.9e-7)
        bc = GF.gas_background(gc, 15.0)
        @test bc.a ≈ GM_G / bc.r^2 - 1.9e-7 * bc.r rtol = 1e-14
        @test bc.r > b.r + 1000 && bc.δ ≈ -3 * 1.9e-7
    end

    @testset "gas law and node matrix" begin
        gp, σL = gas_case(:smooth)
        b = GF.gas_background(gp, 1.0); σ = σL
        Γp = b.Γ1 * b.p0
        # no cooling: the adiabatic modulus Γ1 p0, no source, for both laws
        for law in (:fixed_p, :eulerian)
            K, SU = GF.gas_law(b, σ, 0.0, law)
            @test K ≈ Γp rtol = 1e-14
            @test iszero(SU)
        end
        # fast cooling at fixed pressure: K -> Γ1 p0 / (Γ1 (1 - ∇)); Eulerian: K -> p0, S_U -> p0 dlnT/dr
        Kp, _ = GF.gas_law(b, σ, 1e9σ, :fixed_p); KE, SE = GF.gas_law(b, σ, 1e9σ, :eulerian)
        @test real(Kp) ≈ b.p0 / (1 - b.∇) rtol = 1e-8
        @test real(KE) ≈ b.p0 rtol = 1e-8
        @test real(SE) ≈ -b.p0 * b.∇ / b.H rtol = 1e-8
        # the two limits differ by 1 / (1 - ∇) = 1.1 here, far above the tolerance
        @test abs(real(Kp) / real(KE) - 1) > 0.05
        # passivity: Im K >= 0 for σ > 0 at every cooling rate (the gas absorbs work)
        @test all(imag(GF.gas_law(b, σ, s * σ, law)[1]) >= 0
                  for s in (1e-3, 0.1, 1.0, 10.0), law in (:fixed_p, :eulerian))
        # σ_C = 0 and no centrifugal term: the node matrix of the inviscid class with K = Γ1 p0 and g = a
        fs = gas_column(gp, σ, σL)
        gc0 = GF.GasColumn(gp, x -> 0.0, 0.05σL, 0.0, :fixed_p, 15.0)
        sc = fs.scales; r = b.r; ωs = σ / sc.ω0
        mt = GF.gas_at(gc0, r, σ)
        ref = GF.MaterialAt(b.ρ, b.a, 0.0im, Γp, Γp, 0.0im, 0.0, 0.0, 0.0, 0.0, 0.0, 0.05σL, 0.0)
        Ag = GF.node_matrix(mt, r, :inviscid, ωs, 2, sc; inertial_terms = true)
        Ai = GF.node_matrix(ref, r, :inviscid, ωs, 2, sc; inertial_terms = true)
        @test Ag ≈ Ai rtol = 1e-13
        # the centrifugal term adds ρ δ U to the X row only (δ = -3c), here 0.1 % of that entry
        gpc, _ = gas_case(:smooth; cent = 1.9e-7)
        gcc = GF.GasColumn(gpc, x -> 0.0, 0.05σL, 0.0, :fixed_p, 15.0)
        mc = GF.gas_at(gcc, r, σ)
        Ac = GF.node_matrix(mc, r, :inviscid, ωs, 2, sc; inertial_terms = true)
        Ar = GF.node_matrix(mc.base, r, :inviscid, ωs, 2, sc; inertial_terms = true)
        D = Ac .- Ar
        @test D[3, 1] ≈ sc.R0 * mc.ρ * (-3 * 1.9e-7) * sc.Sd[1] / sc.Sd[3] rtol = 1e-12
        @test count(!iszero, D) == 1
        @test abs(D[3, 1]) > 5e-4 * abs(Ar[3, 1])
    end

    @testset "gas column against the prototype" begin
        # (case, σ / σ_L, law, prototype δp_s / ρ_s, prototype k_g, tolerance on k_g). The prototype's radius comes from
        # a trapezoidal sum over the levels; on the smooth column its k_g moves by 1.8e-4 between 2001 and 8001 levels
        # (a 5 cm shift of the top), so k_g is compared there at the remaining 3e-5. The ratio does not feel it (4e-9).
        refs = ((:earth, 0.5, :fixed_p, 1.1214998693725384 - 0.39498202824630174im,
                 0.00017087429127737863 - 6.000159409514807e-5im, 1e-6),
                (:earth, 1.5, :fixed_p, -0.5426937386106429 - 0.03804070457563437im,
                 -8.217213129690926e-5 - 5.7868622036785e-6im, 1e-6),
                (:steam, 1.5, :fixed_p, -0.597967850038113 - 0.03780712611334538im,
                 -0.002386083665964489 - 0.00015749090834334063im, 1e-6),
                (:smooth, 0.5, :fixed_p, 1.255417584765186 - 0.2650014228646288im,
                 0.00015944153229474622 - 3.3554918531328944e-5im, 3e-5),
                (:smooth, 0.5, :eulerian, 1.266899846418061 - 0.31305283519558785im,
                 0.0001608949993008313 - 3.963796513128387e-5im, 3e-5),
                (:smooth, 1.5, :eulerian, -0.4993518942201534 - 0.03096664210850492im,
                 -6.293022959569239e-5 - 3.92611109953528e-6im, 3e-5))
        for (name, f, law, ratio, kg, tk) in refs
            gp, σL = gas_case(name)
            c = gas_column(gp, f * σL, σL; law = law)
            s = GF.gas_surface(c, GF.face_solve(c, 2; cell_rule = :simpson))
            @test reldiff(s.ratio, ratio) < 1e-7
            @test reldiff(s.k_g, kg) < tk
        end
        # discrimination: the two laws differ by 5 % on the smooth column; drag on the tangential motion only (σ_Rr = 0)
        # moves the steam column's ratio by 1.3e-5, both far above the tolerance of 1e-7
        gp, σL = gas_case(:smooth)
        sp, sE = (GF.gas_surface(c, GF.face_solve(c, 2; cell_rule = :simpson))
                  for c in (gas_column(gp, 0.5σL, σL), gas_column(gp, 0.5σL, σL; law = :eulerian)))
        @test reldiff(sp.ratio, sE.ratio) > 0.01
        gs, σs = gas_case(:steam)
        c0 = gas_column(gs, 1.5σs, σs; σ_Rr = 0.0)
        @test reldiff(GF.gas_surface(c0, GF.face_solve(c0, 2; cell_rule = :simpson)).ratio,
                      -0.597967850038113 - 0.03780712611334538im) > 3e-6
        # the production rule (slaved) builds the same gas cells
        c = gas_column(gs, 1.5σs, σs)
        @test GF.face_solve(c, 2; cell_rule = :slaved).k ≈ GF.face_solve(c, 2; cell_rule = :simpson).k rtol = 1e-12
    end

    @testset "convergence, energy, symmetry and the static limit" begin
        gp, σL = gas_case(:earth)
        ratio = 1.1214998693725384 - 0.39498202824630174im           # prototype, σ = 0.5 σ_L
        e10, e20 = (reldiff(GF.gas_surface(c, GF.face_solve(c, 2; cell_rule = :simpson)).ratio, ratio)
                    for c in (gas_column(gp, 0.5σL, σL; per_H = 10), gas_column(gp, 0.5σL, σL; per_H = 20)))
        @test e10 / e20 > 10                                       # fourth order: 16 (measured 16.1)
        for f in (0.5, 1.5)
            c = gas_column(gp, f * σL, σL)
            col = GF.face_solve_column(c; n = 2, cell_rule = :simpson)
            s = GF.gas_surface(c, col.sol)
            # dissipation in the column plus the energy through the top = tidal work of k at R (rounding)
            @test abs((col.heating.P_total + s.F_top) / col.P_tide - 1) < 1e-10
            # radiative damping against Simpson's rule on (ω/2) Im K |∇·u|^2 r^2 (law :fixed_p, S_U = 0)
            fg = c.grid; ω = c.σ; ig = s.i_ground; Sd = c.scales.Sd
            d(mt, X, r) = 0.5ω * imag(mt.Ks) * abs2(X / mt.Ks) * r^2
            function rad_cell(i)
                rm = 0.5(fg.r[i] + fg.r[i+1])
                Xm = Sd[3] * GF.cell_stage(GF.GasCell(), c, col.sol, i, col.sol.chain)[3]
                return (fg.r[i+1] - fg.r[i]) / 6 * (d(c.mat[i], col.sol.y[3, i], fg.r[i]) +
                                                    4d(GF.gas_at(c.gas, rm, ω), Xm, rm) +
                                                    d(c.mat[i+1], col.sol.y[3, i+1], fg.r[i+1]))
            end
            rad = sum(rad_cell, ig:length(fg.r)-1)
            bulk = sum(col.heating.bulk .* 4π / 3 .* diff(col.heating.r_cells .^ 3))
            @test abs(bulk / rad - 1) < 1e-6
            @test col.passive && imag(col.k) < 0
        end
        # below the Lamb frequency the wave carries 0.9 % of the tidal work through the top: the balance needs it
        c = gas_column(gp, 0.5σL, σL); col = GF.face_solve_column(c; n = 2, cell_rule = :simpson)
        @test GF.gas_surface(c, col.sol).F_top / col.P_tide > 1e-3
        # σ -> -σ: the conjugate response (real rates)
        for f in (0.7, 2.0)
            k1 = GF.face_solve(gas_column(gp, f * σL, σL), 2; cell_rule = :simpson).k
            k2 = GF.face_solve(gas_column(gp, -f * σL, σL), 2; cell_rule = :simpson).k
            @test abs(k2 - conj(k1)) < 1e-12 * abs(k1)
        end
        # static limit (σ = 0.003 σ_L): δp_s -> ρ_s Φ_T, and the external Love number exceeds the ground potential by
        # the height of the air mass, k / k_g - 1 = (2n+1) H / R (1 + O(H / R)): measured 1.010 (Earth-like) and 1.113
        # (steam-like, ten times H / R) times (2n+1) H / R; n H / R or (n+1) H / R would give 0.4 or 0.6
        coef = Float64[]; hr = Float64[]
        for name in (:earth, :steam)
            g2, s2 = gas_case(name)
            c2 = gas_column(g2, 0.003s2, s2)
            sol = GF.face_solve(c2, 2; cell_rule = :simpson); s = GF.gas_surface(c2, sol)
            HR = GF.gas_background(g2, 0.0).H / R_G
            push!(coef, real(sol.k / s.k_g - 1) / (5HR)); push!(hr, HR)
            @test abs(real(s.ratio) - 1) < 5HR
        end
        @test abs(coef[1] - 1) < 0.02
        @test 0.7 < ((coef[2] - 1) / hr[2]) / ((coef[1] - 1) / hr[1]) < 1.4     # the departure scales with H / R
    end

    @testset "argument checks" begin
        gp, σL = gas_case(:earth)
        fs = stiff_interior(σL)
        @test_throws ArgumentError GF.with_gas(GF.with_gas(fs, gp), gp)                    # one gas piece
        @test_throws ArgumentError GF.with_gas(fs, gp; x_top = 61.0)                        # above the profile
        @test_throws ArgumentError GF.with_gas(fs, gp; law = :isothermal)
        @test_throws ArgumentError GF.with_gas(fs, gp; σ_C = -1e-5)                         # active gas
        @test_throws ArgumentError GF.with_gas(fs, gp; σ_Rr = -1e-5)
        x = collect(range(0, 10, length = 11))
        g2 = GF.gas_profile(1e5 .* exp.(-x), fill(250.0, 11); Rs = 287.0, Γ1 = 1.4, R = 1.01R_G, GM = GM_G)
        @test_throws ArgumentError GF.with_gas(fs, g2)                                      # ground != column top
        @test_throws ArgumentError GF.gas_profile(1e5 .* exp.(x), fill(250.0, 11); Rs = 287.0, Γ1 = 1.4, R = R_G,
                                                  GM = GM_G)                                # p increasing
        @test_throws ArgumentError GF.gas_profile(1e5 .* exp.(-x), fill(250.0, 11); Rs = 287.0, Γ1 = 1.0, R = R_G,
                                                  GM = GM_G)                                # Γ1 = 1
        @test_throws ArgumentError GF.gas_profile(1e5 .* exp.(-x), fill(250.0, 11); Rs = 287.0, Γ1 = 1.4, R = R_G,
                                                  GM = GM_G, cent = GM_G / R_G^3)           # no net gravity
        @test_throws ArgumentError GF.gas_surface(fs, GF.face_solve(fs, 2))                # no gas piece
        @test_throws ArgumentError GF.gas_x(gp, 0.5R_G)
    end
end
