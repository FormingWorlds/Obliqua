const TIER = :integration

using Test
using LinearAlgebra
using Obliqua
using Obliqua.constants

# Tests of the gas class of the Veitchii column (src/veitchii/gas.jl): a hydrostatic ideal-gas piece on a rigid
# ground (a stiff homogeneous interior), against
#   1. the background: the monotone interpolant (SciPy's PCHIP), the exact radius of an isothermal column of
#      negligible mass, the gas mass below r and Poisson's equation for the gravity a(r) that includes it;
#   2. the gas law: its adiabatic and isothermal limits, the node matrix against the inviscid class (σ_C = 0, no
#      centrifugal term) and the centrifugal term ρ δ U of the radial momentum row;
#   3. the Python prototype of the gas column (Paper 3; self-gravitating background, DOP853 from the top, rtol 1e-11,
#      same equations and boundary conditions, drag on the radial motion as well) on isothermal (Earth-like,
#      steam-like) and smooth non-isothermal columns, both relaxation laws: pressure and potential at the ground;
#   4. fourth-order convergence, the energy balance (dissipation plus the energy through the top equals the tidal
#      work of the Love number at R), the radiative damping against its own quadrature, the σ -> -σ symmetry and the
#      static limit k / k_g = 1 + (2n+1) H / R + O((H / R)^2);
#   5. the sweep with gap right-hand sides against a dense solve;
#   6. thermal forcing (heating J(x), ground flux Q_s) against the prototype (julia_refs_thermal.py), the potential
#      against Poisson's equation (Green's function of the column's own mass redistribution), the lift of the gas at
#      the ground, superposition with the tide, the energy balance with the work of the heating and σ -> -σ;
#   7. the rotating chain (traditional approximation) with the radiation condition of the whole chain block, against
#      a Python reference with a top per Hough mode (tide and heating), the height of the top; the full Coriolis
#      force against the reference with the non-traditional terms (also at low frequency) and through the energy
#      balance; Ω -> 0;
#   8. argument checks;
#   9. the slaved gas against the full rule on a grid that resolves the ground layer, the first-order layer rows of an
#      end cell against the exact layer of a rotating frame; the heated gas at low frequency against the linear law of
#      Im k_J (Psi~ stored, rows equilibrated) and the physical Psi of the output.

const GF = Obliqua.Veitchii
const R_G = 6.371e6
const GS = 9.81
const RHO_I = 3GS / (4π * G * R_G)            # interior density with g = 9.81 m s^-2 at R

"""Stiff homogeneous interior (μ = 1e22 Pa) of radius R with g = 9.81 m s^-2 at R: its ground moves by ~1e-13 of the
gas at the top."""
function stiff_interior(σ; Nl = 10, μ = 1e22, R = R_G)
    r = collect(range(0.1R, R, length = Nl + 1)); ρ = 3GS / (4π * G * R); dr = round(Int, 300000 * R / R_G)
    return GF.face_spec(σ, r, fill(ρ, Nl), fill(1e30, Nl), fill(ComplexF64(μ), Nl), fill(ComplexF64(μ), Nl),
                        fill(ComplexF64(μ), Nl), fill(μ, Nl), 1.0, zeros(Nl), zeros(Nl), 4π / 3 * (0.1R)^3 * ρ,
                        ρ, ComplexF64(μ), ComplexF64(μ); σ_R = 0.0, dr_min = dr, dr_max = dr + 1,
                        core = "solid", porosity_thresh = 1.0, visc_fluid = 1e8, profile = :interpolated)
end
const GM_G = G * stiff_interior(1e-4).M_tot

"""Gas profile and the Lamb frequency (Γ1 g H Λ)^1/2 / R of its ground: isothermal Earth-like or steam-like, or the
smooth column T = 200 + 100 exp(-x/2) K with ∇ = -dlnT/dx."""
function gas_case(name::Symbol; cent = 0.0, R = R_G)
    if name === :smooth
        x = collect(range(0, 40, length = 8001)); T = 200 .+ 100 .* exp.(-x ./ 2); nab = 50 .* exp.(-x ./ 2) ./ T
        Rs, g1, ps = 287.0, 1.4, 1e5
    else
        Ts, Rs, g1, ps = name === :earth ? (250.0, 287.0, 1.4, 1e5) : (1500.0, 461.5, 1.3, 2.6e7)
        x = collect(range(0, 60, length = 601)); T = fill(Ts, 601); nab = zeros(601)
    end
    GM = R == R_G ? GM_G : G * stiff_interior(1e-4; R = R).M_tot
    gp = GF.gas_profile(ps .* exp.(-x), T; Rs = Rs, Γ1 = g1, nabla = nab, R = R, GM = GM, cent = cent)
    return gp, sqrt(g1 * Rs * T[1] * 6) / R
end

gas_column(gp, σ, σL; law = :fixed_p, per_H = 20, x_top = 15.0, σ_Rr = 0.05σL) =
    GF.with_gas(stiff_interior(σ), gp; σ_C = 0.1σL, σ_R = 0.05σL, σ_Rr = σ_Rr, law = law, x_top = x_top, per_H = per_H)

reldiff(a, b) = abs(a - b) / abs(b)

"""Physical state (U, Phi, X, Psi per degree) of the stored state z (U, Phi, D, Psi) at gas radius r of column c."""
gas_phys(c, r, z, ch) = GF.physical(GF.point_vars(:inviscid, GF.gas_at(c.gas, r, c.σ), ch, c.scales), z)

@testset "veitchii gas" begin

    @testset "background: interpolant and hydrostatic radius" begin
        # SciPy PchipInterpolator on x = (0, 1, 2, 4, 5), y = (0, 1, 1.5, 1.4, 3): values and slopes (a local maximum
        # at x = 2 and a sign change of the slope at x = 4, where the end and extremum rules act)
        f = GF.Pchip([0.0, 1, 2, 4, 5], [0.0, 1, 1.5, 1.4, 3])
        @test f.d ≈ [1.25, 2 / 3, 0.0, 0.0, 2.15] atol = 1e-14
        @test [f(t) for t in (0.3, 1.7, 2.5, 4.6)] ≈ [0.35775, 1.434, 1.484375, 2.1272] rtol = 1e-14
        # the interpolant stays within the data between a maximum and a minimum (no overshoot)
        @test all(1.4 - 1e-15 <= f(t) <= 1.5 + 1e-15 for t in range(2, 4, length = 41))
        # isothermal column of negligible mass (p_s = 1 Pa, 9e-12 of the planet) under GM / r^2:
        # 1/r = 1/R - Rs T x / GM, here 110 km up at x = 15 (H = 7.3 km)
        x1 = collect(range(0, 60, length = 601))
        g1 = GF.gas_profile(exp.(-x1), fill(250.0, 601); Rs = 287.0, Γ1 = 1.4, R = R_G, GM = GM_G)
        gp, _ = gas_case(:earth)
        for x in (0.05, 7.31, 15.0, 59.9)
            @test reldiff(GF.gas_radius(g1, x), 1 / (1 / R_G - 287.0 * 250.0 * x / GM_G)) < 1e-12
            @test abs(GF.gas_x(gp, GF.gas_radius(gp, x)) - x) < 1e-10
        end
        # the gas mass below r: m' = 4π r^2 p / a in x against Simpson's rule on the background (measured 4e-15), and
        # the column mass against the thin-shell estimate 4πR² p_s / g_s (1 + 4H/R) (0.6 % of the 4H/R part)
        q(t) = (b = GF.gas_background(gp, t); 4π * b.r^2 * b.p0 / b.a)
        xq = range(0, 15, length = 3001)
        mq = step(xq) / 3 * (q(xq[1]) + q(xq[end]) + 4sum(q, xq[2:2:end-1]) + 2sum(q, xq[3:2:end-2]))
        @test reldiff(GF.gas_mass(gp, 15.0), mq) < 1e-10
        gs0 = GM_G / R_G^2; Hs = 287.0 * 250.0 / gs0
        @test abs((gp.m[end] / (4π * R_G^2 * 1e5 / gs0) - 1) / (4Hs / R_G) - 1) < 1e-2
        b = GF.gas_background(gp, 15.0)
        @test b.ρ ≈ 1e5 * exp(-15) / (287.0 * 250.0) rtol = 1e-14
        @test b.H ≈ 287.0 * 250.0 / ((GM_G + G * GF.gas_mass(gp, 15.0)) / b.r^2) rtol = 1e-14
        # the centrifugal term lowers the net gravity, so the column is taller: dr/dx = H grows as a falls
        gc, _ = gas_case(:earth; cent = 1.9e-7)
        bc = GF.gas_background(gc, 15.0)
        @test bc.a ≈ (GM_G + G * GF.gas_mass(gc, 15.0)) / bc.r^2 - 1.9e-7 * bc.r rtol = 1e-14
        @test bc.r > b.r + 1000 && bc.δ ≈ -3 * 1.9e-7
        # Poisson's equation for the background, which the equations of motion assume: a' = 4πGρ - 2a/r - 3c from
        # differences of a(x) and r(x) (measured 9e-9 of 2a/r); a(r) without the gas mass misses 4πGρ, at x = 0.05
        # 1e-2 (steam) and 4e-4 (Earth-like) of 2a/r
        for (name, cent) in ((:steam, 0.0), (:earth, 1.9e-7)), x in (0.05, 2.03, 7.5)
            gq, _ = gas_case(name; cent = cent); bq = GF.gas_background(gq, x)
            d4(f) = (h = 1e-3; (-f(x + 2h) + 8f(x + h) - 8f(x - h) + f(x - 2h)) / (12h))
            ap = d4(t -> GF.gas_background(gq, t).a) / d4(t -> GF.gas_radius(gq, t))
            @test abs(ap - (4π * G * bq.ρ - 2bq.a / bq.r - 3cent)) < 1e-7 * 2bq.a / bq.r
            x == 0.05 && @test 4π * G * bq.ρ > 1e-4 * 2bq.a / bq.r
        end
    end

    @testset "default ∇: the profile's own temperature gradient" begin
        # T = 200 + 100 exp(-x/2) K on 31 levels: the default ∇ is dlnT/dlnp of the T interpolant at every x, so
        # ∇RT = ∇ and, as the temperature relaxes (σ / σ_C = 1e-7), Q_b keeps only its part of order σ / σ_C (at most
        # 2.9e-8 ρ/H here). Second-order differences of the levels left ∇RT - ∇ up to 1.3e-2 and Q_b -> (ρ/H)(∇RT - ∇).
        x = collect(range(0, 20, length = 31)); T = 200 .+ 100 .* exp.(-x ./ 2); ts = range(0.0, 15.0, length = 3001)
        gd = GF.gas_profile(1e5 .* exp.(-x), T; Rs = 287.0, Γ1 = 1.4, R = R_G, GM = GM_G)
        bs = [GF.gas_background(gd, t) for t in ts]
        @test maximum(b -> abs(b.∇RT - b.∇), bs) < 1e-15
        @test maximum(b -> abs(GF.gas_buoyancy(b, 1e-12, 1e-5)) / (b.ρ / b.H), bs) < 4e-8
        # a composition gradient stays a buoyancy: Rs = 287 (1 + 0.1 tanh((x - 5)/2)) on 301 levels, ∇RT - ∇ against
        # the exact dlnRs/dlnp (measured 1.9e-5, the old default 1.8e-3; 5e-2 at x = 5, which ∇ = ∇RT would remove)
        x = collect(range(0, 20, length = 301)); T = 200 .+ 100 .* exp.(-x ./ 2)
        Rx(t) = 287 * (1 + 0.1tanh((t - 5) / 2))
        gc = GF.gas_profile(1e5 .* exp.(-x), T; Rs = Rx.(x), Γ1 = 1.4, R = R_G, GM = GM_G)
        dlnR(t) = -0.05sech((t - 5) / 2)^2 / (1 + 0.1tanh((t - 5) / 2))
        @test maximum(t -> (b = GF.gas_background(gc, t); abs(b.∇RT - b.∇ - dlnR(t))), ts) < 1e-4
        @test abs(dlnR(5.0)) > 100 * 1e-4
        # k_J at 1e-11 rad/s under the heating J(x) of the 31-level profile against 8001 levels over x in [0, 40], both
        # with the default ∇ (measured 6.2e-4); the old default moved it by 1.0, and the analytic ∇ of
        # gas_case(:smooth), 3.5e-7 off its interpolant slope, by 0.26
        σL = sqrt(1.4 * 287.0 * 300.0 * 6) / R_G
        J(x) = 1e-2 * exp(-0.3x) * (1 + 0.5exp(-x))
        kJ(g) = GF.face_solve(gas_column(g, 1e-11, σL), 2; degrees = [2], forced = Int[], heating = (J = J,)).ks[1]
        xf = collect(range(0, 40, length = 8001))
        gf = GF.gas_profile(1e5 .* exp.(-xf), 200 .+ 100 .* exp.(-xf ./ 2); Rs = 287.0, Γ1 = 1.4, R = R_G, GM = GM_G)
        @test reldiff(kJ(gd), kJ(gf)) < 1.5e-3
    end

    @testset "gas nodes on the profile levels" begin
        # uneven levels: every level below x_top is a node, each gap is cut evenly into the fewest cells no wider than
        # 1 / per_H (1 + 2 + 1 + 5 + 4), and the level 1e-12 below x_top adds no cell; at least two cells in all
        xl = [0.0, 0.13, 0.5, 0.52, 1.7, 2.6 - 1e-12, 3.0, 4.0]
        gl = GF.gas_profile(1e5 .* exp.(-xl), 250 .+ 10 .* xl; Rs = 287.0, Γ1 = 1.4, R = R_G, GM = GM_G)
        xs = GF.gas_nodes(gl, 2.6, 4)
        @test xs[1] == 0 && xs[end] == 2.6 && length(xs) == 14
        @test all(minimum(abs.(xs .- l)) < 1e-14 for l in gl.x[1:5])
        @test maximum(diff(xs)) <= 1 / 4 + 1e-14
        @test length(GF.gas_nodes(gl, 0.1, 4)) == 3
        c = GF.with_gas(stiff_interior(1e-4), gl; x_top = 2.6, per_H = 4)
        ig = findfirst(i -> c.pieces[c.grid.piece[i]].cls === :gas, eachindex(c.grid.r))
        @test c.grid.r[ig:end] ≈ [GF.gas_radius(gl, x) for x in xs] rtol = 1e-15
        # levels 0.1 apart at 20 per unit x: two cells per gap, not three from the rounding of 0.1 * 20
        @test length(GF.gas_nodes(gas_case(:earth)[1], 15.0, 20)) == 301
        # tidal ratio at 0.5 σ_L of T = 200 + 100 exp(-x/2) K on 31 levels (0.67 apart) at 20 nodes per unit x against
        # 160 (measured 4.1e-10; evenly spaced nodes, with the kinks of the interpolants inside cells, 1.6e-8)
        x = collect(range(0, 20, length = 31)); T = 200 .+ 100 .* exp.(-x ./ 2)
        gd = GF.gas_profile(1e5 .* exp.(-x), T; Rs = 287.0, Γ1 = 1.4, R = R_G, GM = GM_G)
        σL = sqrt(1.4 * 287.0 * 300.0 * 6) / R_G
        ratio(p) = (cp = gas_column(gd, 0.5σL, σL; per_H = p);
                    GF.gas_surface(cp, GF.face_solve(cp, 2; cell_rule = :simpson)).ratio)
        @test reldiff(ratio(20), ratio(160)) < 2e-9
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
        # σ_C = 0 and no centrifugal term: the node matrix of the inviscid class with K = Γ1 p0 and g = a, which works
        # on (U, Phi, D, Psi~), D = a U - ρ Phi - X, Psi~ = Psi + 4πGρ U: A_y = T^-1 (A_D + slope - T') T, with the
        # density slope ρ' (any value) and a' = ρ' g + ρ g' of a self-gravitating background, g' = 4πGρ - 2g/r
        fs = gas_column(gp, σ, σL)
        gc0 = GF.GasColumn(gp, x -> 0.0, 0.05σL, 0.0, :fixed_p, 15.0)
        sc = fs.scales; r = b.r; ωs = σ / sc.ω0
        mt = GF.gas_at(gc0, r, σ)
        ref = GF.MaterialAt(b.ρ, b.a, 0.0im, Γp, Γp, 0.0im, 0.0, 0.0, 0.0, 0.0, 0.0, 0.05σL, 0.0)
        function from_dvars(ch, ρp, gp_)
            ρ, a, c = GF.inviscid_coeffs(ref, sc); g = a / ρ; G4 = 4π * (G / sc.G0); M = 4GF.nblocks(ch)
            AD = GF.add_density_slope!(copy(GF.inviscid_parts(ref, r, ωs, ch, sc; inertial_terms = true).A), ρp, ref,
                                       ch, sc)
            T = Matrix{ComplexF64}(I, M, M); Tp = zeros(ComplexF64, M, M)
            for o in 0:4:M-4
                T[o+3, o+1:o+3] .= (a, -ρ, -1); T[o+4, o+1] = c
                Tp[o+3, o+1:o+2] .= (ρp * g + ρ * gp_, -ρp); Tp[o+4, o+1] = G4 * ρp
            end
            return T \ ((AD - Tp) * T)
        end
        entrywise(X, Y) = maximum(abs(X[i] - Y[i]) / abs(Y[i]) for i in eachindex(Y) if !iszero(Y[i]))
        gpo = 4π * (G / sc.G0) * b.ρ / sc.ρ0 - 2 * (b.a / sc.g0) / (r / sc.R0)
        for (ch, ρp) in ((GF.Chain(2), 0.0), (GF.Chain(2), -3.7b.ρ / sc.ρ0),
                         (GF.rotating_chain(2, 2, 6; Ω = 0.4σ, full = true), -3.7b.ρ / sc.ρ0))
            Ag = GF.gas_phys_parts(mt, r, ωs, ch, sc; inertial_terms = true).A
            Ad = from_dvars(ch, ρp, gpo)
            @test entrywise(Ad, Ag) < 1e-13 && all(iszero, Ad[iszero.(Ag)])          # measured 4e-16
            # without the mass of the gas in g' (its own background, -2g/r) the X row is off by 5e-8
            @test entrywise(from_dvars(ch, ρp, -2 * (b.a / sc.g0) / (r / sc.R0)), Ag) > 1e-9
        end
        # the centrifugal term adds ρ δ U to the X row only (δ = -3c), here 0.1 % of that entry
        gpc, _ = gas_case(:smooth; cent = 1.9e-7)
        gcc = GF.GasColumn(gpc, x -> 0.0, 0.05σL, 0.0, :fixed_p, 15.0)
        mc = GF.gas_at(gcc, r, σ)
        Ac = GF.gas_phys_parts(mc, r, ωs, GF.Chain(2), sc; inertial_terms = true).A
        Ar = GF.gas_parts(mc.base, r, ωs, GF.Chain(2), sc; inertial_terms = true).A
        D = Ac .- Ar
        @test D[3, 1] ≈ sc.R0 * mc.ρ * (-3 * 1.9e-7) * sc.Sd[1] / sc.Sd[3] rtol = 1e-12
        @test count(!iszero, D) == 1
        @test abs(D[3, 1]) > 5e-4 * abs(Ar[3, 1])
    end

    @testset "gas node in the dynamic pressure variables" begin
        # profile with a variable gas constant and a law ∇ of 0.7 times the profile's dlnT/dlnp, so that the profile
        # slope ∇RT = dln(Rs T)/dlnp has a part from Rs and differs from ∇
        x = collect(range(0, 40, length = 8001)); T = 200 .+ 100 .* exp.(-x ./ 2)
        Rs = 287 .* (1 .+ 0.3 .* exp.(-x ./ 3)); nT = 50 .* exp.(-x ./ 2) ./ T
        gp = GF.gas_profile(1e5 .* exp.(-x), T; Rs = Rs, Γ1 = 1.4, nabla = 0.7 .* nT, R = R_G, GM = GM_G, cent = 1.9e-7)
        σL = 1.2185e-4; σC = 0.1σL
        # slope of the interpolant against a central difference, and ∇RT against the exact dlnT/dlnp + dlnRs/dlnp
        # (measured 2e-7: the interpolant on levels 0.005 apart); a wrong sign or no Rs term is off by 0.3 or more
        for t in (0.5025, 3.3025)
            d = 1e-6
            @test reldiff(GF.pchip_slope(gp.T, t), (gp.T(t + d) - gp.T(t - d)) / (2d)) < 1e-8
            nRT = 50exp(-t / 2) / (200 + 100exp(-t / 2)) + 28.7exp(-t / 3) / (287 * (1 + 0.3exp(-t / 3)))
            @test reldiff(GF.gas_background(gp, t).∇RT, nRT) < 1e-6
            @test reldiff(50exp(-t / 2) / (200 + 100exp(-t / 2)), nRT) > 0.3
        end
        # Q_b against the plain sum ρ' + ρ (ρ a + S_U) / K_eff in 256-bit arithmetic from the Float64 p0, Rs, T and a
        # (ρ and H formed in that arithmetic, so that ρ a H = p0 holds), both laws (measured 6e-16); on the isothermal
        # Earth-like gas at 1e-14 rad/s that sum from the Float64 background and K_eff (`gas_law`) is off by 8e-10
        function plain(b, σ, law, F)
            bb = map(v -> v isa Real ? F(v) : v, b); s = F(σ); c = F(σC)
            bb = merge(bb, (ρ = bb.p0 / (bb.Rs * bb.T), H = bb.Rs * bb.T / bb.a))
            den = im * s + (law === :fixed_p ? bb.Γ1 * (1 - bb.∇) : bb.Γ1) * c
            K = bb.Γ1 * bb.p0 * (im * s + c) / den
            SU = law === :fixed_p ? zero(den) : bb.Γ1 * bb.p0 * c * (-bb.∇ / bb.H) / den
            return bb.ρ / bb.H * (bb.∇RT - 1) + bb.ρ * (bb.ρ * bb.a + SU) / K
        end
        gpe, _ = gas_case(:earth)
        setprecision(BigFloat, 256) do
            for (g, xx) in ((gp, 0.5), (gp, 3.3), (gpe, 2.0)), law in (:fixed_p, :eulerian), σ in (σL, 1e-9, 1e-14)
                b = GF.gas_background(g, xx); Qp = plain(b, σ, law, big)
                @test Float64(abs(GF.gas_buoyancy(b, σ, σC) - Qp) / abs(Qp)) < 2e-15
            end
            b = GF.gas_background(gpe, 2.0); K, SU, _ = GF.gas_law(b, 1e-14, σC, :fixed_p)
            @test Float64(abs(b.ρ / b.H * (b.∇RT - 1) + b.ρ * (b.ρ * b.a + SU) / K - plain(b, 1e-14, :fixed_p, big)) /
                          abs(plain(b, 1e-14, :fixed_p, big))) > 1e-10
            # with the law's ∇ in place of ∇RT (a profile taken to be consistent with its law) Q_b is off by 5 %
            b = GF.gas_background(gp, 0.5); bw = merge(b, (∇RT = b.∇,))
            @test Float64(abs(GF.gas_buoyancy(bw, 1e-9, σC) - plain(b, 1e-9, :fixed_p, big)) /
                          abs(plain(b, 1e-9, :fixed_p, big))) > 1e-2
        end
        # the D-form against the exact change of variables of the gas node, w' = (T A + T') T^-1 w with
        # w = (U, Phi, D, Psi~), D = a U - ρ Phi - X, Psi~ = Psi + 4πGρ U, the profile's ρ' (a fourth-order difference
        # within one level gap) and a' = ρ' a + ρ (4πGρ - 2a/r - 3c) of its self-gravitating gravity (the background
        # testset checks a'); both laws, one degree and a rotating chain with the full Coriolis force (measured 1.3e-12,
        # the error of the difference)
        function dvars_ref(mt, b, σ, ch, sc; gpr = 4π * G * b.ρ - 2b.a / b.r + b.δ)
            A = GF.gas_phys_parts(mt, b.r, σ / sc.ω0, ch, sc; inertial_terms = true).A
            f(t) = GF.gas_background(gp, t).ρ; δ = 2e-4; xx = b.x
            ρp = (-f(xx + 2δ) + 8f(xx + δ) - 8f(xx - δ) + f(xx - 2δ)) / (12δ) / b.H
            ρn, an, cn = b.ρ / sc.ρ0, b.ρ * b.a / (sc.ρ0 * sc.g0), 4π * (G / sc.G0) * b.ρ / sc.ρ0
            ρpn = sc.R0 * ρp / sc.ρ0; apn = sc.R0 * (ρp * b.a + b.ρ * gpr) / (sc.ρ0 * sc.g0)
            M = size(A, 1); Tm = Matrix{ComplexF64}(I, M, M); Tp = zeros(ComplexF64, M, M)
            for o in 0:4:M-4
                Tm[o+3, o+1:o+3] .= (an, -ρn, -1); Tm[o+4, o+1] = cn
                Tp[o+3, o+1:o+2] .= (apn, -ρpn); Tp[o+4, o+1] = 4π * (G / sc.G0) * ρpn
            end
            return (Tm * A + Tp) / Tm
        end
        σ = 0.5σL; b = GF.gas_background(gp, 0.5025)
        for law in (:fixed_p, :eulerian), ch in (GF.Chain(2), GF.rotating_chain(2, 2, 6; Ω = 0.4σL, full = true))
            fs = GF.with_gas(stiff_interior(σ), gp; σ_C = σC, σ_R = 0.05σL, σ_Rr = 0.05σL, law = law, per_H = 5)
            sc = fs.scales; mt = GF.gas_at_x(fs.gas, b.x, σ)
            Ad = GF.gas_dparts(mt, b.r, σ / sc.ω0, ch, sc; inertial_terms = true).A
            Ar = dvars_ref(mt, b, σ, ch, sc); big_ = abs.(Ar) .> 1e-13 * maximum(abs, Ar)
            @test maximum(abs.(Ad[big_] .- Ar[big_]) ./ abs.(Ar[big_])) < 1e-10
            @test maximum(abs, Ad[.!big_]) < 1e-13 * maximum(abs, Ar)
            # the gradient of a background without the gas mass in a(r), a' = -2a/r - 3c, moves the D row by 8.6e-6
            @test reldiff(Ad[3, 1], dvars_ref(mt, b, σ, ch, sc; gpr = -2b.a / b.r + b.δ)[3, 1]) > 1e-6
        end
        # at 1e-14 rad/s the entries of order B = n(n+1) / (r² ρ s*) (1e18 here) multiply D alone; the gas node on
        # (U, Phi, X, Psi) has entries of 4e13 to 2e14 in the U and Phi columns, which the buoyancy frame cancels
        σ = 1e-14; σLe = 1.2185e-4
        for ch in (GF.Chain(2), GF.rotating_chain(2, 2, 6; Ω = 7.27e-5, full = true))
            fs = GF.with_gas(stiff_interior(σ), gpe; σ_C = 0.1σLe, σ_R = 0.05σLe, σ_Rr = 0.05σLe, per_H = 5)
            sc = fs.scales; be = GF.gas_background(gpe, 2.0); mt = GF.gas_at_x(fs.gas, 2.0, σ)
            Ad = GF.gas_dparts(mt, be.r, σ / sc.ω0, ch, sc; inertial_terms = true).A
            Ay = GF.gas_phys_parts(mt, be.r, σ / sc.ω0, ch, sc; inertial_terms = true).A
            notD = [mod1(j, 4) != 3 for j in axes(Ad, 2)]
            @test maximum(abs, Ad) > 1e17 && maximum(abs, Ad[:, notD]) < 1e3
            @test maximum(abs, Ay[:, notD]) > 1e13
        end
    end

    @testset "gas cells at low frequency" begin
        # Earth-like gas under the heating J(x): k_J at 20 nodes per H against 320 and its largest change when the gas
        # nodes move by 1e-12 r; Im k_J (2.3e-5 σ / 1.2e-9 rad/s of |k_J|) is lost to rounding below about 1e-11 rad/s,
        # so at 1e-14 rad/s only Re k_J. Measured 7.4e-6 off, 1.4e-10, 3.5e-8 and (Re) 1.3e-13 moved; the buoyancy frame
        # on (U, Phi, X, Psi) was 4.2e-2, 0.67 and 0.90 off and moved by 5.4e-6, 1.6e-2 and (Re) 0.77.
        gp, σL = gas_case(:earth)
        J(x) = 1e-2 * exp(-0.3x) * (1 + 0.5exp(-x))
        kJ(c) = GF.face_solve(c, 2; degrees = [2], forced = Int[], heating = (J = J,)).ks[1]
        function moved(c, s)
            fg = c.grid; N = length(fg.r); ig = findfirst(i -> c.pieces[fg.piece[i]].cls === :gas, 1:N)
            xs = collect(range(0.0, 15.0, length = N - ig + 1)); r = copy(fg.r); mat = copy(c.mat)
            @assert isapprox(r[ig:N], GF.gas_radius.(Ref(gp), xs); rtol = 1e-12) "moved: needs even nodes in x"
            for j in 2:length(xs)-1
                b = GF.gas_background(gp, xs[j]); x = xs[j] + sin(1.7j + 2.3s) * cos(0.9j - 1.1s) * 1e-12 * b.r / b.H
                r[ig+j-1] = GF.gas_radius(gp, x); mat[ig+j-1] = GF.gas_at_x(c.gas, x, c.σ)
            end
            return merge(c, (grid = GF.FaceGrid(r, fg.piece, fg.types, fg.link), mat = mat))
        end
        for σ in (1.2185e-9, 1e-11, 1e-14)
            c20 = gas_column(gp, σ, σL; per_H = 20); k20 = kJ(c20); k320 = kJ(gas_column(gp, σ, σL; per_H = 320))
            part = σ < 1e-12 ? real : identity; dk = [part(kJ(moved(c20, s)) - k20) for s in 1:4]
            @test abs(part(k20 - k320)) / abs(k320) < 1e-4
            @test maximum(abs, dk) / abs(k20) < (σ < 1e-12 ? 1e-11 : 1e-7)
        end
    end

    @testset "first-order layer subspace of an end cell" begin
        # z' = L(x) z with L = S R(κx) diag(-λ, λ) R(κx)' S^-1 (R a rotation, S = diag(1, 1e6) for the balancing): in
        # the rotating frame u' = [-λ κ; -κ λ] u, so the layer decaying upward from a node is R(κx) (κ, λ - μ) and the
        # one growing toward it R(κx) (κ, λ + μ), μ = (λ² - κ²)^1/2. The rows of the frozen L miss them by κ / (2λ),
        # the first-order rows by 0.05 to 0.15 (κ / λ)² (measured at λ / κ = 20, 50, 200)
        Rm(θ) = [cos(θ) -sin(θ); sin(θ) cos(θ)]; Jr = [0.0 -1.0; 1.0 0.0]; S = Diagonal([1.0, 1e6])
        ss = GF.SlaveSpec(:inviscid, GF.Chain([2], [2])); Z2 = zeros(ComplexF64, 2, 2)
        for λ in (20.0, 50.0, 200.0)
            κ, x0 = 1.0, 0.3; μ = sqrt(λ^2 - κ^2); Mx = Rm(κ * x0) * Diagonal([-λ, λ]) * Rm(κ * x0)'
            L = ComplexF64.(S * Mx / S); Lp = ComplexF64.(κ .* (S * (Jr * Mx - Mx * Jr) / S))
            for (side, zu) in ((:a, Rm(κ * x0) * [κ, λ - μ]), (:b, Rm(κ * x0) * [κ, λ + μ]))
                row(lp) = GF.end_layer(L, Z2, Z2, Z2, Z2, Z2, ss, side, 1.0; Lp = lp).Fr[:, ss.fast] * S
                mis(F) = abs(only(F * zu)) / (norm(F) * norm(zu))
                @test isapprox(mis(row(nothing)), κ / (2λ); rtol = 0.01)
                @test mis(row(Lp)) < 0.2 * (κ / λ)^2
            end
        end
    end

    @testset "slaved gas" begin
        # isothermal gas, no cooling, drag 0.05 σ_L, 1e-8 rad/s (|λ| H = 157): all inner gas nodes on 4 per H slaved;
        # against the full rule on 1280 per H (which resolves the ground layer) Im k measured 1.6e-5 off (3.2e-3 with
        # the frozen layer rows), Re 1.3e-6, closure 1e-15. All loss is drag: the bulk channel measured 2.1e-3 of it, in
        # the ground end cell (-0.92 with Simpson's rule on the layer's node value)
        _, σL = gas_case(:earth)
        xl = collect(range(0, 60, length = 31))
        gq = GF.gas_profile(1e5 .* exp.(-xl), fill(250.0, 31); Rs = 287.0, Γ1 = 1.4, R = R_G, GM = GM_G)
        cq(σ, per_H; σ_C = 0.0) = GF.with_gas(stiff_interior(σ), gq; σ_C = σ_C, σ_R = 0.05σL, σ_Rr = 0.05σL,
                                               per_H = per_H)
        c = cq(1e-8, 4); N = length(c.grid.r); ig = findfirst(i -> GF.gas_node(c, i), 1:N)
        col = GF.face_solve_column(c; n = 2); s = col.sol
        kf = GF.face_solve(cq(1e-8, 1280), 2; cell_rule = :simpson).k
        @test count(s.slaving.slaved[ig:N]) == N - ig - 1
        @test count(x -> x isa GF.EndCell, s.cellinfo[ig:N-1]) == 2
        @test abs(imag(s.k - kf)) / abs(imag(kf)) < 5e-5
        @test abs(real(s.k - kf)) / abs(real(kf)) < 1e-5
        @test abs(GF.gas_budget(c, col).closure) < 1e-12
        gc = findall(>=(R_G - 1.0), col.heating.r_cells[1:end-1])               # the gas cells
        @test maximum(abs, col.heating.bulk[gc]) < 3e-3 * maximum(abs, col.heating.drag[gc])
        # under heating the gas is slaved on the stretches of the unheated run, its cells with the source (gasheat.jl)
        sh = GF.face_solve(c, 2; heating = (J = x -> 1e-2 * exp(-0.3x),))
        @test sh.slaving.slaved == s.slaving.slaved
        @test all(x -> x isa GF.HeatedCell, sh.cellinfo[ig:N-1])
        # the test cooling (0.1 σ_L) makes the pair slow, |λ| H = 6.5 at every σ << σ_C: no gas node is slaved, even
        # on cells of one scale height, and the rules build the same rows
        c1 = cq(1e-10, 1; σ_C = 0.1σL); s1 = GF.face_solve(c1, 2)
        @test !any(s1.slaving.slaved[ig:end])
        @test abs(s1.k - GF.face_solve(c1, 2; cell_rule = :simpson).k) < 1e-13
    end

    @testset "heating at low frequency" begin
        # at σ << σ_C the heating drives a steady circulation whose displacement grows as 1/σ while Im k_J falls as σ.
        # Psi~ stored and equilibrated rows: measured 1.2e-3 (strong cooling) and 2e-5 (weak) off the linear law at
        # 1e-13 rad/s; Psi stored was 100 and 0.46 off, Psi~ with unscaled rows 8.8 and 0.53
        _, σL = gas_case(:earth)
        xl = collect(range(0, 60, length = 31))
        gq = GF.gas_profile(1e5 .* exp.(-xl), fill(250.0, 31); Rs = 287.0, Γ1 = 1.4, R = R_G, GM = GM_G)
        Jq(x) = 1e-2 * exp(-0.3x) * (1 + 0.5exp(-x))
        hq(σ, σC, σR) = GF.face_solve(GF.with_gas(stiff_interior(σ), gq; σ_C = σC, σ_R = σR, σ_Rr = σR, per_H = 20), 2;
                                      degrees = [2], forced = Int[], heating = (J = Jq,), cell_rule = :simpson)
        q(σ, σC, σR) = (k = hq(σ, σC, σR).ks[1]; imag(k) / (abs(k) * σ))
        for (σC, σR, tol) in ((0.1σL, 0.05σL, 3e-3), (1e-3σL, 5e-3σL, 1e-3))
            @test abs(q(1e-13, σC, σR) / q(1e-9, σC, σR) - 1) < tol
        end
        # the output Psi is physical: dPhi/dr + 3 Phi / r = Psi + 4πGρU at the gas nodes, measured 2.7e-2 of the left
        # side by centred differences, where 4πGρU is 2.5e5 times it
        s = hq(1e-9, 0.1σL, 0.05σL); c = GF.with_gas(stiff_interior(1e-9), gq; σ_C = 0.1σL, σ_R = 0.05σL,
                                                     σ_Rr = 0.05σL, per_H = 20)
        y = s.ys[1]; r = c.grid.r; N = length(r); ig = findfirst(i -> GF.gas_node(c, i), 1:N)
        lhs = [(y[5, i+1] - y[5, i-1]) / (r[i+1] - r[i-1]) + 3y[5, i] / r[i] for i in ig+1:N-1]
        rhs = [y[6, i] + 4π * G * c.mat[i].ρ * y[1, i] for i in ig+1:N-1]
        @test maximum(abs, lhs .- rhs) < 0.1 * maximum(abs, lhs)
    end

    @testset "heated slaved gas" begin
        # the particular part: g' = L g + q for q = q0 exp(x) is g = (I - L) \ q, measured 2.1e-8 off on 41 points;
        # with the sign of g' turned 9.5e-2
        X = collect(range(0, 1, length = 41)); L = ComplexF64[-50 10; 0.5im -80]; q0 = ComplexF64[1, 2im]
        g = GF.source_maps(fill(L, 41), [q0 .* exp(x) for x in X], GF.stencil_weights(X))
        gx(x) = (I - L) \ (q0 .* exp(x))
        @test maximum(p -> maximum(abs, g[p] .- gx(X[p])), 1:41) < 1e-7 * maximum(abs, gx(0.0))
        # weak cooling (σ_C = 1e-3 σ_L, drag 5e-3 σ_L, |λ| H about 200): under heating the inner gas nodes on 4 per H
        # are slaved with a particular part. Against the full rule on 1280 per H k_J measured 1.3e-5 (Re) and 6.0e-6 off
        # (Im) at 1e-9 rad/s, 1.5e-5 and 8.9e-6 at 1e-13; without the source f of the slow states 8.2e-3 and 4.0e-3,
        # without the particular state at the full node of an end cell 1.0
        _, σL = gas_case(:earth)
        xl = collect(range(0, 60, length = 31))
        gq = GF.gas_profile(1e5 .* exp.(-xl), fill(250.0, 31); Rs = 287.0, Γ1 = 1.4, R = R_G, GM = GM_G)
        Jq(x) = 1e-2 * exp(-0.3x) * (1 + 0.5exp(-x))
        cw(σ, per_H) = GF.with_gas(stiff_interior(σ), gq; σ_C = 1e-3σL, σ_R = 5e-3σL, σ_Rr = 5e-3σL, per_H = per_H)
        hw(c, rule) = GF.face_solve(c, 2; degrees = [2], forced = Int[], heating = (J = Jq,), cell_rule = rule)
        for σ in (1e-9, 1e-13)
            c = cw(σ, 4); N = length(c.grid.r); ig = findfirst(i -> GF.gas_node(c, i), 1:N)
            s = hw(c, :slaved); k = s.ks[1]; kf = hw(cw(σ, 1280), :simpson).ks[1]
            @test count(s.slaving.slaved[ig:N]) == N - ig - 1
            @test all(x -> x isa GF.HeatedCell, s.cellinfo[ig:N-1])
            @test abs(real(k - kf)) / abs(real(kf)) < 5e-5
            @test abs(imag(k - kf)) / abs(imag(kf)) < 3e-5
        end
        # the heating work on 8 per H, the layer of the ground end cell in closed form: measured 4.5e-5 off, closure
        # 1e-16; with Simpson's rule on the layer's node value 3.3e-2 off, without the particular states in the
        # embeddings of the slaved nodes 0.26
        c = cw(1e-9, 8); cf = cw(1e-9, 1280)
        b = GF.gas_budget(c, GF.face_solve_column(c; n = 2, degrees = [2], forced = Int[], heating = (J = Jq,)))
        @test abs(b.closure) < 1e-12
        @test abs(b.W_heat / GF.gas_heating_work(cf, hw(cf, :simpson)) - 1) < 2e-4
    end

    @testset "gas column against the prototype" begin
        # (case, σ / σ_L, law, prototype δp_s / ρ_s, prototype k_g, tolerance on k_g); measured at most 3.2e-9 on the
        # ratio (1.4e-10 on the smooth profile, whose 8001 levels are all nodes) and 9e-8 on k_g.
        refs = ((:earth, 0.5, :fixed_p, 1.1214997576613446 - 0.3949818201045614im,
                 0.00017087417388128578 - 6.000157447440889e-5im, 1e-6),
                (:earth, 1.5, :fixed_p, -0.5426937521670678 - 0.038040707581695955im,
                 -8.217209563865513e-5 - 5.786859753608072e-6im, 1e-6),
                (:steam, 1.5, :fixed_p, -0.5979703765451487 - 0.03780828270385668im,
                 -0.0023858157585966433 - 0.0001574752099116587im, 1e-6),
                (:smooth, 0.5, :fixed_p, 1.2554175235495066 - 0.26500124960456617im,
                 0.00015944069096507363 - 3.3554885542268906e-5im, 1e-6),
                (:smooth, 0.5, :eulerian, 1.266899771890143 - 0.3130526545338796im,
                 0.00016089414552933334 - 3.963794342263582e-5im, 1e-6),
                (:smooth, 1.5, :eulerian, -0.4993519059934054 - 0.030966644672736385im,
                 -6.2930969702224e-5 - 3.926109548290738e-6im, 1e-6))
        for (name, f, law, ratio, kg, tk) in refs
            gp, σL = gas_case(name)
            c = gas_column(gp, f * σL, σL; law = law)
            s = GF.gas_surface(c, GF.face_solve(c, 2; cell_rule = :simpson))
            @test reldiff(s.ratio, ratio) < 1e-8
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
                      -0.5979703765451487 - 0.03780828270385668im) > 3e-6
        # the production rule (slaved, the default) builds the same cells: k agrees to the rounding of k = Phi - 1,
        # relative to the unit forcing (measured 3.4e-15; the two rules order the solid cells' arithmetic apart)
        c = gas_column(gs, 1.5σs, σs)
        ks_, kp_ = GF.face_solve(c, 2).k, GF.face_solve(c, 2; cell_rule = :simpson).k
        @test abs(ks_ - kp_) < 1e-13
        @test [typeof(x) for x in GF.face_solve(c, 2).cellinfo] ==
              [typeof(x) for x in GF.face_solve(c, 2; cell_rule = :simpson).cellinfo]
    end

    @testset "convergence, energy, symmetry and the static limit" begin
        gp, σL = gas_case(:earth)
        ratio = 1.1214997576613446 - 0.3949818201045614im           # prototype, σ = 0.5 σ_L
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
                ch = col.sol.chain
                Xm = Sd[3] * gas_phys(c, rm, GF.cell_stage(GF.GasCell(), c, col.sol, i, ch), ch)[3]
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

    @testset "sweep with gap right-hand sides" begin
        # systems with the block shapes of a column (six 6-state nodes, then six 4-state nodes): each node's own rows
        # near the identity (lower rows of the gap below on its first half, upper rows of the gap above on its second
        # half), deterministic perturbations, and the lower rows of each gap on the node below scaled by s; at s = 3
        # they outgrow the node's own rows in some columns, so the elimination swaps rows (condition number 36; without
        # the swap of the right-hand side the states are off by 2). The pivoted sweep against a dense solve.
        M = [fill(6, 6); fill(4, 6)]; N = length(M)
        k = Ref(0); e() = (k[] += 1; complex(sin(1.7k[] + 0.3), cos(2.3k[] - 0.7)))
        blk(m, n) = [0.2e() for _ in 1:m, _ in 1:n]
        lo(m) = [Matrix(I, m ÷ 2, m ÷ 2) zeros(m ÷ 2, m ÷ 2)]
        hi(m) = [zeros(m ÷ 2, m ÷ 2) Matrix(I, m ÷ 2, m ÷ 2)]
        function system(s)
            B1 = lo(6) + blk(3, 6); Bt = hi(4) + blk(2, 4); bt = [e(), e()]
            Cu = [hi(M[i]) + blk(M[i] ÷ 2, M[i]) for i in 1:N-1]; Du = [blk(M[i] ÷ 2, M[i+1]) for i in 1:N-1]
            Cl = [s .* blk(M[i+1] ÷ 2, M[i]) for i in 1:N-1]
            Dl = [lo(M[i+1]) + blk(M[i+1] ÷ 2, M[i+1]) for i in 1:N-1]
            su = [[e() for _ in 1:M[i]÷2] for i in 1:N-1]; sl = [[e() for _ in 1:M[i+1]÷2] for i in 1:N-1]
            o = cumsum([0; M]); Ad = zeros(ComplexF64, o[end], o[end]); bd = zeros(ComplexF64, o[end]); row = Ref(0)
            function addrow!(blocks, v)
                row[] += 1; bd[row[]] = v
                foreach(((j, c),) -> Ad[row[], o[j]+1:o[j+1]] .= c, blocks)
            end
            foreach(a -> addrow!([(1, B1[a, :])], 0), axes(B1, 1))
            for i in 1:N-1
                foreach(a -> addrow!([(i, Cu[i][a, :]), (i + 1, Du[i][a, :])], su[i][a]), axes(Cu[i], 1))
                foreach(a -> addrow!([(i, Cl[i][a, :]), (i + 1, Dl[i][a, :])], sl[i][a]), axes(Cl[i], 1))
            end
            foreach(a -> addrow!([(N, Bt[a, :])], bt[a]), axes(Bt, 1))
            zd = Ad \ bd
            return (B1, Cu, Du, Cl, Dl, Bt, bt), su, sl, [zd[o[i]+1:o[i+1]] for i in 1:N], row[] == o[end], cond(Ad)
        end
        pw = GF.PivotWork(6)
        for s in (1.0, 3.0)
            rows, su, sl, zd, square, κ = system(s)
            @test square && κ < 1e6                                # a meaningful reference
            zp = GF.henyey_pivot!(pw, rows...; su = su, sl = sl)
            @test maximum(norm.(zp .- zd)) < 1e-12 * maximum(norm.(zd))
            # the gap right-hand sides matter (discrimination), and zero ones leave the homogeneous sweep bit-identical
            zn = GF.henyey_pivot!(pw, rows...)
            @test maximum(norm.(zn .- zd)) > 0.1 * maximum(norm.(zd))
            @test GF.henyey_pivot!(pw, rows...; su = [zero(v) for v in su], sl = [zero(v) for v in sl]) == zn
            # a reused workspace gives the same states (its packed factors are rewritten)
            @test GF.henyey_pivot!(pw, rows...; su = su, sl = sl) == zp
        end
        # both or neither, one entry per row
        rows, su, sl = system(1.0)
        @test_throws DimensionMismatch GF.henyey_pivot!(pw, rows...; su = su)
        @test_throws DimensionMismatch GF.henyey_pivot!(pw, rows...; su = su[2:end], sl = sl[2:end])
        @test_throws DimensionMismatch GF.henyey_pivot!(pw, rows...; su = su, sl = [v[1:end-1] for v in sl])
    end

    # heating J_s exp(-b_J x) [W kg^-1] that carries an absorbed flux of 1 W m^-2: J_s = g (1 + b_J) / p_s
    jexp(bJ, ps) = (Js = GS * (1 + bJ) / ps; x -> Js * exp(-bJ * x))
    # the column's own mass redistribution in Poisson's equation: Phi(R) = 4πG/(2l+1) R^l ∫ δρ r^(1-l) dr (no mass
    # above the top, rigid ground), δρ = -(r^2 ρ U)'/r^2 + ρ Λ V / r integrated by parts; Simpson's rule in x
    function green_phi(c, sol, gp, x_top; l = 2)
        ig = GF.gas_surface(c, sol).i_ground; N = length(c.grid.r)
        xs = range(0, x_top, length = N - ig + 1); bs = [GF.gas_background(gp, x) for x in xs]
        @assert isapprox(c.grid.r[ig:N], [b.r for b in bs]; rtol = 1e-12) "green_phi: needs even nodes in x"
        r = [b.r for b in bs]; ρ = [b.ρ for b in bs]; U = sol.y[1, ig:N]; V = sol.y[2, ig:N]
        f = @. (-(1 + l) * ρ * U + ρ * l * (l + 1) * V) * r^(-l) * [b.H for b in bs]
        w = [i == 1 || i == length(f) ? 1 : (iseven(i) ? 4 : 2) for i in eachindex(f)]
        s = step(xs) / 3 * sum(w .* f) - (r[end]^(1 - l) * ρ[end] * U[end] - r[1]^(1 - l) * ρ[1] * U[1])
        return 4π * G / (2l + 1) * r[1]^l * s
    end
    heat_solve(c, hz; kw...) =
        GF.face_solve(c, 2; degrees = [2], forced = Int[], heating = hz, cell_rule = :simpson, kw...)

    @testset "thermal forcing against the prototype" begin
        # (case, σ / σ_L, law, b_J (nothing: no heating), Q_s [W m^-2], prototype δp_s [Pa], prototype φ (= -Phi) at the
        # ground, prototype U at the ground [m] with a ground flux); no tidal potential. b_J = -1/2: heating per unit
        # mass growing upward, J at the top 1800 J_s
        refs = ((:earth, 0.5, :fixed_p, 1.0, 0.0, -0.22365690050294543 + 0.792548067447513im,
                 2.4370893367958375e-5 - 8.637448808583101e-5im, nothing),
                (:earth, 1.5, :fixed_p, 1.0, 0.0, 0.017042074343467613 - 0.11825878097209902im,
                 -1.8617706166502528e-6 + 1.293102109068059e-5im, nothing),
                (:earth, 0.5, :fixed_p, -0.5, 0.0, -0.4675801476895449 + 0.17102003523104628im,
                 5.0961907916534714e-5 - 1.8619402399954327e-5im, nothing),
                (:earth, 0.5, :fixed_p, nothing, 1.0, 0.10479836490875521 + 0.7383397752776217im,
                 -1.1424130276918383e-5 - 8.046726747230457e-5im, 0.009018111840606304 - 0.04509055920303148im),
                (:earth, 1.5, :fixed_p, 1.0, 1.0, 0.032573855599489 - 0.23068151326206418im,
                 -3.558496291440908e-6 + 2.5224013036259603e-5im, 0.001037481893167147 - 0.015562228397506516im),
                (:steam, 1.5, :fixed_p, 1.0, 0.0, 0.00042431297610818016 - 0.002970541673071766im,
                 -4.75479873098611e-8 + 3.3733345710214816e-7im, nothing),
                (:smooth, 0.5, :eulerian, 1.0, 0.0, -0.1502728471360839 + 0.6833507995310749im,
                 1.6375782326458347e-5 - 7.448125111213551e-5im, nothing))
        for (name, f, law, bJ, Q, dp, φ, U) in refs
            gp, σL = gas_case(name); ps = name === :steam ? 2.6e7 : 1e5
            c = gas_column(gp, f * σL, σL; law = law)
            sol = heat_solve(c, (J = bJ === nothing ? nothing : jexp(bJ, ps), Q_s = Q)); s = GF.gas_surface(c, sol)
            @test reldiff(s.dp, dp) < 2e-7                           # <= 8e-8 at 20 nodes per H, 5e-9 at 40
            @test reldiff(s.k_g, -φ) < 2e-7
            U === nothing || @test reldiff(sol.y[1, s.i_ground], U) < 1e-10
        end
        # heating growing upward: the potential against Poisson's equation with the column's own U, V (independent of
        # the prototype; quadrature error 2.6e-7 at 20 nodes per H), and the particular solution of the top rows,
        # without which δp_s is 10 % off
        gp, σL = gas_case(:earth); dp = refs[3][6]
        c = gas_column(gp, 0.5σL, σL); hz = (J = jexp(-0.5, 1e5),)
        sol = heat_solve(c, hz); s = GF.gas_surface(c, sol)
        @test reldiff(green_phi(c, sol, gp, 15.0), s.k_g) < 1e-6
        ch = GF.Chain([2], Int[]); heat = GF.gas_heating(hz, ch, 2)
        A = GF.face_node_matrices(c, ch); Cu, Du, Cl, Dl, _, _ = GF.face_gap_rows(c, A, ch; cell_rule = :simpson)
        B1, _, Bt, bt = GF.face_boundary_rows(c, ch; heat = heat); su, sl = GF.gas_rhs(c, ch, heat, Cu, Du, Cl, Dl)
        bt[1] = 0
        z0 = GF.henyey_pivot!(GF.PivotWork(8), B1, Cu, Du, Cl, Dl, Bt, bt; su = su, sl = sl)
        @test reldiff(-c.scales.Sd[3] * z0[s.i_ground][3], dp) > 0.01
        # the ground flux lifts the gas by (Γ1 - 1) Q_s / (Γ1 p0 (iσ + σ_C)) above the ground
        sq = heat_solve(c, (Q_s = 2.0 - 1.0im,)); ig = GF.gas_surface(c, sq).i_ground
        lift = 0.4 * (2.0 - 1.0im) / (1.4 * 1e5 * (1im * 0.5σL + 0.1σL))
        @test abs(sq.y[1, ig] - sq.y[1, ig-1] - lift) < 1e-12 * abs(lift)
        @test abs(sq.y[1, ig-1]) < 1e-9 * abs(lift)                  # the stiff ground hardly moves
    end

    @testset "thermal forcing: superposition, energy and symmetry" begin
        gp, σL = gas_case(:earth); hz = (J = jexp(1.0, 1e5), Q_s = 1.0)
        c = gas_column(gp, 0.5σL, σL)
        # tide and heating add up: Phi, Psi to rounding, the gas to 1e-8 (the stiff ground's U, V, X are the small
        # differences across the lift and lose ~1e-16 |[U]| / |U| ~ 1e-5 here)
        s1 = GF.face_solve(c, 2; cell_rule = :simpson); s2 = heat_solve(c, hz)
        s3 = GF.face_solve(c, 2; heating = hz, cell_rule = :simpson); ig = GF.gas_surface(c, s3).i_ground
        for k in (1, 2, 3, 5, 6)                                     # no shear stress in the gas
            rg = k in (5, 6) ? axes(s3.y, 2) : (ig:size(s3.y, 2))
            d = maximum(abs.(s3.y[k, rg] .- s1.y[k, rg] .- s2.y[k, rg])) / maximum(abs.(s3.y[k, rg]))
            @test d < (k in (5, 6) ? 1e-12 : 1e-8)
        end
        @test maximum(abs.(s1.y[3, ig:end])) > 0.1 * maximum(abs.(s2.y[3, ig:end]))    # both parts count
        @test GF.face_solve(c, 2; heating = Dict(2 => hz), cell_rule = :simpson).y == s3.y
        # the slaved rule: k to the rounding of k = Phi - 1, relative to the unit forcing (measured 1.8e-14)
        @test abs(GF.face_solve(c, 2; heating = hz, cell_rule = :slaved).k - s3.k) < 1e-13
        # energy: tidal work + work of the heating = dissipation + energy through the top, with the radiative damping
        # (bulk channel, the heating's work added back) against its own quadrature (ω/2) Im K |∇·u|^2 r^2
        for (f, forced, hh) in ((0.5, [2], hz), (1.5, [2], hz), (0.5, Int[], (J = jexp(-0.5, 1e5),)))
            cf = gas_column(gp, f * σL, σL; σ_Rr = 0.0)
            col = GF.face_solve_column(cf; n = 2, cell_rule = :simpson, degrees = [2], forced = forced, heating = hh)
            s = GF.gas_surface(cf, col.sol); W = GF.gas_heating_work(cf, col.sol); H = col.heating
            Pt = isempty(forced) ? 0.0 : col.P_tide
            @test abs(Pt + W - H.P_total - s.F_top) < 1e-11 * (abs(Pt) + abs(W))
            @test abs(Pt - H.P_total - s.F_top) > 0.01 * (abs(Pt) + abs(W))      # the work of the heating is needed
            sol = col.sol; fg = cf.grid; ω = cf.σ; Sd = cf.scales.Sd; ig = s.i_ground
            function d(r, z)
                x = GF.gas_x(gp, r); mt = GF.gas_at_x(cf.gas, x, ω); sj = mt.SJ * hh.J(x)
                return 0.5ω * imag(mt.Ks) * abs2((Sd[3] * gas_phys(cf, r, z, sol.chain)[3] + sj) / mt.Ks) * r^2
            end
            quad = sum((fg.r[i+1] - fg.r[i]) / 6 * (d(fg.r[i], sol.z[i]) + d(fg.r[i+1], sol.z[i+1]) +
                       4d(0.5(fg.r[i] + fg.r[i+1]), GF.cell_stage(GF.GasCell(), cf, sol, i, sol.chain)))
                       for i in ig:length(fg.r)-1)
            bulk = H.bulk .* 4π / 3 .* diff(H.r_cells .^ 3)
            @test abs(sum(bulk) / quad - 1) < 1e-6
            @test all(>=(0), bulk)
        end
        # σ -> -σ with real J and Q_s: the conjugate response
        sp = heat_solve(gas_column(gp, 0.5σL, σL), (J = jexp(-0.5, 1e5), Q_s = 1.0))
        sm = heat_solve(gas_column(gp, -0.5σL, σL), (J = jexp(-0.5, 1e5), Q_s = 1.0))
        @test maximum(abs.(sm.y .- conj.(sp.y))) <= 1e-14 * maximum(abs.(sp.y))
    end

    @testset "rotating chain: radiation condition of the chain block" begin
        # Python reference: the prototype column with the Laplace tidal operator across degrees 2..10 in place of
        # n(n+1), a top per Hough mode and orthonormalised shooting; in AD1's limit it equals AD1 summed over Hough
        # modes to 1e-14. Earth-like gas, σ = 1.5 σ_L, ν = 2Ω/σ = 1.5, traditional approximation, no drag. With the
        # non-rotating top per degree the degree-2 ratio was 12 % off (heating: 4.7 %).
        gp, σL = gas_case(:earth)
        σ = 1.5σL; Ω = 0.75σ
        rot(x_top) = GF.with_gas(stiff_interior(σ), gp; σ_C = 0.1σL, σ_R = 0.0, σ_Rr = 0.0, x_top = x_top, per_H = 20)
        ch = GF.rotating_chain(2, 2, 10; Ω = Ω, full = false)
        c = rot(15.0)
        sol = GF.face_solve(c, 2; cell_rule = :simpson, chain = ch)
        s2, s4 = GF.gas_surface(c, sol; l = 2), GF.gas_surface(c, sol; l = 4)
        r2 = 1.3298004215813886 - 0.49112189845993914im
        @test reldiff(s2.ratio, r2) < 1e-7                                              # measured 5e-9
        @test abs(s4.ratio - (-0.569125781003404 + 0.35319982787485327im)) / abs(r2) < 1e-7
        @test reldiff(s2.k_g, 0.00020261512255359548 - 7.467191675691371e-5im) < 1e-6  # the prototype's radius
        @test reldiff(1.2536384661236575 - 0.645020175032624im, r2) > 0.1             # the top per degree
        # heating only, J = 0.01 exp(-0.3x) (1 + 0.5 exp(-x)) W/kg on degree 2 (b_J from the profile at the top); the
        # reference's potential and ratio carry the prototype's sign (-Phi, δp / -ρ), turned here
        J(x) = 1e-2 * exp(-0.3x) * (1 + 0.5exp(-x))
        chh = GF.Chain(ch.degrees, Int[]; tdeg = ch.tdeg, Ω = ch.Ω, m = ch.m, full = ch.full)
        sh = GF.face_solve(c, 2; cell_rule = :simpson, chain = chh, heating = Dict(2 => (J = J,)))
        h2, h4 = GF.gas_surface(c, sh; l = 2), GF.gas_surface(c, sh; l = 4)
        rh = 2.3595112436195396 + 28.445825091372946im
        @test reldiff(h2.ratio, rh) < 1e-7                                              # measured 2e-9
        @test abs(h4.ratio - (-2.790010215533906 - 16.536618534435796im)) / abs(rh) < 1e-7
        @test reldiff(h2.k_g, 0.0003589661310986415 + 0.004323217296610426im) < 1e-6
        # `forced` replaces the forced degrees of a given chain (it was ignored, so the degree-2 tide stayed on):
        # heating alone equals the hand-built unforced chain, no forcing gives no response, and moving the tide to
        # degrees 2 and 4 gives the sum of the two single-degree tides
        hf = GF.face_solve(c, 2; cell_rule = :simpson, chain = ch, forced = Int[], heating = Dict(2 => (J = J,)))
        @test hf.ks == sh.ks && hf.z == sh.z
        nf = GF.face_solve(c, 2; cell_rule = :simpson, chain = ch, forced = Int[])
        @test all(iszero, nf.ks) && all(iszero, nf.z[end])
        k24, k4 = (GF.face_solve(c, 2; cell_rule = :simpson, chain = ch, forced = f).ks for f in ([2, 4], [4]))
        # to the rounding of k = Phi - 1, about 1e-11 of the unit forcing
        @test maximum(abs, k24 .- (sol.ks .+ k4)) < 1e-9                               # measured 1.1e-11
        @test maximum(abs, k4 .- sol.ks) > 0.1 * maximum(abs, sol.ks)                 # the tide did move
        # the m = 2 line of a circular orbit heats degrees 2 to 10 (thermal_line, J_a = J(x) μ0): the solve is the sum
        # of the single-degree solves, and rotation lets degrees 4 to 10 move the degree-2 response (7.6 %)
        line = Obliqua.thermal_line(2, 2, 0.0, ch.degrees; J_a = (x, μ) -> J(x) * μ)
        lsolve(chn, heat) = GF.face_solve(c, 2; cell_rule = :simpson, chain = chn, forced = Int[], heating = heat).ks
        kl = lsolve(ch, line)
        parts = Dict(l => lsolve(ch, Dict(l => h)) for (l, h) in line)
        @test maximum(abs, kl .- sum(values(parts))) < 1e-9 * maximum(abs, kl)         # measured 2.9e-12
        @test 0.05 < abs(kl[1] / parts[2][1] - 1) < 0.1
        # without rotation the degrees do not couple: degree 2 sees its own heating only
        ch0r = GF.rotating_chain(2, 2, 10; Ω = 0.0, full = false)
        @test abs(lsolve(ch0r, line)[1] / lsolve(ch0r, Dict(2 => line[2]))[1] - 1) < 1e-12   # measured 1e-16
        # the height of the top hardly matters (cooling damps what reaches it): the top per degree moved the ratio by
        # 17 % from x_top 15 to 20, the reference by 1.4e-3
        c20 = rot(20.0)
        r20 = GF.gas_surface(c20, GF.face_solve(c20, 2; cell_rule = :simpson, chain = ch); l = 2).ratio
        @test reldiff(r20, s2.ratio) < 3e-3
        # full Coriolis force: dissipation + the energy leaving through the top (all degrees) = tidal work, and the
        # top only radiates out
        chf = GF.rotating_chain(2, 2, 10; Ω = Ω, full = true)
        col = GF.face_solve_column(c; n = 2, cell_rule = :simpson, chain = chf)
        Ft = sum(GF.gas_surface(c, col.sol; l = n).F_top for n in chf.degrees)
        @test abs((col.heating.P_total + Ft) / col.P_tide - 1) < 1e-9                  # measured 6e-14
        @test 0.1 < Ft / col.P_tide < 0.5                                               # 0.23
        # the reference with the non-traditional terms (its coefficients checked by quadrature) and the same chain top
        f2, f4 = (GF.gas_surface(c, col.sol; l = l) for l in (2, 4))
        rf = 1.337388038779464 - 0.4808896398668634im
        @test reldiff(f2.ratio, rf) < 1e-7                                              # measured 5.5e-9
        @test abs(f4.ratio - (-0.5683011585600753 + 0.3425606180839737im)) / abs(rf) < 1e-7
        @test reldiff(f2.k_g, 0.00020216741905265678 - 7.248576419249593e-5im) < 1e-6  # measured 1.1e-7
        @test reldiff(r2, rf) > 5e-3                                                    # traditional: 9e-3 away
        # σ = 0.5 σ_L, ν = 1: with z_i = R_i z_{i+1} in the back substitution degree 10 was 18 % off, degree 2 1.3e-6
        σl = 0.5σL
        cl = GF.with_gas(stiff_interior(σl), gp; σ_C = 0.1σL, σ_R = 0.0, σ_Rr = 0.0, x_top = 15.0, per_H = 20)
        soll = GF.face_solve(cl, 2; cell_rule = :simpson, chain = GF.rotating_chain(2, 2, 10; Ω = 0.5σl, full = true))
        @test reldiff(GF.gas_surface(cl, soll; l = 2).ratio, 1.0729376836938262 - 0.2462585043305083im) < 2e-7
        @test reldiff(GF.gas_surface(cl, soll; l = 10).ratio, -1.0425335031306865e-5 + 0.00010021120116473514im) < 1e-3
        # Ω -> 0: the rows of the single degree (the difference is first order in Ω, 6e-9 at Ω = 1e-12 rad/s)
        s0 = GF.gas_surface(c, GF.face_solve(c, 2; cell_rule = :simpson, degrees = [2]))
        ch0 = GF.rotating_chain(2, 2, 10; Ω = 1e-15)
        sΩ = GF.gas_surface(c, GF.face_solve(c, 2; cell_rule = :simpson, chain = ch0))
        @test reldiff(sΩ.ratio, s0.ratio) < 1e-10
        @test reldiff(sΩ.k_g, s0.k_g) < 1e-9
    end

    @testset "budget of a heated line, load relation and symmetries" begin
        gp, σL = gas_case(:earth)
        σ = 1.5σL; Ω = 0.75σ
        rot(σ) = GF.with_gas(stiff_interior(σ), gp; σ_C = 0.1σL, σ_R = 0.0, σ_Rr = 0.0, x_top = 15.0, per_H = 20)
        c = rot(σ); chf = GF.rotating_chain(2, 2, 10; Ω = Ω, full = true)
        J(x) = 1e-2 * exp(-0.3x) * (1 + 0.5exp(-x))
        line = Obliqua.thermal_line(2, 2, 0.0, chf.degrees; J_a = (x, μ) -> J(x) * μ)
        # energy with the tide and the m = 2 line on degrees 2 to 10, full Coriolis force: tidal work + work of the
        # heating = dissipation + energy leaving the top; the heating's work is needed to close it
        col = GF.face_solve_column(c; n = 2, cell_rule = :simpson, chain = chf, heating = line)
        b = GF.gas_budget(c, col)
        @test abs(b.closure) < 1e-9                                                     # measured 1.3e-12
        @test abs(b.P_tide - b.P_total - b.F_top) > 0.01 * (abs(b.P_tide) + abs(b.W_heat))
        # the closure is partly an identity (the gas dissipation is built from the face fluxes); independently, the
        # radiative damping against its quadrature Σ_l (σ/2) Im K |χ_l|^2 r^2 over the degrees of the chain
        sol = col.sol; fg = c.grid; Sd = c.scales.Sd; ig = GF.gas_surface(c, sol).i_ground
        function damp(r, z)
            x = GF.gas_x(gp, r); mt = GF.gas_at_x(c.gas, x, σ); d = 0.0; z = gas_phys(c, r, z, sol.chain)
            for (k, h) in enumerate(sol.heating)
                o = 4(k - 1); sj = h === nothing ? 0.0 : mt.SJ * h.J(x)
                d += abs2((Sd[3] * z[o+3] + mt.SU * Sd[1] * z[o+1] + sj) / mt.Ks)
            end
            return 0.5σ * imag(mt.Ks) * d * r^2
        end
        quad = sum((fg.r[i+1] - fg.r[i]) / 6 * (damp(fg.r[i], sol.z[i]) + damp(fg.r[i+1], sol.z[i+1]) +
                   4damp(0.5(fg.r[i] + fg.r[i+1]), GF.cell_stage(GF.GasCell(), c, sol, i, sol.chain)))
                   for i in ig:length(fg.r)-1)
        @test abs(sum(col.heating.bulk .* 4π / 3 .* diff(col.heating.r_cells .^ 3)) / quad - 1) < 1e-6  # 7.7e-7
        # the potential of the response at R is that of the ground pressure as a surface load, 4πG R δp_s / (5 g)
        # (so the torque m Im[conj(U) Phi] is AD2's pressure torque), to O(H/R): the misfit falls by 4 when R grows by 4
        # at the same g and air. A wrong (2n+1), G or sign in the torque would be off by O(1).
        function load_misfit(R)
            gR, σLR = gas_case(:earth; R = R); σR = 1.5σLR
            cR = GF.with_gas(stiff_interior(σR; R = R), gR; σ_C = 0.1σLR, σ_R = 0.0, σ_Rr = 0.0, x_top = 15.0,
                             per_H = 20)
            sh = GF.face_solve(cR, 2; cell_rule = :simpson, chain = GF.rotating_chain(2, 2, 10; Ω = 0.5σR),
                               forced = Int[], heating = Dict(2 => (J = J,)))
            return abs(sh.ks[1] / (4π * G * R * GF.gas_surface(cR, sh).dp / (5 * GF.gas_background(gR, 0.0).a)) - 1)
        end
        m1, m4 = load_misfit(R_G), load_misfit(4R_G)
        @test m1 < 1e-2                                                                  # measured 6.0e-3
        @test 3.5 < m1 / m4 < 4.6                                                        # measured 4.06
        # R4: k_J(σ; Ω) = conj k_J(-σ; -Ω) for a real heating; m = 0 is even in Ω, which the folding of the m = 0 lines
        # of an eccentric orbit (s < 0 into s > 0) relies on
        hl(cc, ch) = GF.face_solve(cc, 2; cell_rule = :simpson, chain = ch, forced = Int[], heating = line).ks
        kp = hl(c, chf); km = hl(rot(-σ), GF.rotating_chain(2, 2, 10; Ω = -Ω, full = true))
        @test maximum(abs, km .- conj.(kp)) < 1e-12 * maximum(abs, kp)
        for full in (false, true)
            s0(Ωs) = GF.face_solve(c, 2; cell_rule = :simpson, chain = GF.rotating_chain(2, 0, 10; Ω = Ωs, full = full))
            sp, sn = s0(Ω), s0(-Ω)
            @test maximum(abs, sp.ks .- sn.ks) < 1e-12                                   # measured 0
            @test maximum(abs, sp.ks .- s0(0.0).ks) > 0.1 * maximum(abs, sp.ks)         # rotation matters (141 %)
            # the toroidal states are odd in Ω and not zero
            @test all(maximum(abs, a .+ b) <= 1e-12 * maximum(abs, a) for (a, b) in zip(sp.ts, sn.ts))
            @test maximum(maximum(abs, a) for a in sp.ts) > 0
        end
        # ν = 1: the thermal torque spins up for forcing periods longer than the first Hough-mode resonance (spin period
        # near 21 h here; Earth's solar tide is on that side), brakes for shorter; the gravitational one always brakes
        for (P, sgn) in ((18.0, -1), (24.0, 1))
            ΩP = 2π / (P * 3600); cP = rot(2ΩP); chP = GF.rotating_chain(2, 2, 10; Ω = ΩP, full = true)
            lP = Obliqua.thermal_line(2, 2, 0.0, chP.degrees; J_a = (x, μ) -> J(x) * μ)
            kJ = GF.face_solve(cP, 2; cell_rule = :simpson, chain = chP, forced = Int[], heating = lP).ks[1]
            kT = GF.face_solve(cP, 2; cell_rule = :simpson, chain = chP).ks[1]
            @test sign(Obliqua.line_torque(2, 2, R_G, 1.0, kJ)) == sgn
            @test Obliqua.line_torque(2, 2, R_G, 1.0, kT) < 0
        end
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
        # heating: needs a gas piece, a degree of the chain, (J = function, Q_s = number)
        cg = gas_column(gp, σL, σL)
        @test_throws ArgumentError GF.face_solve(fs, 2; heating = (Q_s = 1.0,))
        @test_throws ArgumentError GF.face_solve(cg, 2; heating = Dict(3 => (Q_s = 1.0,)))
        @test_throws ArgumentError GF.face_solve(cg, 2; heating = (Jx = x -> 1.0,))
        @test_throws ArgumentError GF.face_solve(cg, 2; heating = (J = 1e-4,))
        @test_throws ArgumentError GF.face_solve(cg, 2; heating = x -> 1.0)
        # forced degrees: a degree of the chain, and degrees or chain, not both; without degrees, `forced` still counts
        cr = GF.rotating_chain(2, 2, 4; Ω = 0.5σL)
        @test_throws ArgumentError GF.face_solve(cg, 2; chain = cr, forced = [3])         # 3 is toroidal
        @test_throws ArgumentError GF.face_solve(cg, 2; chain = cr, degrees = [2, 4])
        @test GF.face_solve(cg, 2; forced = Int[], heating = (Q_s = 1.0,)).k ==
              GF.face_solve(cg, 2; degrees = [2], forced = Int[], heating = (Q_s = 1.0,)).k
        @test all(iszero, GF.face_solve(cg, 2; forced = Int[]).z[end])
    end
end
