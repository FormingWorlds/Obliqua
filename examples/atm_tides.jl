# Atmospheric tides tutorial (docs/src/tutorials/atm_tides.md): an Earth-size elastic planet with an atmosphere, its
# gravitational and thermal tides. Run from the repository root: julia --project=. examples/atm_tides.jl [out folder]
using Obliqua, Printf
using Obliqua.constants: G
const V = Obliqua.Veitchii

out = isempty(ARGS) ? "out/atm_tides" : ARGS[1]
mkpath(out)

# ---- interior: a homogeneous elastic sphere of the Earth's radius and mass, on nodes 75 km apart
R = 6.371e6                    # radius [m]
ρ = 5514.0                     # density [kg m^-3]
μ = 7e10                       # shear modulus [Pa]
κ = 2e11                       # bulk modulus [Pa]
Nl = 10                        # layers of the input profile
function interior(σ)
    r = collect(range(0.1R, R, length = Nl + 1))
    return V.face_spec(σ, r, fill(ρ, Nl), fill(1e30, Nl), fill(ComplexF64(μ), Nl), fill(ComplexF64(κ), Nl),
                       fill(ComplexF64(κ), Nl), fill(κ, Nl), 1.0, zeros(Nl), zeros(Nl), 4π / 3 * (0.1R)^3 * ρ,
                       ρ, ComplexF64(μ), ComplexF64(κ); σ_R = 0.0, dr_min = 75_000, dr_max = 75_001, core = "solid",
                       porosity_thresh = 1.0, visc_fluid = 1e8, profile = :interpolated)
end
GM = G * interior(1e-4).M_tot

# ---- atmosphere: the layers of the US Standard Atmosphere 1976 (base height [m], base temperature [K], lapse
# rate [K/m]), continued isothermally above 84.852 km, on levels 0.25 scale heights apart
layers = [(0.0, 288.15, -6.5e-3), (11e3, 216.65, 0.0), (20e3, 216.65, 1.0e-3), (32e3, 228.65, 2.8e-3),
          (47e3, 270.65, 0.0), (51e3, 270.65, -2.8e-3), (71e3, 214.65, -2.0e-3), (84.852e3, 186.87, 0.0)]
const g0, Rs = 9.80665, 287.05        # standard gravity [m s^-2], specific gas constant of dry air [J kg^-1 K^-1]
function standard_atmosphere(z)
    j = findlast(l -> l[1] <= z, layers); p = 101325.0
    for k in 1:j
        zb, Tb, L = layers[k]; zt = k < j ? layers[k+1][1] : z
        p *= L == 0 ? exp(-g0 * (zt - zb) / (Rs * Tb)) : ((Tb + L * (zt - zb)) / Tb)^(-g0 / (Rs * L))
    end
    zb, Tb, L = layers[j]
    return p, Tb + L * (z - zb)
end
zs = collect(range(0.0, 140e3, length = 14001))
ps, Ts = first.(standard_atmosphere.(zs)), last.(standard_atmosphere.(zs))
xs = log.(ps[1] ./ ps)
xlev = collect(0:0.25:floor(xs[end]))
T = [Ts[findmin(abs.(xs .- x))[2]] for x in xlev]
gp = V.gas_profile(ps[1] .* exp.(-xlev), T; Rs = Rs, Γ1 = 1.4, R = R, GM = GM)

# ---- gas settings: radiative cooling and Rayleigh drag rates [s^-1], top at 15 scale heights, 20 cells per H
σ_C, σ_R = 1e-5, 5e-6
column(σ; per_H = 20) = V.with_gas(interior(σ), gp; σ_C = σ_C, σ_R = σ_R, σ_Rr = σ_R, x_top = 15.0, per_H = per_H)

# ---- heating per unit mass [W kg^-1] at x = ln(p_s / p): an ozone-like layer near 6 scale heights and a tail
J(x) = 2e-2 * exp(-((x - 6) / 2)^2) + 2e-3 * exp(-0.5x)

# ---- the profile, for the figure
open(joinpath(out, "profile.csv"), "w") do io
    println(io, "x,z_km,T_K,p_Pa,J_W_per_kg")
    for x in 0:0.05:15
        b = V.gas_background(gp, x)
        @printf(io, "%.3f,%.6f,%.6f,%.6e,%.6e\n", x, (b.r - R) / 1e3, b.T, b.p0, J(x))
    end
end

# ---- frequency sweep: the gravitational tide (unit potential at R, with and without the gas) and the thermal tide
# (heating J, no tidal potential)
thermal(c; kw...) = V.face_solve(c, 2; forced = Int[], heating = (J = J,), kw...)
slaved(c, sol) = count(i -> V.gas_node(c, i) && sol.slaving.slaved[i], eachindex(c.grid.r))
open(joinpath(out, "sweep.csv"), "w") do io
    println(io, "sigma,Re_k,Im_k,Re_k_int,Im_k_int,Re_dp,Im_dp,Re_kJ,Im_kJ,Re_dpJ,Im_dpJ,P_tide,F_top,closure,slaved")
    for σ in sort(vcat(exp10.(range(-8, log10(5e-4), length = 61)), exp10.(range(log10(6e-5), log10(3e-4),
                                                                                   length = 61))))
        c = column(σ)
        cl = V.face_solve_column(c; n = 2)          # the tide, with the heating of every cell and the tidal work
        ki = V.face_solve(interior(σ), 2).k         # the interior alone
        st = V.gas_surface(c, cl.sol)
        sj = thermal(c); sJ = V.gas_surface(c, sj)
        b = V.gas_budget(c, cl)
        k, kJ = cl.sol.k, sj.ks[1]
        @printf(io, "%.6e,%.12e,%.12e,%.12e,%.12e,%.8e,%.8e,%.12e,%.12e,%.8e,%.8e,%.8e,%.8e,%.3e,%d\n", σ, real(k),
                imag(k), real(ki), imag(ki), real(st.dp), imag(st.dp), real(kJ), imag(kJ), real(sJ.dp), imag(sJ.dp),
                b.P_tide, b.F_top, b.closure, slaved(c, sj))
        @printf("σ = %.3e rad/s: k = %.7f %+.3e im, Φ_J = %+.4e %+.4e im m²/s², closure %.1e\n", σ, real(k),
                imag(k), real(kJ), imag(kJ), b.closure)
    end
end

# ---- the solar semidiurnal frequency with the Coriolis force: a chain of degrees 2 to 10 of order m = 2 in the
# traditional approximation, the heating on degree 2 alone as above
Ω, n_orb = 7.2921e-5, 1.991e-7                       # spin of the Earth and its orbital mean motion [rad s^-1]
σ2 = 2 * (Ω - n_orb)
c = column(σ2)
ch = V.rotating_chain(2, 2, 10; Ω = Ω, full = false)
s0, j0 = V.face_solve(c, 2), thermal(c)
s1, j1 = V.face_solve(c, 2; chain = ch), thermal(c; chain = ch)
d0, d1 = V.gas_surface(c, j0).dp, V.gas_surface(c, j1).dp
col = V.face_solve_column(c; n = 2, chain = ch, forced = Int[], heating = Dict(2 => (J = J,)))
open(joinpath(out, "rotation.csv"), "w") do io
    println(io, "sigma,Re_k,Im_k,Re_k_rot,Im_k_rot,Re_kJ,Im_kJ,Re_kJ_rot,Im_kJ_rot,Re_dpJ,Im_dpJ,Re_dpJ_rot,Im_dpJ_rot")
    @printf(io, "%.6e,%.10e,%.10e,%.10e,%.10e,%.8e,%.8e,%.8e,%.8e,%.6e,%.6e,%.6e,%.6e\n", σ2, real(s0.k), imag(s0.k),
            real(s1.k), imag(s1.k), real(j0.k), imag(j0.k), real(j1.k), imag(j1.k), real(d0), imag(d0), real(d1),
            imag(d1))
end
@printf("σ = %.4e rad/s, no rotation: k = %.6f %+.3e im, Φ_J = %+.3e %+.3e im, δp = %.2f Pa\n", σ2, real(s0.k),
        imag(s0.k), real(j0.k), imag(j0.k), abs(d0))
@printf("σ = %.4e rad/s, rotation:    k = %.6f %+.3e im, Φ_J = %+.3e %+.3e im, δp = %.2f Pa, closure %.1e\n", σ2,
        real(s1.k), imag(s1.k), real(j1.k), imag(j1.k), abs(d1), V.gas_budget(c, col).closure)

# ---- grid check: the thermal tide at 20 and 40 cells per scale height, and, with weak cooling and drag, over
# 4 to 640 cells per scale height at 1e-9 rad/s
for σ in (1e-7, 1e-5, 1.4e-4)
    j20, j40 = thermal(column(σ)).ks[1], thermal(column(σ; per_H = 40)).ks[1]
    @printf("grid check σ = %.1e: |Φ_J(20) - Φ_J(40)| / |Φ_J(40)| = %.1e\n", σ, abs(j20 - j40) / abs(j40))
end
weak(per_H) = V.with_gas(interior(1e-9), gp; σ_C = 1e-7, σ_R = 5e-7, σ_Rr = 5e-7, x_top = 15.0, per_H = per_H)
cr = weak(640); jr = thermal(cr).ks[1]
open(joinpath(out, "grid_weak.csv"), "w") do io
    println(io, "per_H,gas_nodes,slaved,Re_kJ,Im_kJ,rel_err")
    for ph in (4, 8, 12, 16, 20, 40, 80, 160, 320)
        c = weak(ph); sj = thermal(c); e = abs(sj.ks[1] - jr) / abs(jr)
        ng = count(i -> V.gas_node(c, i), eachindex(c.grid.r))
        @printf(io, "%d,%d,%d,%.10e,%.10e,%.3e\n", ph, ng, slaved(c, sj), real(sj.ks[1]), imag(sj.ks[1]), e)
        @printf("weak cooling, %3d cells per H: %4d gas nodes, %4d slaved, Φ_J %.1e off\n", ph, ng, slaved(c, sj), e)
    end
end
