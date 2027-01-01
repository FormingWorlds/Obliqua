# Gas class (included in module Veitchii): a hydrostatic ideal-gas column above the ground, one more piece of the
# column (`with_gas`).
#
# The gas is the inviscid class with the gas law of radiative relaxation (Newtonian cooling at rate σ_C):
#     δp = -K_eff ∇·u - S_U U,   K_eff = Γ1 p0 (iσ + σ_C) / (iσ + D σ_C),
# with D = Γ1 (1 - ∇) and S_U = 0 when the temperature relaxes at fixed pressure (`law = :fixed_p`), and D = Γ1,
# S_U = Γ1 p0 σ_C (dlnT/dr) / (iσ + Γ1 σ_C) when the Eulerian temperature relaxes (`:eulerian`). Its nodes are nodes
# of type :inviscid in a piece of class :gas and store (U, Phi, D, Psi~) per degree, Psi~ = Psi + 4πGρU in place of
# the Psi of the inviscid class (`point_vars`); their matrix (`gas_dparts`) carries the density slope of the profile
# and its buoyancy without cancellation. The cells are Hermite-Simpson cells in (U, Phi, D, Psi~); the slaved rule
# slaves the gas as an inviscid run (invslaved.jl), under a heating source with a particular part (gasheat.jl). The
# rows on physical states (the ground link, the top) take Psi = Psi~ - 4πGρU (`gas_psi_rows!`), and the column's rows
# are equilibrated before the sweep (`equilibrate_rows`).
# The background is the gas's own hydrostatic profile in x = ln(p_s / p) (`GasProfile`), under the net gravity
# a(r) = G (M + m(r)) / r^2 - c r of the mass M below the gas, the gas mass m(r) below r and a mean centrifugal term
# (AGNI's net acceleration with its self-gravity), so that a' = 4πGρ - 2a/r + δ, δ = -3c, as the equations of motion
# assume; with c > 0 the radial momentum row gains ρ δ U.
# Top: the radiation condition of the local, frozen-coefficient column (no incoming free wave; the gas above the top,
# forced by the tide, can still send energy down) and the potential of a column with no mass above it. Love numbers
# and the tidal work are referenced to the ground radius R.
# Thermal forcing (`face_solve(...; heating)`, `gas_heating`): heating J per unit mass adds S_J J / K_eff to the
# divergence, S_J = (Γ1 - 1) ρ / (iσ + D σ_C), a source in the U row of every gas cell (a gap right-hand side of the
# sweep) and a particular solution at the top for J ~ exp(-b_J x); a heat flux Q_s absorbed at the ground lifts the gas
# by [U] = (Γ1 - 1) Q_s / (Γ1 p0 (iσ + σ_C)) across the ground link (Φ, Ψ and X stay continuous).
# In a rotating chain the top condition is that of the whole chain block (`gas_top_rows_chain`), since the Coriolis
# force couples the degrees there too. Not here yet: grid adaptation in the gas.

# ---- profile

"""
    Pchip(x, y)

Monotone piecewise cubic Hermite interpolant of y(x) (Fritsch-Butland slopes and the end rule of SciPy's
`PchipInterpolator`). Evaluated by calling it; only inside [x[1], x[end]].
"""
struct Pchip
    x::Vector{Float64}
    y::Vector{Float64}
    d::Vector{Float64}
end

function pchip_edge(h0, h1, m0, m1)
    d = ((2h0 + h1) * m0 - h0 * m1) / (h0 + h1)
    sign(d) != sign(m0) && return 0.0
    (sign(m0) != sign(m1) && abs(d) > 3abs(m0)) && return 3m0
    return d
end

function Pchip(x::AbstractVector, y::AbstractVector)
    n = length(x)
    check_arg(n >= 2 && length(y) == n && all(diff(x) .> 0), "Pchip: need increasing x and one y per x")
    h = diff(x); m = diff(y) ./ h
    d = fill(m[1], n)
    if n > 2
        for k in 2:n-1
            m1, m2 = m[k-1], m[k]
            if sign(m1) != sign(m2) || m1 == 0 || m2 == 0
                d[k] = 0.0
            else
                w1 = 2h[k] + h[k-1]; w2 = h[k] + 2h[k-1]
                d[k] = (w1 + w2) / (w1 / m1 + w2 / m2)
            end
        end
        d[1] = pchip_edge(h[1], h[2], m[1], m[2]); d[n] = pchip_edge(h[n-1], h[n-2], m[n-1], m[n-2])
    end
    return Pchip(Float64.(x), Float64.(y), d)
end

# cubic Hermite on [x_j, x_j+1] with end values y and slopes d
function hermite(x, y, d, t)
    j = clamp(searchsortedlast(x, t), 1, length(x) - 1)
    h = x[j+1] - x[j]; s = (t - x[j]) / h
    return (1 + 2s) * (1 - s)^2 * y[j] + s * (1 - s)^2 * h * d[j] + s^2 * (3 - 2s) * y[j+1] + s^2 * (s - 1) * h * d[j+1]
end
(f::Pchip)(t::Real) = hermite(f.x, f.y, f.d, t)

# derivative of the interpolant at t (of the cubic Hermite on t's interval)
function pchip_slope(f::Pchip, t::Real)
    x, y, d = f.x, f.y, f.d
    j = clamp(searchsortedlast(x, t), 1, length(x) - 1)
    h = x[j+1] - x[j]; s = (t - x[j]) / h
    return 6s * (1 - s) * (y[j+1] - y[j]) / h + (1 - s) * (1 - 3s) * d[j] + s * (3s - 2) * d[j+1]
end

"""
    GasProfile

Hydrostatic ideal-gas background on levels x = ln(p_s / p) (0 at the ground): temperature, specific gas constant
and Γ1 as monotone interpolants, ∇ of the gas law as one (`nothing`: dlnT/dlnp of the T interpolant), the radius r,
dr/dx = H, the gas mass m below r and dm/dx at the levels (r and m between levels by cubic Hermite on them), the
ground pressure and radius, GM of the mass below the gas and the centrifugal coefficient c.
"""
struct GasProfile
    x::Vector{Float64}
    T::Pchip
    Rs::Pchip
    Γ1::Pchip
    ∇::Union{Pchip, Nothing}
    r::Vector{Float64}
    dr::Vector{Float64}
    m::Vector{Float64}
    dm::Vector{Float64}
    p_s::Float64
    R::Float64
    GM::Float64
    cent::Float64
end

"""
    gas_profile(p, T; Rs, Γ1, nabla=nothing, R, GM, cent=0.0, substeps=16) -> GasProfile

Gas background from levels ordered from the ground up (p decreasing): pressure [Pa], temperature [K], specific gas
constant [J/kg/K] and Γ1 (numbers or one per level), ∇ of the gas law (default: dlnT/dlnp of the T interpolant at
every x, so that with one Rs no buoyancy is left when the temperature relaxes), ground radius R [m], GM [m^3 s^-2]
of the mass below the gas and the centrifugal coefficient c [s^-2] of a = G (M + m) / r^2 - c r. The radius and the
gas mass m below it [kg] follow dr/dx = Rs T / a and dm/dx = 4π r^2 p / a (hydrostatic, RK4 with `substeps` per
level gap).
"""
function gas_profile(p::AbstractVector, T::AbstractVector; Rs, Γ1, nabla = nothing, R::Real, GM::Real,
                     cent::Real = 0.0, substeps::Integer = 16)
    n = length(p)
    check_arg(n >= 3 && length(T) == n, "gas_profile: need at least three levels and one T per level")
    check_arg(all(diff(p) .< 0) && p[end] > 0, "gas_profile: p must decrease from the ground and stay positive")
    vec(v, s) = (check_arg(v isa Real || length(v) == n, "gas_profile: $s needs one value per level or one");
                 v isa Real ? fill(Float64(v), n) : Float64.(v))
    Rsv, g1v = vec(Rs, "Rs"), vec(Γ1, "Γ1")
    check_arg(all(>(0), T) && all(>(0), Rsv) && all(>(1), g1v), "gas_profile: need T > 0, Rs > 0, Γ1 > 1")
    check_arg(R > 0 && GM > 0 && cent >= 0, "gas_profile: need R > 0, GM > 0, cent >= 0")
    x = log.(p[1] ./ p)
    nab = nabla === nothing ? nothing : Pchip(x, vec(nabla, "nabla"))
    fT, fR = Pchip(x, T), Pchip(x, Rsv)
    accel(r, m) = (GM + G * m) / r^2 - cent * r
    # (dr/dx, dm/dx) at x = t of the state y = (r, m)
    f(t, y) = (a = accel(y[1], y[2]); (fR(t) * fT(t) / a, 4π * y[1]^2 * p[1] * exp(-t) / a))
    r = zeros(n); m = zeros(n); r[1] = R
    for j in 1:n-1
        h = (x[j+1] - x[j]) / substeps; t = x[j]; y = (r[j], m[j])
        for _ in 1:substeps
            k1 = f(t, y); k2 = f(t + h / 2, y .+ h / 2 .* k1)
            k3 = f(t + h / 2, y .+ h / 2 .* k2); k4 = f(t + h, y .+ h .* k3)
            y = y .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4); t += h
        end
        r[j+1], m[j+1] = y
    end
    check_arg(all(>(0), accel.(r, m)), "gas_profile: the centrifugal term exceeds gravity in the gas")
    d = [f(x[j], (r[j], m[j])) for j in 1:n]
    return GasProfile(x, fT, fR, Pchip(x, g1v), nab, r, first.(d), m, last.(d), Float64(p[1]),
                      Float64(R), Float64(GM), Float64(cent))
end

gas_radius(gp::GasProfile, x::Real) = hermite(gp.x, gp.r, gp.dr, x)
gas_mass(gp::GasProfile, x::Real) = hermite(gp.x, gp.m, gp.dm, x)

# x at radius r (Newton on the Hermite radius, from the linear guess in its level gap)
function gas_x(gp::GasProfile, r::Real)
    check_arg(gp.r[1] <= r <= gp.r[end] * (1 + 1e-12), "gas_x: r = $r outside the gas profile")
    j = clamp(searchsortedlast(gp.r, r), 1, length(gp.r) - 1)
    t = gp.x[j] + (r - gp.r[j]) / (gp.r[j+1] - gp.r[j]) * (gp.x[j+1] - gp.x[j])
    for _ in 1:20
        b = gas_background(gp, t)
        dt = (r - b.r) / b.H
        t += dt
        abs(dt) < 1e-14 * max(1.0, abs(t)) && break
    end
    return clamp(t, gp.x[1], gp.x[end])
end

"""
    gas_background(gp, x) -> NamedTuple

Background at x: radius, T, Rs, Γ1, ∇ of the gas law, ∇RT = dln(Rs T)/dlnp of the profile's T and Rs (so that
dρ/dr = (ρ / H)(∇RT - 1)), net gravity a (with the gas mass below r), the part δ = a' + 2a/r - 4πGρ = -3c of its
gradient not from the mass, pressure, density and scale height H = Rs T / a.
"""
function gas_background(gp::GasProfile, x::Real)
    T = gp.T(x); Rs = gp.Rs(x)
    r = gas_radius(gp, x)
    a = (gp.GM + G * gas_mass(gp, x)) / r^2 - gp.cent * r
    p0 = gp.p_s * exp(-x)
    lT = pchip_slope(gp.T, x) / T
    ∇RT = -(lT + pchip_slope(gp.Rs, x) / Rs)
    ∇ = gp.∇ === nothing ? -lT : gp.∇(x)
    return (x = x, r = r, T = T, Rs = Rs, Γ1 = gp.Γ1(x), ∇ = ∇, ∇RT = ∇RT, a = a, δ = -3gp.cent, p0 = p0,
            ρ = p0 / (Rs * T), H = Rs * T / a)
end

# ---- gas law and the material of a gas point

"""
    gas_law(b, σ, σ_C, law) -> (K, S_U, S_J)

Effective bulk modulus [Pa], the source S_U [Pa/m] of the divergence row and the pressure per unit heating
S_J [Pa kg W^-1] of background point `b` (`gas_background`) at forcing frequency σ and cooling rate σ_C:
X = K ∇·u - S_U U - S_J J.
"""
function gas_law(b, σ::Real, σ_C::Real, law::Symbol)
    D = law === :fixed_p ? b.Γ1 * (1 - b.∇) : b.Γ1
    den = 1im * σ + D * σ_C
    SU = law === :fixed_p ? 0.0im : b.Γ1 * b.p0 * σ_C * (-b.∇ / b.H) / den
    return b.Γ1 * b.p0 * (1im * σ + σ_C) / den, ComplexF64(SU), (b.Γ1 - 1) * b.ρ / den
end

"""
    gas_buoyancy(b, σ, σ_C) -> ComplexF64

Buoyancy Q_b = ρ' + ρ (ρ a + S_U) / K_eff [kg m^-4] of background point `b` (`gas_background`) at forcing frequency
σ and cooling rate σ_C, the same for both laws of `gas_law`, in the form without cancellation:
Q_b = (ρ / H) [iσ (∇RT - ∇_ad) + σ_C (∇RT - ∇)] / (iσ + σ_C), ∇_ad = 1 - 1/Γ1. At σ << σ_C the terms of the sum
nearly cancel, and Q_b tends to (ρ / H)(∇RT - ∇), a buoyancy from any difference between ∇ of the law and ∇RT of
the profile, plus a part of order σ / σ_C.
"""
gas_buoyancy(b, σ::Real, σ_C::Real) =
    b.ρ / b.H * (1im * σ * (b.∇RT - (b.Γ1 - 1) / b.Γ1) + σ_C * (b.∇RT - b.∇)) / (1im * σ + σ_C)

"""
    GasColumn

The gas of a column: its profile, the cooling rate σ_C(x) [s^-1], the drag rates on the tangential (σ_R) and the
radial (σ_Rr) motion [s^-1], the relaxation law (`:fixed_p`, `:eulerian`) and the top x_top.
"""
struct GasColumn
    profile::GasProfile
    σ_C::Function
    σ_R::Float64
    σ_Rr::Float64
    law::Symbol
    x_top::Float64
end

"""
    GasAt

Material of a gas point: the inviscid material (`base`: density, net gravity, K_eff, drag), the source S_U of the
divergence row, δ of the radial momentum row (`gas_background`), S_J of the heating (`gas_law`) and the buoyancy Q
(`gas_buoyancy`).
"""
struct GasAt
    base::MaterialAt
    ρ::Float64
    g::Float64
    Ks::ComplexF64
    σR::Float64
    σRr::Float64
    SU::ComplexF64
    δ::Float64
    SJ::ComplexF64
    Q::ComplexF64
end

function gas_at_x(gc::GasColumn, x::Real, σ::Real; extra_cooling::Real = 0.0)
    b = gas_background(gc.profile, x); σC = gc.σ_C(x) + extra_cooling
    K, SU, SJ = gas_law(b, σ, σC, gc.law)
    base = MaterialAt(b.ρ, b.a, 0.0im, K, K, 0.0im, 0.0, 0.0, 0.0, 0.0, 0.0, gc.σ_R, gc.σ_Rr)
    return GasAt(base, b.ρ, b.a, K, gc.σ_R, gc.σ_Rr, SU, b.δ, SJ, gas_buoyancy(b, σ, σC))
end
gas_at(gc::GasColumn, r::Real, σ::Real) = gas_at_x(gc, gas_x(gc.profile, r), σ)

"""
    gas_phys_parts(mt::GasAt, r, ωs, ch, sc; inertial_terms) -> (A, E)

Motion matrix of a gas point on its physical state (U, Phi, X, Psi) per spheroidal degree: `gas_parts` of the inviscid
material with K_eff, plus S_U / K_eff in the U row and ρ δ in the X row of every spheroidal block (the tangential map
E is that of the inviscid material). The top rows use it (`gas_local_block`, `gas_local_chain`).
"""
function gas_phys_parts(mt::GasAt, r::Real, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool)
    P = gas_parts(mt.base, r, ωs, ch, sc; inertial_terms = inertial_terms)
    Sd = sc.Sd
    for b in 1:nblocks(ch)
        o = 4(b - 1)
        P.A[o+1, o+1] += sc.R0 * mt.SU / mt.Ks
        P.A[o+3, o+1] += sc.R0 * mt.ρ * mt.δ * Sd[1] / Sd[3]
    end
    return P
end

"""
    gas_dparts(mt::GasAt, r, ωs, ch, sc; inertial_terms) -> (A, E)
    gas_dparts!(S, mt::GasAt, r, ωs, ch, sc; inertial_terms) -> (A, E)

Motion matrix A of a gas point in the cell variables of the inviscid class, (U, Phi, D, Psi~) per spheroidal degree
(D = a U - ρ Phi - X with a = ρ g, Psi~ = Psi + 4πGρ U), with the density slope of the gas profile, and the map E
from (U, Phi, D, Psi) to the tangential motion. It is `inviscid_parts!` of the inviscid material with K_eff, with
S_U / K_eff in the U row and the buoyancy written from Q_b (`gas_buoyancy`), so that no entry is a difference of
large terms: Q_b (g U - Phi) + ρ S_U / K_eff Phi in the D row, 4πG Q_b U in the Psi~ row. It is the exact change of
variables of `gas_phys_parts`, whose matrix assumes g' = 4πGρ - 2g/r + δ, as the profile's a(r) satisfies (its gas
mass included). `gas_dparts!` writes into the scratch `S` (`InviscidScratch`).
"""
gas_dparts(mt::GasAt, r::Real, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool) =
    gas_dparts!(InviscidScratch(ch; cells = false), mt, r, ωs, ch, sc; inertial_terms = inertial_terms)
function gas_dparts!(S::InviscidScratch, mt::GasAt, r::Real, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool)
    P = inviscid_parts!(S, mt.base, r, ωs, ch, sc; inertial_terms = inertial_terms)
    A = P.A
    ρ, a, _ = inviscid_coeffs(mt.base, sc); g = a / ρ; G4 = 4π * (G / sc.G0)
    s = sc.R0 * mt.SU / mt.Ks; Qb = sc.R0 * mt.Q / sc.ρ0
    rad = ρ * ((inertial_terms ? ωs^2 : 0.0) - 1im * ωs * mt.σRr / sc.ω0)
    for b in 1:nblocks(ch)
        u, p, d, ps = 4b - 3, 4b - 2, 4b - 1, 4b
        # S.P holds the Coriolis force on the tangential motion that inviscid_parts! added to A
        A[u, u] += s
        A[d, u] = g * Qb + rad + S.P[d, u]
        A[d, p] = ρ * s - Qb
        A[ps, u] = G4 * Qb
    end
    return P
end

# a gas point as an inviscid node: its matrix and tangential map in the D variables (`gas_dparts`), the coefficients
# of its change of variables (`vars.jl`), and no added slope (its matrix carries the profile's)
inviscid_parts(mt::GasAt, r::Real, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool) =
    gas_dparts(mt, r, ωs, ch, sc; inertial_terms = inertial_terms)
inviscid_parts!(S::InviscidScratch, mt::GasAt, r::Real, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool) =
    gas_dparts!(S, mt, r, ωs, ch, sc; inertial_terms = inertial_terms)
inviscid_coeffs(mt::GasAt, sc::Scales) = inviscid_coeffs(mt.base, sc)
add_density_slope!(A::AbstractMatrix, ρp::Real, mt::GasAt, ch::Chain, sc::Scales) = A
node_matrix(mt::GasAt, r::Real, cls::Symbol, ωs::Real, n::Int, sc::Scales; inertial_terms::Bool) =
    gas_dparts(mt, r, ωs, Chain(n), sc; inertial_terms = inertial_terms).A
node_matrix(mt::GasAt, r::Real, cls::Symbol, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool, work = nothing,
            scratch = nothing) =
    scratch === nothing ? gas_dparts(mt, r, ωs, ch, sc; inertial_terms = inertial_terms).A :
    copy(gas_dparts!(scratch, mt, r, ωs, ch, sc; inertial_terms = inertial_terms).A)
function node_matrix!(X::AbstractMatrix, mt::GasAt, r::Real, cls::Symbol, ωs::Real, ch::Chain, sc::Scales;
                      inertial_terms::Bool, scratch = nothing)
    A = node_matrix(mt, r, cls, ωs, ch, sc; inertial_terms = inertial_terms, scratch = scratch)
    M = size(A, 1)
    X[1:M, 1:M] .= A
    return X
end

# node i in a gas piece
gas_node(fs, i::Int) = has_gas(fs) && fs.pieces[fs.grid.piece[i]].cls === :gas

"""
    point_vars(cls, mt::GasAt, ch, sc) -> PointVars

Change of variables of a gas point: D in the slot of X, as the inviscid class, and Psi~ = Psi + 4πGρU stored in the
slot of Psi (c = 0: the node and cell variables share it). Under heating the displacement grows as 1/σ at σ << σ_C
(a steady circulation, whose mass redistribution vanishes) and dominates Psi, by 1.6e5 to 1.6e9 from 1e-9 to 1e-13
rad/s in the isothermal test gas, while Psi~ stays finite: even a 256-bit solve of the rows formed on the stored Psi
put Im k_J 2% off at 1e-11 rad/s and lost it at 1e-13. The physical Psi of a gas node: `gas_psi!`.
"""
point_vars(cls::Symbol, mt::GasAt, ch, sc) =
    cls === :inviscid ? PointVars(inviscid_coeffs(mt, sc)[1:2]..., 0.0, nblocks(as_chain(ch))) : NOVARS

"""
    gas_psi_rows!(fs, i, R, ch) -> R
    gas_psi!(fs, i, y, ch) -> y

At a gas node i, rows R on its physical state (U, Phi, X, Psi per block) rewritten to act on the stored Psi~ (R[:, U]
-= c R[:, Psi], c = 4πGρ non-dimensional), and the physical Psi = Psi~ - c U written into its state y; nothing at
another node.
"""
function gas_psi_rows!(fs, i::Int, R::AbstractMatrix, ch)
    gas_node(fs, i) || return R
    c = inviscid_coeffs(fs.mat[i], fs.scales)[3]
    for b in 1:nblocks(as_chain(ch))
        o = 4(b - 1)
        @views R[:, o+1] .-= c .* R[:, o+4]
    end
    return R
end
function gas_psi!(fs, i::Int, y::AbstractVector, ch)
    gas_node(fs, i) || return y
    c = inviscid_coeffs(fs.mat[i], fs.scales)[3]
    foreach(b -> y[4b] -= c * y[4b-3], 1:nblocks(as_chain(ch)))
    return y
end

"""
    gas_flux(fs, i, z, ch) -> Float64

Energy flux [W per |U_T|^2] upward through the sphere of gas node i of stored state z (U, Phi, D, Psi~):
(σ/2) r^2 Σ Im[conj(Phi) Psi~ / (4πG) - D conj(U)] over the spheroidal blocks, `inviscid_flux` with Psi = Psi~ - 4πGρU
and X = ρgU - ρ Phi - D, whose terms ρ Im[conj(Phi) U] of order 1/σ under heating cancel exactly.
"""
function gas_flux(fs, i::Int, z::AbstractVector, ch::Chain)
    Sd = fs.scales.Sd; F = 0.0
    for b in 1:nblocks(ch)
        o = 4(b - 1)
        U, Φ, D, Ψt = Sd[1] * z[o+1], Sd[5] * z[o+2], Sd[3] * z[o+3], Sd[6] * z[o+4]
        F += imag(conj(Φ) * Ψt / (4π * G)) - imag(D * conj(U))
    end
    return 0.5 * fs.σ * fs.grid.r[i]^2 * F
end

# material at radius r [m] of piece P (a gas piece: the gas point, `gas_at`)
piece_material(fs, r::Real, P) = P.cls === :gas ? gas_at(fs.gas, r, fs.σ) : material_at(fs.material, r, P)

"""
    gas_parts(mt, r, ωs, ch, sc; inertial_terms) -> (A, E)

Motion matrix A (4K x 4K) of an inviscid node on its physical state (U, Phi, X, Psi) per spheroidal degree, and the map
E from that state to the tangential motion: the Schur complement of the fluid chain matrix at μ = 0 on its algebraic
rows (the V and W rows of that matrix hold 1/μ and are not used). The gas builds on it (`gas_phys_parts`).
"""
function gas_parts(mt::MaterialAt, r::Real, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool)
    (inertial_terms || mt.σR > 0) ||
        throw(ArgumentError("gas node at r = $r without inertia or drag: its tangential motion is undetermined"))
    lay = block_layout(:fluid, ch)
    F = zeros(ComplexF64, lay.M, lay.M)
    for (b, l) in enumerate(ch.degrees)
        o = lay.offs[b]
        F[o+1:o+6, o+1:o+6] .= node_matrix(mt, r, :fluid, ωs, l, sc; inertial_terms = inertial_terms)
    end
    for (t, l) in enumerate(ch.tdeg)
        o = lay.toffs[t]
        F[o+1:o+2, o+1:o+2] .= toroidal_matrix(mt, r, l, ωs, sc)
    end
    coriolis_at(ch, :inviscid) && mt.cor && coriolis!(F, mt, :fluid, ωs, ch, sc, lay)
    kept, el, al = inviscid_index(ch)
    # 0 = F[al, kept] y + F[al, el] e  =>  e = E y
    E = -(F[al, el] \ F[al, kept])
    A = F[kept, kept] .+ F[kept, el] * E
    return (A = A, E = E)
end


# ---- the gas piece of a column

has_gas(fs) = haskey(fs, :gas)

"""
    with_gas(fs, gp; σ_C=0.0, σ_R=0.0, σ_Rr=0.0, law=:fixed_p, x_top=15.0, per_H=20) -> face specification

The column `fs` (face_spec) with a gas piece on top: profile `gp` (its ground radius is the top of `fs`), cooling
rate σ_C [s^-1] (a number or a function of x), drag rates on the tangential (σ_R) and the radial (σ_Rr) motion
[s^-1], relaxation `law` and top at x_top scale heights. The gas nodes (`gas_nodes`) are the profile levels below x_top
and x_top, each level gap cut evenly into cells no wider than 1 / per_H in x. The gas cells are Hermite-Simpson cells
in (U, Phi, D, Psi~) for every cell rule.
"""
function with_gas(fs, gp::GasProfile; σ_C = 0.0, σ_R::Real = 0.0, σ_Rr::Real = 0.0, law::Symbol = :fixed_p,
                  x_top::Real = 15.0, per_H::Real = 20)
    check_option("with_gas", "law", law, (:fixed_p, :eulerian))
    check_arg(!has_gas(fs), "with_gas: the column has a gas piece already")
    check_arg(0 < x_top <= gp.x[end], "with_gas: x_top = $x_top outside the profile (0, $(gp.x[end])]")
    check_arg(σ_R >= 0 && σ_Rr >= 0 && per_H > 0, "with_gas: need σ_R >= 0, σ_Rr >= 0 and per_H > 0")
    check_arg(σ_C isa Function || σ_C >= 0, "with_gas: σ_C = $σ_C must be >= 0 (passivity)")
    R = fs.grid.r[end]
    check_arg(abs(gp.R - R) <= 1e-9 * R, "with_gas: the profile starts at r = $(gp.R), the column ends at $R")
    gc = GasColumn(gp, σ_C isa Function ? σ_C : (x -> Float64(σ_C)), Float64(σ_R), Float64(σ_Rr), law, Float64(x_top))
    xs = gas_nodes(gp, x_top, per_H); nc = length(xs) - 1
    rg = [gas_radius(gp, x) for x in xs]; rg[1] = R
    fg = fs.grid; Np = length(fs.pieces)
    grid = FaceGrid(vcat(fg.r, rg), vcat(fg.piece, fill(Np + 1, nc + 1)), vcat(fg.types, fill(:inviscid, nc + 1)),
                    vcat(fg.link, true, fill(false, nc)))
    mat = Vector{Union{MaterialAt,GasAt}}(vcat(fs.mat, [gas_at_x(gc, x, fs.σ) for x in xs]))
    P = ColumnPiece(R, rg[end], :gas, σ_R > 0 || σ_Rr > 0, false, false, false)
    return merge(fs, (pieces = vcat(fs.pieces, P), grid = grid, mat = mat, gas = gc))
end

"""
    gas_nodes(gp, x_top, per_H) -> Vector{Float64}

Gas nodes in x from 0 to x_top: every level of the profile below x_top (a level within 1e-9 of x_top is dropped) and
x_top, with each gap cut evenly into the fewest cells no wider than 1 / per_H (two cells at least). The interpolants
of the profile are cubic between levels and their second derivatives jump at each level, so no cell holds a level.
"""
function gas_nodes(gp::GasProfile, x_top::Real, per_H::Real)
    lv = [filter(<(x_top - 1e-9), gp.x); Float64(x_top)]
    xs = [lv[1]]
    for j in 1:length(lv)-1
        m = max(1, ceil(Int, (lv[j+1] - lv[j]) * per_H - 1e-9))
        append!(xs, lv[j] .+ (lv[j+1] - lv[j]) .* (1:m) ./ m)
    end
    length(xs) == 2 && (xs = [xs[1], (xs[1] + xs[2]) / 2, xs[2]])
    xs[end] = x_top
    return xs
end

# forcing potential at the top node for a unit potential at the ground radius, the factor of the Love number at R and
# the radius the Love number refers to (the top node without a gas piece)
top_forcing(fs, l::Int) = has_gas(fs) ? (fs.grid.r[end] / fs.gas.profile.R)^l : 1
love_scale(fs, l::Int) = has_gas(fs) ? (fs.grid.r[end] / fs.gas.profile.R)^(l + 1) : 1
love_radius(fs) = has_gas(fs) ? fs.gas.profile.R : fs.grid.r[end]

# material and D-form matrix of the midpoint of gas cell i, and its width h (in r / R0)
function gas_cell_mid(fs, i::Int, ch::Chain)
    fg = fs.grid; sc = fs.scales
    rm = 0.5 * (fg.r[i] + fg.r[i+1]); mtm = gas_at(fs.gas, rm, fs.σ)
    Am = gas_dparts(mtm, rm, fs.σ / sc.ω0, ch, sc; inertial_terms = fs.inertial_terms).A
    return mtm, Am, (fg.r[i+1] - fg.r[i]) / sc.R0
end

"""
    gas_cell_rows(fs, A, i, ch) -> (Cu, Du, Cl, Dl)

Hermite-Simpson rows of gas cell i -> i+1 on the stored node states (U, Phi, D, Psi): condensed (`simpson_rows`) from
the D-form matrices of the two nodes (A[i], A[i+1]) and the midpoint, which carry the slope of the profile, and mapped
from the cell variables (U, Phi, D, Psi~) to the stored states (as `inviscid_cell_rows`).
"""
function gas_cell_rows(fs, A::Vector, i::Int, ch::Chain)
    _, Am, h = gas_cell_mid(fs, i, ch)
    Cu, Du, Cl, Dl = simpson_rows(A[i], Am, A[i+1], h, block_layout(:inviscid, ch).upper, similar(Am), similar(Am))
    va, vb = point_vars(:inviscid, fs.mat[i], ch, fs.scales), point_vars(:inviscid, fs.mat[i+1], ch, fs.scales)
    cell_rows!(va, Cu); cell_rows!(va, Cl); cell_rows!(vb, Du); cell_rows!(vb, Dl)
    return Cu, Du, Cl, Dl
end

"Gas cell: Hermite-Simpson in the cell variables (U, Phi, D, Psi~) of the gas (gas.jl)."
struct GasCell <: GapCell end

# whether a gap cell is an end cell (a heated one: `HeatedCell`)
is_end(::GapCell) = false
is_end(::EndCell) = true

cell_heating(::GasCell, fs, sol, i::Int, ch, ω::Real; layer_tol::Real = 1e-12, T = nothing) =
    gas_cell_heating(fs, sol, i, ch, ω)

"""
    gas_cell_heating(fs, sol, i, n, ω; cell=GasCell()) -> 4-vector

Dissipation of gas cell i of kind `cell` (a full, slaved or end cell): the energy flux through its faces
(`gas_flux` of the node states), split into drag (Simpson's rule on the tangential and radial motion, the midpoint
from the cell's stage value, `cell_stage`; in an end cell with the layer in closed form, `gas_end_drag`) and the rest,
radiative damping, in the bulk channel; under thermal forcing the work of the heating on the motion (`gas_cell_work`)
is added back to it.
"""
function gas_cell_heating(fs, sol, i::Int, n, ω::Real; cell::GapCell = GasCell())
    ch = as_chain(n)
    ra, rb = fs.grid.r[i], fs.grid.r[i+1]; rm = 0.5 * (ra + rb)
    total = gas_flux(fs, i + 1, sol.z[i+1], ch) - gas_flux(fs, i, sol.z[i], ch)
    heat = get(sol, :heating, nothing)
    drag_on = fs.gas.σ_R > 0 || fs.gas.σ_Rr > 0
    zm = (heat !== nothing || (drag_on && !is_end(cell))) ? cell_stage(cell, fs, sol, i, ch) : nothing
    heat === nothing || (total += cell_work(fs, heat, sol, i, cell, zm))
    drag_on || return [0.0, total, 0.0, 0.0]
    dens(mt, r, z) = real(dot(z, gas_drag_form(fs, mt, r, ch, ω) * z))
    drag = is_end(cell) ? gas_end_drag(fs, sol, i, cell, ch, ω) :
           (rb - ra) / 6 * (dens(fs.mat[i], ra, sol.z[i]) + 4dens(gas_at(fs.gas, rm, fs.σ), rm, zm) +
                            dens(fs.mat[i+1], rb, sol.z[i+1]))
    return [0.0, total - drag, 0.0, drag]
end

"""
    gas_drag_form(fs, mt, r, ch, ω) -> Matrix

Drag power density r^2 ρ ω^2 (σ_R L |V|^2 + σ_Rr |U|^2) / 2 at radius `r` [m] of gas point `mt` as the Hermitian form W
of the stored state z (non-dimensional): the density is z' W z, in W per m per |U_T|^2.
"""
function gas_drag_form(fs, mt, r::Real, ch::Chain, ω::Real)
    sc = fs.scales; Sd = sc.Sd; K = nblocks(ch)
    E = inviscid_parts(mt, r, fs.σ / sc.ω0, ch, sc; inertial_terms = fs.inertial_terms).E
    W = zeros(ComplexF64, size(E, 2), size(E, 2))
    rows = vcat(collect(enumerate(ch.degrees)), [(K + t, l) for (t, l) in enumerate(ch.tdeg)])
    for (j, l) in rows
        v = E[j, :]
        W .+= (mt.σR * l * (l + 1) * Sd[2]^2) .* (conj.(v) .* transpose(v))
    end
    for b in 1:K
        W[4(b-1)+1, 4(b-1)+1] += mt.σRr * Sd[1]^2
    end
    return (0.5 * r^2 * mt.ρ * ω^2) .* W
end

"""
    gas_end_drag(fs, sol, i, c, ch, ω; ys=nothing, f=nothing) -> Float64

Drag of gas end cell i (`EndCell`, W per |U_T|^2): Simpson's rule on the slow part (x^ embedded on the slow manifold at
the nodes and the midpoint) plus the layer of each full node in closed form, as `decoupled_cell_heating`: with the layer
V exp(Λ s) c (s the distance from the node into the cell) and the slow state u at the node, 2 Re(u' W V I1 c) + c' X c.
Simpson's rule on the node value would spread a layer of thickness 1 / |λ| over the cell. Under heating the particular
states `ys` and the slow sources `f` at a, m, b (`HeatedCell`).
"""
function gas_end_drag(fs, sol, i::Int, c::EndCell, ch::Chain, ω::Real; ys = nothing, f = nothing)
    ra, rb = fs.grid.r[i], fs.grid.r[i+1]; rm = 0.5 * (ra + rb)
    us, lays = end_cell_parts(fs, sol, i, c; ys = ys, f = f)
    Ws = (gas_drag_form(fs, fs.mat[i], ra, ch, ω), gas_drag_form(fs, gas_at(fs.gas, rm, fs.σ), rm, ch, ω),
          gas_drag_form(fs, fs.mat[i+1], rb, ch, ω))
    drag = (rb - ra) / 6 * real(dot(us[1], Ws[1] * us[1]) + 4dot(us[2], Ws[2] * us[2]) + dot(us[3], Ws[3] * us[3]))
    for (q, V, Λ, Eh, I1, cc) in lays
        Wv = V' * Ws[q] * V
        X = sylvester(Matrix(Λ'), Λ, -(Eh' * Wv * Eh - Wv))
        drag += real(2 * dot(us[q], Ws[q] * (V * (I1 * cc))) + dot(cc, X * cc))
    end
    return drag
end

"""
    end_cell_parts(fs, sol, i, c; ys=nothing, f=nothing) -> (us, lays)

Parts of the solution in the end cell i (`EndCell`): the stored states `us` at a, m, b on the slow manifold (x^ of the
nodes, Hermite-Simpson at the midpoint, embedded with the maps), and per full node the layer z~(s) = V exp(Λ s) c
(s [m] the distance from the node into the cell) as (q, V, Λ, exp(Λ h), I1 = int exp(Λ s) over the cell, c), q = 1 at
a and 3 at b. Under heating with the particular states `ys` and the slow sources `f` at a, m, b (`HeatedCell`).
"""
function end_cell_parts(fs, sol, i::Int, c::EndCell; ys = nothing, f = nothing)
    slow, fast = c.slow, c.fast; h = c.h; hp = fs.grid.r[i+1] - fs.grid.r[i]
    wa, wb = tocell(c.vars[1], sol.z[i]), tocell(c.vars[3], sol.z[i+1])
    ys === nothing || (wa = wa .- ys[1]; wb = wb .- ys[3])
    xa, zta = decoupled_node(wa, c.ea, slow, fast)
    xb, ztb = decoupled_node(wb, c.eb, slow, fast)
    xm = 0.5 .* (xa .+ xb) .+ (h / 8) .* (c.Ba * xa .- c.Bb * xb)
    f === nothing || (xm .+= (h / 8) .* (f[1] .- f[3]))
    us = [tostored(c.vars[q], embed_state(Hq, xq, slow, fast) .+ (ys === nothing ? 0 : ys[q]))
          for (q, Hq, xq) in ((1, c.Ha, xa), (2, c.Hm, xm), (3, c.Hb, xb))]
    lays = []
    for (e, zt, q, sg) in ((c.ea, zta, 1, 1), (c.eb, ztb, 3, -1))
        e === nothing && continue
        # stored states of the layer modes (x = x^ + M z~, z = H x + z~), Λ in 1/m
        F = zeros(ComplexF64, length(slow) + length(fast), length(fast))
        F[slow, :] .= e.M; F[fast, :] .= I + e.H * e.M
        FQ = F * (e.D .* e.Q1)
        V = reduce(hcat, [tostored(c.vars[q], FQ[:, j]) for j in axes(FQ, 2)])
        Λ = (sg / fs.scales.R0) .* e.T11; Eh = exp(Λ .* hp)
        push!(lays, (q, V, Λ, Eh, Λ \ (Eh - I), e.Q1' * (zt ./ e.D)))
    end
    return us, lays
end

# Hermite-Simpson stage value of gas cell i, formed in the cell variables, as a stored state (U, Phi, D, Psi,
# non-dimensional); with the heating sources of the solution `sol.heating`
function cell_stage(::GasCell, fs, sol, i::Int, ch; scratch = nothing)
    fg = fs.grid; sc = fs.scales
    ωs = fs.σ / sc.ω0; kw = (inertial_terms = fs.inertial_terms,)
    ra, rb = fg.r[i], fg.r[i+1]; h = (rb - ra) / sc.R0
    mtm = gas_at(fs.gas, 0.5 * (ra + rb), fs.σ)
    Aa = node_matrix(fs.mat[i], ra, :inviscid, ωs, ch, sc; kw...)
    Ab = node_matrix(fs.mat[i+1], rb, :inviscid, ωs, ch, sc; kw...)
    wa = tocell(point_vars(:inviscid, fs.mat[i], ch, sc), sol.z[i])
    wb = tocell(point_vars(:inviscid, fs.mat[i+1], ch, sc), sol.z[i+1])
    wm = 0.5 .* (wa .+ wb) .+ (h / 8) .* (Aa * wa .- Ab * wb)
    heat = get(sol, :heating, nothing)
    if heat !== nothing
        M = length(wm)
        wm .+= (h / 8) .* (gas_cell_source(fs, heat, ra, ch, M) .- gas_cell_source(fs, heat, rb, ch, M))
    end
    return tostored(point_vars(:inviscid, mtm, ch, sc), wm)
end

# ---- thermal forcing

"""
    gas_heating(heating, ch, n) -> Vector (per spheroidal block of `ch`) of (J, Q_s) or nothing

Thermal forcing of a gas column per degree: `heating` is nothing, a NamedTuple (J = J(x) or nothing, Q_s) for degree
n, or a Dict from degree to such NamedTuples. J(x) [W kg^-1] is the heating per unit mass at x = ln(p_s / p), Q_s
[W m^-2] the heat flux absorbed at the ground; both are complex amplitudes of the e^{iσt} forcing.
"""
function gas_heating(heating, ch::Chain, n::Int)
    heating === nothing && return nothing
    d = heating isa AbstractDict ? heating : Dict(n => heating)
    check_arg(all(in(ch.degrees), keys(d)), "gas_heating: heated degrees $(collect(keys(d))) not in $(ch.degrees)")
    function entry(h)
        check_arg(h isa NamedTuple && all(in((:J, :Q_s)), keys(h)), "gas_heating: give (J = J(x), Q_s = flux), got $h")
        J = get(h, :J, nothing)
        check_arg(J === nothing || J isa Function, "gas_heating: J must be a function of x")
        return (J = J, Q_s = ComplexF64(get(h, :Q_s, 0.0)))
    end
    return [haskey(d, l) ? entry(d[l]) : nothing for l in ch.degrees]
end

# heating source of every spheroidal block at gas radius r: S_J J / K in the U row (d/d(r / R0), non-dimensional),
# in the cell variables, where D = a U - ρ Phi - X and Psi~ = Psi + c U take a and c times it; M entries
function gas_cell_source(fs, heat, r::Real, ch::Chain, M::Int)
    gc = fs.gas; sc = fs.scales
    x = gas_x(gc.profile, r); mt = gas_at_x(gc, x, fs.σ)
    _, a, c = inviscid_coeffs(mt, sc)
    s = zeros(ComplexF64, M)
    for b in 1:nblocks(ch)
        h = heat[b]
        (h === nothing || h.J === nothing) && continue
        v = sc.R0 * mt.SJ * h.J(x) / (mt.Ks * sc.Sd[1])
        s[4b-3] = v; s[4b-1] = a * v; s[4b] = c * v
    end
    return s
end

"""
    gas_rhs(fs, ch, heat, Cu, Du, Cl, Dl; cells=nothing) -> (su, sl)

Gap right-hand sides of the sweep under thermal forcing `heat` (`gas_heating`), zero outside the gas: in a gas cell
the Hermite-Simpson sum of the heating source, -(h/6 (s_a + s_b) + 2h/3 s_m + h^2/12 A_m (s_a - s_b)) in the cell
variables (rows C w_a + D w_b = -s); in a slaved or end cell of the kinds `cells` (`HeatedCell`) `heated_rhs`; on
the ground link the lift of the gas [U] by the absorbed flux Q_s.
"""
function gas_rhs(fs, ch::Chain, heat, Cu, Du, Cl, Dl; cells = nothing)
    fg = fs.grid; N = length(fg.r)
    su = [zeros(ComplexF64, size(Cu[i], 1)) for i in 1:N-1]; sl = [zeros(ComplexF64, size(Cl[i], 1)) for i in 1:N-1]
    up = block_layout(:inviscid, ch).upper
    for i in 1:N-1
        fs.pieces[fg.piece[i+1]].cls === :gas || continue
        if fg.link[i]
            gas_jump_rhs!(su[i], sl[i], fs, ch, heat, i, Cu[i], Du[i], Cl[i], Dl[i])
            continue
        end
        if cells !== nothing && cells[i] isa HeatedCell
            su[i], sl[i] = heated_rhs(cells[i], Cu[i], Du[i], Cl[i], Dl[i], SlaveSpec(:inviscid, ch).up)
            continue
        end
        _, Am, h = gas_cell_mid(fs, i, ch)
        M = size(Am, 1); ra, rb = fg.r[i], fg.r[i+1]
        check_arg(size(Cu[i], 2) == size(Du[i], 2) == M, "gas_rhs: gas cell $i is slaved, its rows take no source")
        sa = gas_cell_source(fs, heat, ra, ch, M); sb = gas_cell_source(fs, heat, rb, ch, M)
        sm = gas_cell_source(fs, heat, 0.5 * (ra + rb), ch, M)
        s = (h / 6) .* (sa .+ sb) .+ (2h / 3) .* sm .+ (h^2 / 12) .* (Am * (sa .- sb))
        isup = falses(M); isup[up] .= true
        su[i] .= .-s[isup]; sl[i] .= .-s[.!isup]
    end
    return su, sl
end

# lift of the gas by the ground flux, U_gas - U_ground = (Γ1 - 1) Q_s / (Γ1 p0 (iσ + σ_C)), on the U continuity row of
# the ground link i of every heated block
function gas_jump_rhs!(su, sl, fs, ch::Chain, heat, i::Int, Cu, Du, Cl, Dl)
    t = fs.grid.types; b0 = gas_background(fs.gas.profile, 0.0)
    lo, hi = block_layout(t[i], ch), block_layout(t[i+1], ch)
    for (b, h) in enumerate(heat)
        (h === nothing || iszero(h.Q_s)) && continue
        j = (b0.Γ1 - 1) * h.Q_s / (b0.Γ1 * b0.p0 * (1im * fs.σ + fs.gas.σ_C(0.0))) / fs.scales.Sd[1]
        ulo, uhi = lo.offs[b] + 1, hi.offs[b] + 1
        found = false
        for (C, D, s) in ((Cu, Du, su), (Cl, Dl, sl)), a in axes(C, 1)
            (C[a, ulo] != 0 && D[a, uhi] != 0 && count(!iszero, view(C, a, :)) == 1 &&
             count(!iszero, view(D, a, :)) == 1) || continue
            s[a] = D[a, uhi] * j; found = true
        end
        check_arg(found, "gas_rhs: no U continuity row on the ground link (nodes $(t[i]), $(t[i+1]))")
    end
    return nothing
end

# work of the heating on the motion per unit radius at gas radius r, stored state z (X = a U - ρ Phi - D):
# (σ/2) r^2 Σ Im[S_J J conj(∇·u)]; with `forced = false` without the heating's own term of ∇·u (linear in z)
function gas_work_density(fs, heat, r::Real, z; forced::Bool = true)
    gc = fs.gas; Sd = fs.scales.Sd
    x = gas_x(gc.profile, r); mt = gas_at_x(gc, x, fs.σ)
    ρ, a, _ = inviscid_coeffs(mt, fs.scales)
    w = 0.0
    for (b, h) in enumerate(heat)
        (h === nothing || h.J === nothing) && continue
        o = 4(b - 1); sj = mt.SJ * h.J(x)
        χ = (Sd[3] * (a * z[o+1] - ρ * z[o+2] - z[o+3]) + mt.SU * Sd[1] * z[o+1] + (forced ? sj : 0)) / mt.Ks
        w += imag(sj * conj(χ))
    end
    return 0.5 * fs.σ * r^2 * w
end

# work [W] of the heating on the motion in gas cell i (Simpson's rule, midpoint from the stage value zm)
gas_cell_work(fs, heat, sol, i::Int, zm) =
    (fs.grid.r[i+1] - fs.grid.r[i]) / 6 * (gas_work_density(fs, heat, fs.grid.r[i], sol.z[i]) +
                                           4gas_work_density(fs, heat, 0.5 * (fs.grid.r[i] + fs.grid.r[i+1]), zm) +
                                           gas_work_density(fs, heat, fs.grid.r[i+1], sol.z[i+1]))
# the same by the rule of the cell's kind (a heated end cell: `heated_end_work`)
cell_work(fs, heat, sol, i::Int, ::GapCell, zm) = gas_cell_work(fs, heat, sol, i, zm)

"""
    gas_heating_work(fs, sol) -> Float64

Work [W] of the thermal forcing of the solution `sol` on the motion: the heating in the gas cells (`gas_cell_work`,
the midpoint from each cell's own stage value, `cell_stage`) and the lift of the gas by the ground flux,
-(σ/2) R^2 Im[X conj([U])]. The tidal work plus this equals the dissipation plus the energy leaving through the top
(`gas_surface`).
"""
function gas_heating_work(fs, sol)
    heat = get(sol, :heating, nothing)
    heat === nothing && return 0.0
    fg = fs.grid; ch = sol.chain; W = 0.0
    for i in 1:length(fg.r)-1
        fs.pieces[fg.piece[i+1]].cls === :gas || continue
        if fg.link[i]
            for y in sol.ys
                W -= 0.5 * fs.σ * fg.r[i]^2 * imag(y[3, i+1] * conj(y[1, i+1] - y[1, i]))
            end
        else
            c = sol.cellinfo[i]
            W += cell_work(fs, heat, sol, i, c, cell_stage(c, fs, sol, i, ch))
        end
    end
    return W
end

# ---- top of the gas

# physical 4 x 4 matrix d(U, Phi, X, Psi)/dr of degree l at gas radius r
function gas_matrix_phys(gc::GasColumn, r::Real, σ::Real, l::Int, sc::Scales, inertial_terms::Bool;
                         extra_cooling::Real = 0.0)
    mt = gas_at_x(gc, gas_x(gc.profile, r), σ; extra_cooling = extra_cooling)
    A = gas_phys_parts(mt, r, σ / sc.ω0, Chain(l), sc; inertial_terms = inertial_terms).A
    S = sc.Sd[[1, 5, 3, 6]]
    return A .* S ./ transpose(S) ./ sc.R0
end

# frozen (U, ξ = X / p0) block in x and its forcing by (Phi, Psi)
function gas_local_block(gc::GasColumn, r::Real, σ::Real, l::Int, sc::Scales, inertial_terms::Bool;
                         extra_cooling::Real = 0.0)
    b = gas_background(gc.profile, gas_x(gc.profile, r))
    A = gas_matrix_phys(gc, r, σ, l, sc, inertial_terms; extra_cooling = extra_cooling)
    H, p0 = b.H, b.p0
    M = ComplexF64[H*A[1, 1] H*A[1, 3]*p0; H*A[3, 1]/p0 H*A[3, 3]+1]
    F = ComplexF64[H*A[1, 2] H*A[1, 4]; H*A[3, 2]/p0 H*A[3, 4]/p0]
    return M, F, b
end

"""
    gas_top_rows(fs, l, forced, h=nothing) -> (Bt, bt)

Rows on the top node of degree l (on its non-dimensional states U, Phi, X, Psi~, `point_vars`):
- radiation: in the frozen (U, ξ) block of the top, ξ = X / p0, the component along the mode whose energy density grows
  upward (larger real exponent; between two propagating modes, the one that grows with a little more cooling) vanishes
  after subtracting the particular solutions for the local (Phi, Psi) and, under heating `h` (`gas_heating`), for
  J ~ exp(-b_J x) with b_J = -dlnJ/dx at the top;
- potential: Psi~ = Psi + 4πGρU = (2l+1) Phi_T(r_t) / r_t, the external field of a column with no mass above the top,
  with Phi_T(r_t) = (r_t / R)^l for a forced degree (unit at the ground radius R).
"""
function gas_top_rows(fs, l::Int, forced::Bool, h = nothing)
    gc = fs.gas; sc = fs.scales; Sd = sc.Sd
    rt = fs.grid.r[end]
    M, F, b = gas_local_block(gc, rt, fs.σ, l, sc, fs.inertial_terms)
    λ, V = eigen(M)
    exc = real(λ[1]) >= real(λ[2]) ? 1 : 2
    if abs(real(λ[1]) - real(λ[2])) < 1e-6
        λd = eigvals(gas_local_block(gc, rt, fs.σ, l, sc, fs.inertial_terms; extra_cooling = 1e-6 * abs(fs.σ))[1])
        near(w) = λd[argmin(abs.(λd .- w))]
        exc = real(near(λ[1])) >= real(near(λ[2])) ? 1 : 2
    end
    ℓ = inv(V)[exc, :]
    c = transpose(ℓ) * (M \ F)                            # ℓ (z - z_p) = 0 with z_p = -M^-1 F (Phi, Psi)
    # radiation row on (U, Phi, X, Psi), then on the stored Psi~ (Psi = Psi~ - 4πGρU)
    rad = [ℓ[1] * Sd[1], c[1] * Sd[5], ℓ[2] / b.p0 * Sd[3], c[2] * Sd[6]]
    rad[1] -= inviscid_coeffs(fs.mat[end], sc)[3] * rad[4]
    Bt = zeros(ComplexF64, 2, 4)
    Bt[1, :] .= rad ./ maximum(abs, rad)
    Bt[2, :] .= [0, 0, 0, Sd[6]]
    bt = ComplexF64[0, forced ? (2l + 1) * top_forcing(fs, l) / rt : 0]
    if h !== nothing && h.J !== nothing && !iszero(h.J(b.x))
        δ = 1e-3; Jt = h.J(b.x)
        bJ = -log(complex(h.J(b.x + δ) / h.J(b.x - δ))) / (2δ)
        mt = gas_at_x(gc, b.x, fs.σ)
        zJ = -((M + bJ * I) \ ComplexF64[b.H * mt.SJ * Jt / mt.Ks, 0])
        bt[1] = transpose(ℓ) * zJ / maximum(abs, rad)
    end
    return Bt, bt
end

# frozen (U, ξ) block of a chain in x, ordered (U, ξ) per spheroidal block, and its forcing by (Phi, Psi) per block;
# the gas_local_block of every degree on the diagonal, plus the Coriolis coupling
function gas_local_chain(gc::GasColumn, r::Real, σ::Real, ch::Chain, sc::Scales, inertial_terms::Bool;
                         extra_cooling::Real = 0.0)
    b = gas_background(gc.profile, gas_x(gc.profile, r))
    mt = gas_at_x(gc, b.x, σ; extra_cooling = extra_cooling)
    K = nblocks(ch); S = repeat(sc.Sd[[1, 5, 3, 6]], K)
    A = gas_phys_parts(mt, r, σ / sc.ω0, ch, sc; inertial_terms = inertial_terms).A .* S ./ transpose(S) ./ sc.R0
    iU, iΦ, iX, iΨ = 1:4:4K, 2:4:4K, 3:4:4K, 4:4:4K
    u, ξ = 1:2:2K, 2:2:2K
    H, p0 = b.H, b.p0
    M = zeros(ComplexF64, 2K, 2K); F = zeros(ComplexF64, 2K, 2K)
    M[u, u] .= H .* A[iU, iU]; M[u, ξ] .= (H * p0) .* A[iU, iX]
    M[ξ, u] .= (H / p0) .* A[iX, iU]; M[ξ, ξ] .= H .* A[iX, iX] + I
    F[u, u] .= H .* A[iU, iΦ]; F[u, ξ] .= H .* A[iU, iΨ]
    F[ξ, u] .= (H / p0) .* A[iX, iΦ]; F[ξ, ξ] .= (H / p0) .* A[iX, iΨ]
    return M, F, b
end

"""
    gas_top_rows_chain(fs, ch, heat=nothing) -> (Bt, bt)

`gas_top_rows` of a rotating chain: the Coriolis force couples the degrees, so the free waves of the frozen top are
the eigenvectors of the whole chain block (under the traditional approximation, one pair per Hough mode). Of its 2K
modes the K with the largest real exponents (ranked with a little more cooling, which splits undamped propagating
pairs) vanish after subtracting the particular solutions for (Phi, Psi) and the heating of every degree. Rows 2b-1
(radiation) and 2b (potential of degree b) on the top node's states (U, Phi, X, Psi~ per block).
"""
function gas_top_rows_chain(fs, ch::Chain, heat = nothing)
    gc = fs.gas; sc = fs.scales; Sd = sc.Sd
    rt = fs.grid.r[end]; K = nblocks(ch)
    M, F, b = gas_local_chain(gc, rt, fs.σ, ch, sc, fs.inertial_terms)
    λ, V = eigen(M)
    λd = eigvals(gas_local_chain(gc, rt, fs.σ, ch, sc, fs.inertial_terms; extra_cooling = 1e-6 * abs(fs.σ))[1])
    key = [real(λd[argmin(abs.(λd .- w))]) for w in λ]
    L = inv(V)[partialsortperm(key, 1:K; rev = true), :]
    C = L * (M \ F)                                        # L (z - z_p) = 0 with z_p = -M^-1 F (Phi, Psi)
    zJ = zeros(ComplexF64, 2K)
    if heat !== nothing
        mt = gas_at_x(gc, b.x, fs.σ); δ = 1e-3
        for (c, h) in enumerate(heat)
            (h === nothing || h.J === nothing || iszero(h.J(b.x))) && continue
            bJ = -log(complex(h.J(b.x + δ) / h.J(b.x - δ))) / (2δ)
            f = zeros(ComplexF64, 2K); f[2c-1] = b.H * mt.SJ * h.J(b.x) / mt.Ks
            zJ .-= (M + bJ * I) \ f
        end
    end
    Bt = zeros(ComplexF64, 2K, 4K); bt = zeros(ComplexF64, 2K)
    ct = inviscid_coeffs(fs.mat[end], sc)[3]
    for k in 1:K
        row = zeros(ComplexF64, 4K)
        row[1:4:4K] .= L[k, 1:2:2K] .* Sd[1]; row[3:4:4K] .= L[k, 2:2:2K] ./ b.p0 .* Sd[3]
        row[2:4:4K] .= C[k, 1:2:2K] .* Sd[5]; row[4:4:4K] .= C[k, 2:2:2K] .* Sd[6]
        row[1:4:4K] .-= ct .* row[4:4:4K]                  # on the stored Psi~ (Psi = Psi~ - 4πGρU)
        s = maximum(abs, row)
        Bt[2k-1, :] .= row ./ s
        bt[2k-1] = transpose(L[k, :]) * zJ / s
        o = 4(k - 1); l = ch.degrees[k]
        Bt[2k, o+4] = Sd[6]                                # Psi~ = Psi + 4πGρU
        bt[2k] = l in ch.forced ? (2l + 1) * top_forcing(fs, l) / rt : 0
    end
    return Bt, bt
end

"""
    gas_surface(fs, sol; l=sol.n) -> NamedTuple

Ground values of degree l of a column with a gas piece, per unit forcing (unit potential at R and/or the heating of
`face_solve`): the pressure change δp = -X [Pa] at the ground, its ratio to ρ_s (1 in the static limit of a thin
column under the tide), the potential at the ground less the unit forcing of a tidally forced degree, k_g (inside
the gas: the potential Love number at the ground), and the energy leaving through the top F_top [W]: the wave flux
-(σ/2) r^2 Im[X conj(U)] and the work (σ/2) r^2 ρ Im[conj(Phi) U] of the potential on the gas crossing the top (the
term 4πGρU of the potential row). The tidal work is the dissipation plus F_top.
"""
function gas_surface(fs, sol; l::Int = sol.n)
    check_arg(has_gas(fs), "gas_surface: the column has no gas piece")
    fg = fs.grid; N = length(fg.r)
    ig = findfirst(i -> fs.pieces[fg.piece[i]].cls === :gas, 1:N)
    b = something(findfirst(==(l), sol.chain.degrees), 1)
    y = sol.ys[b]
    dp = -y[3, ig]
    Ft = 0.5 * fs.σ * fg.r[N]^2 * (-imag(y[3, N] * conj(y[1, N])) + fs.mat[N].ρ * imag(conj(y[5, N]) * y[1, N]))
    kg = y[5, ig] - (l in sol.chain.forced ? 1 : 0)
    return (dp = dp, ratio = dp / fs.mat[ig].ρ, k_g = kg, F_top = Ft, i_ground = ig)
end

"""
    gas_budget(fs, col) -> NamedTuple

Energy budget of a solve of a column with a gas piece (`face_solve_column`, one degree or a chain), per unit tidal
potential at R and with the heating as given: per degree of the chain (`degrees`) the ground pressure change `dp` [Pa],
the potential at the ground `k_g` and the energy leaving the top `F_top_l` [W] (`gas_surface`); their sum `F_top`, the
tidal work of the forced degrees `P_tide`, the work of the heating on the motion `W_heat` (`gas_heating_work`), the
dissipation `P_total`, and `closure` = (P_total + F_top) / (P_tide + W_heat) - 1. The Coriolis force does no work, so
the closure vanishes for an energy-consistent solve with or without rotation.
"""
function gas_budget(fs, col)
    sol = col.sol
    s = [gas_surface(fs, sol; l = l) for l in sol.chain.degrees]
    Ft = sum(x.F_top for x in s); W = gas_heating_work(fs, sol); P = col.heating.P_total
    return (degrees = sol.chain.degrees, dp = [x.dp for x in s], k_g = [x.k_g for x in s],
            F_top_l = [x.F_top for x in s], F_top = Ft, P_tide = col.P_tide, W_heat = W, P_total = P,
            closure = (P + Ft) / (col.P_tide + W) - 1)
end
