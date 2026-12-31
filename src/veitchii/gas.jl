# Gas class (included in module Veitchii): a hydrostatic ideal-gas column above the ground, one more piece of the
# column (`with_gas`).
#
# The gas is the inviscid class with the gas law of radiative relaxation (Newtonian cooling at rate σ_C):
#     δp = -K_eff ∇·u - S_U U,   K_eff = Γ1 p0 (iσ + σ_C) / (iσ + D σ_C),
# with D = Γ1 (1 - ∇) and S_U = 0 when the temperature relaxes at fixed pressure (`law = :fixed_p`), and D = Γ1,
# S_U = Γ1 p0 σ_C (dlnT/dr) / (iσ + Γ1 σ_C) when the Eulerian temperature relaxes (`:eulerian`). Its nodes keep
# (U, Phi, X, Psi) per degree, nodes of type :inviscid in a piece of class :gas; unlike the inviscid class they store X
# itself, not the dynamic pressure, and their cells use the buoyancy frame (below), not the inviscid slaving.
# The background is the gas's own hydrostatic profile in x = ln(p_s / p) (`GasProfile`), under the net gravity
# a(r) = GM / r^2 - c r of the mass below the gas and a mean centrifugal term (AGNI's net acceleration). The gas's
# own mass enters only through the perturbed potential. With c > 0 the radial momentum row gains ρ δ U, δ = a' + 2a/r.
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

Hydrostatic ideal-gas background on levels x = ln(p_s / p) (0 at the ground): temperature, specific gas constant,
Γ1 and ∇ = dlnT/dlnp as monotone interpolants, the radius r and dr/dx = H at the levels (r between levels by cubic
Hermite on them), the ground pressure and radius, GM of the mass below the gas and the centrifugal coefficient c.
"""
struct GasProfile
    x::Vector{Float64}
    T::Pchip
    Rs::Pchip
    Γ1::Pchip
    ∇::Pchip
    r::Vector{Float64}
    dr::Vector{Float64}
    p_s::Float64
    R::Float64
    GM::Float64
    cent::Float64
end

# dlnT/dx by second-order differences (first order at the ends), as numpy.gradient
function log_gradient(x, T)
    n = length(x); f = log.(T); g = similar(f)
    g[1] = (f[2] - f[1]) / (x[2] - x[1]); g[n] = (f[n] - f[n-1]) / (x[n] - x[n-1])
    for i in 2:n-1
        h1 = x[i] - x[i-1]; h2 = x[i+1] - x[i]
        g[i] = (-h2 / (h1 * (h1 + h2))) * f[i-1] + ((h2 - h1) / (h1 * h2)) * f[i] + (h1 / (h2 * (h1 + h2))) * f[i+1]
    end
    return g
end

"""
    gas_profile(p, T; Rs, Γ1, nabla=nothing, R, GM, cent=0.0, substeps=16) -> GasProfile

Gas background from levels ordered from the ground up (p decreasing): pressure [Pa], temperature [K], specific gas
constant [J/kg/K] and Γ1 (numbers or one per level), ∇ (default dlnT/dlnp of T), ground radius R [m], GM [m^3 s^-2]
of the mass below the gas and the centrifugal coefficient c [s^-2] of a(r) = GM / r^2 - c r. The radius follows
dr/dx = Rs T / a(r) (RK4, `substeps` per level gap).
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
    nab = nabla === nothing ? -log_gradient(x, T) : vec(nabla, "nabla")
    fT, fR = Pchip(x, T), Pchip(x, Rsv)
    accel(r) = GM / r^2 - cent * r
    f(t, r) = fR(t) * fT(t) / accel(r)
    r = zeros(n); r[1] = R
    for j in 1:n-1
        h = (x[j+1] - x[j]) / substeps; t = x[j]; y = r[j]
        for _ in 1:substeps
            k1 = f(t, y); k2 = f(t + h / 2, y + h / 2 * k1)
            k3 = f(t + h / 2, y + h / 2 * k2); k4 = f(t + h, y + h * k3)
            y += h / 6 * (k1 + 2k2 + 2k3 + k4); t += h
        end
        r[j+1] = y
    end
    check_arg(all(>(0), accel.(r)), "gas_profile: the centrifugal term exceeds gravity in the gas")
    return GasProfile(x, fT, fR, Pchip(x, g1v), Pchip(x, nab), r, [f(x[j], r[j]) for j in 1:n], Float64(p[1]),
                      Float64(R), Float64(GM), Float64(cent))
end

gas_radius(gp::GasProfile, x::Real) = hermite(gp.x, gp.r, gp.dr, x)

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
dρ/dr = (ρ / H)(∇RT - 1)), net gravity a, the part δ = a' + 2a/r of its gradient not from the mass below (-3c),
pressure, density and scale height H = Rs T / a.
"""
function gas_background(gp::GasProfile, x::Real)
    T = gp.T(x); Rs = gp.Rs(x)
    r = gas_radius(gp, x)
    a = gp.GM / r^2 - gp.cent * r
    p0 = gp.p_s * exp(-x)
    ∇RT = -(pchip_slope(gp.T, x) / T + pchip_slope(gp.Rs, x) / Rs)
    return (x = x, r = r, T = T, Rs = Rs, Γ1 = gp.Γ1(x), ∇ = gp.∇(x), ∇RT = ∇RT, a = a, δ = -3gp.cent, p0 = p0,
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
    inviscid_parts(mt::GasAt, r, ωs, ch, sc; inertial_terms) -> (A, E)

`inviscid_parts` of the inviscid material with K_eff, plus S_U / K_eff in the U row and ρ δ in the X row of every
spheroidal block (the tangential map E is that of the inviscid material).
"""
function inviscid_parts(mt::GasAt, r::Real, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool)
    P = gas_parts(mt.base, r, ωs, ch, sc; inertial_terms = inertial_terms)
    Sd = sc.Sd
    for b in 1:nblocks(ch)
        o = 4(b - 1)
        P.A[o+1, o+1] += sc.R0 * mt.SU / mt.Ks
        P.A[o+3, o+1] += sc.R0 * mt.ρ * mt.δ * Sd[1] / Sd[3]
    end
    return P
end

node_matrix(mt::GasAt, r::Real, cls::Symbol, ωs::Real, n::Int, sc::Scales; inertial_terms::Bool) =
    inviscid_parts(mt, r, ωs, Chain(n), sc; inertial_terms = inertial_terms).A
node_matrix(mt::GasAt, r::Real, cls::Symbol, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool, work = nothing,
            scratch = nothing) =
    inviscid_parts(mt, r, ωs, ch, sc; inertial_terms = inertial_terms).A
function node_matrix!(X::AbstractMatrix, mt::GasAt, r::Real, cls::Symbol, ωs::Real, ch::Chain, sc::Scales;
                      inertial_terms::Bool, scratch = nothing)
    A = node_matrix(mt, r, cls, ωs, ch, sc; inertial_terms = inertial_terms)
    M = size(A, 1)
    X[1:M, 1:M] .= A
    return X
end

"""
    gas_dparts(mt::GasAt, r, ωs, ch, sc; inertial_terms) -> (A, E)
    gas_dparts!(S, mt::GasAt, r, ωs, ch, sc; inertial_terms) -> (A, E)

Motion matrix A of a gas point in the cell variables of the inviscid class, (U, Phi, D, Psi~) per spheroidal degree
(D = a U - ρ Phi - X with a = ρ g, Psi~ = Psi + 4πGρ U), with the density slope of the gas profile, and the map E
from (U, Phi, D, Psi) to the tangential motion. It is `inviscid_parts!` of the inviscid material with K_eff, with
S_U / K_eff in the U row and the buoyancy written from Q_b (`gas_buoyancy`), so that no entry is a difference of
large terms: Q_b (g U - Phi) + ρ S_U / K_eff Phi in the D row, 4πG Q_b U in the Psi~ row. The D row also takes
-4πGρ² U: the node matrix on (U, Phi, X, Psi) assumes g' = 4πGρ - 2g/r + δ, while a(r) leaves out the mass of
the gas. `gas_dparts!` writes into the scratch `S` (`InviscidScratch`).
"""
gas_dparts(mt::GasAt, r::Real, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool) =
    gas_dparts!(InviscidScratch(ch; cells = false), mt, r, ωs, ch, sc; inertial_terms = inertial_terms)
function gas_dparts!(S::InviscidScratch, mt::GasAt, r::Real, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool)
    P = inviscid_parts!(S, mt.base, r, ωs, ch, sc; inertial_terms = inertial_terms)
    A = P.A
    ρ, a, c = inviscid_coeffs(mt.base, sc); g = a / ρ; G4 = 4π * (G / sc.G0)
    s = sc.R0 * mt.SU / mt.Ks; Qb = sc.R0 * mt.Q / sc.ρ0
    rad = ρ * ((inertial_terms ? ωs^2 : 0.0) - 1im * ωs * mt.σRr / sc.ω0)
    for b in 1:nblocks(ch)
        u, p, d, ps = 4b - 3, 4b - 2, 4b - 1, 4b
        # S.P holds the Coriolis force on the tangential motion that inviscid_parts! added to A
        A[u, u] += s
        A[d, u] = g * Qb - c * ρ + rad + S.P[d, u]
        A[d, p] = ρ * s - Qb
        A[ps, u] = G4 * Qb
    end
    return P
end

# the inviscid scratch is not used for a gas node; it stores its physical state (no change of variables, `vars.jl`)
inviscid_parts!(S::InviscidScratch, mt::GasAt, r::Real, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool) =
    inviscid_parts(mt, r, ωs, ch, sc; inertial_terms = inertial_terms)
point_vars(cls::Symbol, mt::GasAt, ch, sc) = NOVARS

# node i in a gas piece (excluded from the inviscid slaving and its runs)
gas_node(fs, i::Int) = has_gas(fs) && fs.pieces[fs.grid.piece[i]].cls === :gas

"""
    gas_parts(mt, r, ωs, ch, sc; inertial_terms) -> (A, E)

Motion matrix A (4K x 4K) of an inviscid node on its physical state (U, Phi, X, Psi) per spheroidal degree, and the map
E from that state to the tangential motion: the Schur complement of the fluid chain matrix at μ = 0 on its algebraic
rows (the V and W rows of that matrix hold 1/μ and are not used). The gas builds on it (`inviscid_parts(::GasAt)`).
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

# energy flux into the sphere through gas node i (W per |U_T|^2, as `inviscid_flux`):
# (σ/2) r^2 Σ Im[X conj(U) + conj(Φ) Ψ / (4πG)] over the spheroidal degrees
function gas_flux(fs, sol, i::Int, ch::Chain)
    Sd = fs.scales.Sd; z = sol.z[i]; F = 0.0
    for b in 1:nblocks(ch)
        o = 4(b - 1)
        U, Φ, X, Ψ = Sd[1] * z[o+1], Sd[5] * z[o+2], Sd[3] * z[o+3], Sd[6] * z[o+4]
        F += imag(X * conj(U) + conj(Φ) * Ψ / (4π * G))
    end
    return 0.5 * fs.σ * fs.grid.r[i]^2 * F
end

# ---- buoyancy frame of the gas cells
#
# At low frequency the eliminated V is of order 1 / (σ (σ + i σ_R)) and enters the U, X and Psi rows with the
# coefficients n(n+1)/r (1, ρg, -4πGρ) (non-dimensional), a large, nearly nilpotent part of the node matrix that plain
# Hermite-Simpson cells would have to resolve. The cells are written in the frame
#     X~ = X - a U,   Psi~ = Psi - c U,   a = ρ g,   c = -4πGρ   (y = T z, z = (U, Phi, X~, Psi~) per degree)
# where A_t = T^-1 A T - T' holds the large part in the U row alone; an exact change of variables for any density
# profile, the density gradient entering through T'. Node states stay (U, Phi, X, Psi).

# frame (a, c, a', c') at the nodes and the midpoint of the cell ra -> rb: profile values (`frame_values`), and the
# derivatives (in x = r / R0) of the quadratic through them
function cell_frames(m, P, ra::Real, rb::Real, sc::Scales)
    h = (rb - ra) / sc.R0
    va, vm, vb = frame_values(m, P, ra, sc), frame_values(m, P, 0.5 * (ra + rb), sc), frame_values(m, P, rb, sc)
    da = cell_derivs(va[1], vm[1], vb[1], h); dc = cell_derivs(va[2], vm[2], vb[2], h)
    return (va..., da[1], dc[1]), (vm..., da[2], dc[2]), (vb..., da[3], dc[3])
end

# slot indices (U, X, Psi) of every block of an inviscid node of chain ch
frame_slots(ch::Chain) = [(o + 1, o + 3, o + 4) for o in block_layout(:inviscid, ch).offs]

# A_t = T^-1 A T - T' in place (A: node matrix at the point of the frame f = (a, c, a', c'))
function frame_matrix!(A::AbstractMatrix, f, ch::Chain)
    a, c, ap, cp = f
    for (u, x, p) in frame_slots(ch)
        @views A[:, u] .+= a .* A[:, x] .+ c .* A[:, p]          # A T
    end
    for (u, x, p) in frame_slots(ch)
        @views A[x, :] .-= a .* A[u, :]                         # T^-1 (A T)
        @views A[p, :] .-= c .* A[u, :]
        A[x, u] -= ap; A[p, u] -= cp                            # - T' (T^-1 T' = T')
    end
    return A
end

# rows R acting on frame states z = T^-1 y, rewritten to act on node states y: R T^-1 in place
function frame_rows!(R::AbstractMatrix, f, ch::Chain)
    a, c = f[1], f[2]
    for (u, x, p) in frame_slots(ch)
        @views R[:, u] .-= a .* R[:, x] .+ c .* R[:, p]
    end
    return R
end

# node state y from the frame state z (y = T z), and back (z = T^-1 y)
function frame_to_node(z::AbstractVector, f, ch::Chain)
    y = copy(z)
    for (u, x, p) in frame_slots(ch)
        y[x] += f[1] * z[u]; y[p] += f[2] * z[u]
    end
    return y
end
function node_to_frame(y::AbstractVector, f, ch::Chain)
    z = copy(y)
    for (u, x, p) in frame_slots(ch)
        z[x] -= f[1] * y[u]; z[p] -= f[2] * y[u]
    end
    return z
end

# ---- the gas piece of a column

has_gas(fs) = haskey(fs, :gas)

"""
    with_gas(fs, gp; σ_C=0.0, σ_R=0.0, σ_Rr=0.0, law=:fixed_p, x_top=15.0, per_H=20) -> face specification

The column `fs` (face_spec) with a gas piece on top: profile `gp` (its ground radius is the top of `fs`), cooling
rate σ_C [s^-1] (a number or a function of x), drag rates on the tangential (σ_R) and the radial (σ_Rr) motion
[s^-1], relaxation `law`, top at x_top scale heights and `per_H` nodes per unit x. The gas cells are
Hermite-Simpson cells in the buoyancy frame for every cell rule.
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
    nc = max(2, ceil(Int, x_top * per_H))
    xs = collect(range(0.0, Float64(x_top), length = nc + 1))
    rg = [gas_radius(gp, x) for x in xs]; rg[1] = R
    fg = fs.grid; Np = length(fs.pieces)
    grid = FaceGrid(vcat(fg.r, rg), vcat(fg.piece, fill(Np + 1, nc + 1)), vcat(fg.types, fill(:inviscid, nc + 1)),
                    vcat(fg.link, true, fill(false, nc)))
    mat = Vector{Union{MaterialAt,GasAt}}(vcat(fs.mat, [gas_at_x(gc, x, fs.σ) for x in xs]))
    P = ColumnPiece(R, rg[end], :gas, σ_R > 0 || σ_Rr > 0, false, false, false)
    return merge(fs, (pieces = vcat(fs.pieces, P), grid = grid, mat = mat, gas = gc))
end

# forcing potential at the top node for a unit potential at the ground radius, the factor of the Love number at R and
# the radius the Love number refers to (the top node without a gas piece)
top_forcing(fs, l::Int) = has_gas(fs) ? (fs.grid.r[end] / fs.gas.profile.R)^l : 1
love_scale(fs, l::Int) = has_gas(fs) ? (fs.grid.r[end] / fs.gas.profile.R)^(l + 1) : 1
love_radius(fs) = has_gas(fs) ? fs.gas.profile.R : fs.grid.r[end]

# buoyancy frame coefficients of the gas (inviscid.jl), with the net gravity
function frame_values(gc::GasColumn, P, r::Real, sc::Scales)
    b = gas_background(gc.profile, gas_x(gc.profile, r))
    return b.ρ * b.a / (sc.ρ0 * sc.g0), -4π * (G / sc.G0) * b.ρ / sc.ρ0
end

# frames of the nodes and the midpoint of gas cell i, its midpoint matrix in the frame and its width h (in r / R0)
function gas_cell_mid(fs, i::Int, ch::Chain)
    fg = fs.grid; sc = fs.scales; gc = fs.gas
    ra, rb = fg.r[i], fg.r[i+1]; rm = 0.5 * (ra + rb)
    fa, fm, fb = cell_frames(gc, fs.pieces[fg.piece[i+1]], ra, rb, sc)
    Am = frame_matrix!(node_matrix(gas_at(gc, rm, fs.σ), rm, :inviscid, fs.σ / sc.ω0, ch, sc;
                                   inertial_terms = fs.inertial_terms), fm, ch)
    return fa, fm, fb, Am, (rb - ra) / sc.R0
end

"""
    gas_cell_rows(fs, A, i, ch) -> (Cu, Du, Cl, Dl)

Hermite-Simpson rows of gas cell i -> i+1, condensed in the buoyancy frame of the gas (as `inviscid_cell_rows`).
"""
function gas_cell_rows(fs, A::Vector, i::Int, ch::Chain)
    fa, fm, fb, Am, h = gas_cell_mid(fs, i, ch)
    Aa = frame_matrix!(Matrix(A[i]), fa, ch); Ab = frame_matrix!(Matrix(A[i+1]), fb, ch)
    Cu, Du, Cl, Dl = simpson_rows(Aa, Am, Ab, h, block_layout(:inviscid, ch).upper, similar(Aa), similar(Aa))
    frame_rows!(Cu, fa, ch); frame_rows!(Cl, fa, ch); frame_rows!(Du, fb, ch); frame_rows!(Dl, fb, ch)
    return Cu, Du, Cl, Dl
end

"Gas cell: Hermite-Simpson in the buoyancy frame of the gas (gas.jl)."
struct GasCell <: GapCell end

cell_heating(::GasCell, fs, sol, i::Int, ch, ω::Real; layer_tol::Real = 1e-12, T = nothing) =
    gas_cell_heating(fs, sol, i, ch, ω)

"""
    gas_cell_heating(fs, sol, i, n, ω) -> 4-vector

Dissipation of gas cell i: the energy flux through its faces (`gas_flux`), split into drag (Simpson's rule on
the tangential and radial motion, the midpoint from the cell's stage value) and the rest, radiative damping, in the
bulk channel; under thermal forcing the work of the heating on the motion (`gas_cell_work`) is added back to it.
"""
function gas_cell_heating(fs, sol, i::Int, n, ω::Real)
    ch = as_chain(n); K = nblocks(ch); sc = fs.scales; Sd = sc.Sd
    ra, rb = fs.grid.r[i], fs.grid.r[i+1]; rm = 0.5 * (ra + rb)
    total = gas_flux(fs, sol, i + 1, ch) - gas_flux(fs, sol, i, ch)
    heat = get(sol, :heating, nothing)
    drag_on = fs.gas.σ_R > 0 || fs.gas.σ_Rr > 0
    zm = (heat !== nothing || drag_on) ? cell_stage(GasCell(), fs, sol, i, ch) : nothing
    heat === nothing || (total += gas_cell_work(fs, heat, sol, i, zm))
    drag_on || return [0.0, total, 0.0, 0.0]
    # drag power density r^2 ρ ω^2 (σ_R L |V|^2 + σ_Rr |U|^2) / 2 at a point of state z, material mt
    function dens(mt, r, z)
        e = inviscid_parts(mt, r, fs.σ / sc.ω0, ch, sc; inertial_terms = fs.inertial_terms).E * z
        s = sum(l * (l + 1) * abs2(Sd[2] * e[b]) for (b, l) in enumerate(ch.degrees)) +
            sum((l * (l + 1) * abs2(Sd[2] * e[K+t]) for (t, l) in enumerate(ch.tdeg)); init = 0.0)
        u = sum(abs2(Sd[1] * z[4(b-1)+1]) for b in 1:K)
        return 0.5 * r^2 * mt.ρ * ω^2 * (mt.σR * s + mt.σRr * u)
    end
    drag = (rb - ra) / 6 * (dens(fs.mat[i], ra, sol.z[i]) + 4dens(gas_at(fs.gas, rm, fs.σ), rm, zm) +
                            dens(fs.mat[i+1], rb, sol.z[i+1]))
    return [0.0, total - drag, 0.0, drag]
end

# Hermite-Simpson stage value of gas cell i, formed in the buoyancy frame, as a node state (non-dimensional); with the
# heating sources of the solution `sol.heating`
function cell_stage(::GasCell, fs, sol, i::Int, ch)
    fg = fs.grid; sc = fs.scales; gc = fs.gas
    P = fs.pieces[fg.piece[i+1]]
    ωs = fs.σ / sc.ω0; kw = (inertial_terms = fs.inertial_terms,)
    ra, rb = fg.r[i], fg.r[i+1]; h = (rb - ra) / sc.R0
    fa, fm, fb = cell_frames(gc, P, ra, rb, sc)
    Aa = frame_matrix!(node_matrix(fs.mat[i], ra, :inviscid, ωs, ch, sc; kw...), fa, ch)
    Ab = frame_matrix!(node_matrix(fs.mat[i+1], rb, :inviscid, ωs, ch, sc; kw...), fb, ch)
    za = node_to_frame(sol.z[i], fa, ch); zb = node_to_frame(sol.z[i+1], fb, ch)
    zm = 0.5 .* (za .+ zb) .+ (h / 8) .* (Aa * za .- Ab * zb)
    heat = get(sol, :heating, nothing)
    if heat !== nothing
        M = length(zm)
        zm .+= (h / 8) .* (gas_frame_source(fs, heat, ra, fa, ch, M) .- gas_frame_source(fs, heat, rb, fb, ch, M))
    end
    return frame_to_node(zm, fm, ch)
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
# taken to the frame f (the X and Psi rows of T^-1 f); a vector of M entries
function gas_frame_source(fs, heat, r::Real, f, ch::Chain, M::Int)
    gc = fs.gas; sc = fs.scales
    x = gas_x(gc.profile, r); mt = gas_at_x(gc, x, fs.σ)
    s = zeros(ComplexF64, M)
    for (b, (u, xs, p)) in enumerate(frame_slots(ch))
        h = heat[b]
        (h === nothing || h.J === nothing) && continue
        v = sc.R0 * mt.SJ * h.J(x) / (mt.Ks * sc.Sd[1])
        s[u] = v; s[xs] = -f[1] * v; s[p] = -f[2] * v
    end
    return s
end

"""
    gas_rhs(fs, ch, heat, Cu, Du, Cl, Dl) -> (su, sl)

Gap right-hand sides of the sweep under thermal forcing `heat` (`gas_heating`), zero outside the gas: in a gas cell
the Hermite-Simpson sum of the heating source, -(h/6 (s_a + s_b) + 2h/3 s_m + h^2/12 A_m (s_a - s_b)) in the cell's
frame (rows C z_a + D z_b = -s); on the ground link the lift of the gas [U] by the absorbed flux Q_s.
"""
function gas_rhs(fs, ch::Chain, heat, Cu, Du, Cl, Dl)
    fg = fs.grid; N = length(fg.r)
    su = [zeros(ComplexF64, size(Cu[i], 1)) for i in 1:N-1]; sl = [zeros(ComplexF64, size(Cl[i], 1)) for i in 1:N-1]
    up = block_layout(:inviscid, ch).upper
    for i in 1:N-1
        fs.pieces[fg.piece[i+1]].cls === :gas || continue
        if fg.link[i]
            gas_jump_rhs!(su[i], sl[i], fs, ch, heat, i, Cu[i], Du[i], Cl[i], Dl[i])
            continue
        end
        fa, fm, fb, Am, h = gas_cell_mid(fs, i, ch)
        M = size(Am, 1); ra, rb = fg.r[i], fg.r[i+1]
        sa = gas_frame_source(fs, heat, ra, fa, ch, M); sb = gas_frame_source(fs, heat, rb, fb, ch, M)
        sm = gas_frame_source(fs, heat, 0.5 * (ra + rb), fm, ch, M)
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

# work of the heating on the motion per unit radius at gas radius r, state z: (σ/2) r^2 Σ Im[S_J J conj(∇·u)]
function gas_work_density(fs, heat, r::Real, z)
    gc = fs.gas; Sd = fs.scales.Sd
    x = gas_x(gc.profile, r); mt = gas_at_x(gc, x, fs.σ)
    w = 0.0
    for (b, h) in enumerate(heat)
        (h === nothing || h.J === nothing) && continue
        o = 4(b - 1); sj = mt.SJ * h.J(x)
        χ = (Sd[3] * z[o+3] + mt.SU * Sd[1] * z[o+1] + sj) / mt.Ks
        w += imag(sj * conj(χ))
    end
    return 0.5 * fs.σ * r^2 * w
end

# work [W] of the heating on the motion in gas cell i (Simpson's rule, midpoint from the stage value zm)
gas_cell_work(fs, heat, sol, i::Int, zm) =
    (fs.grid.r[i+1] - fs.grid.r[i]) / 6 * (gas_work_density(fs, heat, fs.grid.r[i], sol.z[i]) +
                                           4gas_work_density(fs, heat, 0.5 * (fs.grid.r[i] + fs.grid.r[i+1]), zm) +
                                           gas_work_density(fs, heat, fs.grid.r[i+1], sol.z[i+1]))

"""
    gas_heating_work(fs, sol) -> Float64

Work [W] of the thermal forcing of the solution `sol` on the motion: the heating in the gas cells (`gas_cell_work`)
and the lift of the gas by the ground flux, -(σ/2) R^2 Im[X conj([U])]. The tidal work plus this equals the
dissipation plus the energy leaving through the top (`gas_surface`).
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
            W += gas_cell_work(fs, heat, sol, i, cell_stage(GasCell(), fs, sol, i, ch))
        end
    end
    return W
end

# ---- top of the gas

# physical 4 x 4 matrix d(U, Phi, X, Psi)/dr of degree l at gas radius r
function gas_matrix_phys(gc::GasColumn, r::Real, σ::Real, l::Int, sc::Scales, inertial_terms::Bool;
                         extra_cooling::Real = 0.0)
    mt = gas_at_x(gc, gas_x(gc.profile, r), σ; extra_cooling = extra_cooling)
    A = node_matrix(mt, r, :inviscid, σ / sc.ω0, l, sc; inertial_terms = inertial_terms)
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

Rows on the top node of degree l (on its non-dimensional states U, Phi, X, Psi):
- radiation: in the frozen (U, ξ) block of the top, ξ = X / p0, the component along the mode whose energy density grows
  upward (larger real exponent; between two propagating modes, the one that grows with a little more cooling) vanishes
  after subtracting the particular solutions for the local (Phi, Psi) and, under heating `h` (`gas_heating`), for
  J ~ exp(-b_J x) with b_J = -dlnJ/dx at the top;
- potential: Psi + 4πGρU = (2l+1) Phi_T(r_t) / r_t, the external field of a column with no mass above the top, with
  Phi_T(r_t) = (r_t / R)^l for a forced degree (unit at the ground radius R).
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
    rad = [ℓ[1] * Sd[1], c[1] * Sd[5], ℓ[2] / b.p0 * Sd[3], c[2] * Sd[6]]
    Bt = zeros(ComplexF64, 2, 4)
    Bt[1, :] .= rad ./ maximum(abs, rad)
    Bt[2, :] .= [4π * G * b.ρ * Sd[1], 0, 0, Sd[6]]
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
    A = inviscid_parts(mt, r, σ / sc.ω0, ch, sc; inertial_terms = inertial_terms).A .* S ./ transpose(S) ./ sc.R0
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
(radiation) and 2b (potential of degree b) on the top node's states (U, Phi, X, Psi per block).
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
    for k in 1:K
        row = zeros(ComplexF64, 4K)
        row[1:4:4K] .= L[k, 1:2:2K] .* Sd[1]; row[3:4:4K] .= L[k, 2:2:2K] ./ b.p0 .* Sd[3]
        row[2:4:4K] .= C[k, 1:2:2K] .* Sd[5]; row[4:4:4K] .= C[k, 2:2:2K] .* Sd[6]
        s = maximum(abs, row)
        Bt[2k-1, :] .= row ./ s
        bt[2k-1] = transpose(L[k, :]) * zJ / s
        o = 4(k - 1); l = ch.degrees[k]
        Bt[2k, o+1] = 4π * G * b.ρ * Sd[1]; Bt[2k, o+4] = Sd[6]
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
