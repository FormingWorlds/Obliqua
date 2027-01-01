# Dissipation of a face-node solution (included in module Veitchii).
#
# Channels and normalisation are those of `get_heating_profile_nodal` (shear, Biot bulk, Darcy, drag; shell means per
# unit forcing). Each channel is a Hermitian quadratic form in the state y and its radial derivative y' at a point
# (`point_densities`); a cell's heating is its integral times r^2 over the cell:
#   - trapezoidal solution: midpoint values and node differences (the displacement-based strain of `strain_parts`;
#     second order);
#   - plain Hermite-Simpson cells in solid and mush pieces: Simpson's rule with the Hermite-Simpson stage value at the
#     midpoint and y' = A y (fourth order, `simpson_cell_heating`);
#   - plain Hermite-Simpson cells in fluid pieces: the same rule with the displacement derivatives of the quadratic
#     through the node and stage values (`fluid_cell_heating`), since y' = A y would divide the tiny Y by mu;
#   - slaved cells (`slaved_cell_heating`) and decoupled end cells (`decoupled_cell_heating`, slaved.jl): Simpson's
#     rule on the state rebuilt from the slaving map, plus the end layer in closed form;
# The rules built on Simpson's rule also store their densities (`T` of `cell_heating`), so that a cell across a layer
# face is split by integrating them up to the face (`layer_heating`).

"""
    darcy_y9(k, ω, ϕ, ηl, r, ρl, g, y1, y5, y7, y8)

Tangential displacement of the melt relative to the matrix, y9, from the tangential component of Darcy's law, with
y8 = R the radial relative displacement: y9 = i k / (ω ϕ ηl r) (ρl g y1 - ρl y5 + ρl g y8 + y7). The same law as
`common.darcy_w9` in the flux variables (w9 = ϕ y9, W = ϕ R).
"""
darcy_y9(k, ω, ϕ, ηl, r, ρl, g, y1, y5, y7, y8) =
    1im * k / (ω * ϕ * ηl * r) * (ρl * g * y1 - ρl * y5 + ρl * g * y8 + y7)

"""
    point_densities(mt, r, n, ω, y, yp, porous) -> (shear, bulk, darcy, drag)

Dissipation densities (per unit r^2 dr, times 4 pi for the shell) at radius r of the state y (physical, standard order
U, V, y3, y4, Phi, Psi, P, R) with derivative yp, for the material mt: shear omega Im(mu) |eps_dev|^2 (strain e = U',
s = (V' - V/r + U/r)/2, a = (U - L V/2)/r, b = V/r), Biot bulk, Darcy (porous only), Rayleigh drag.
"""
function point_densities(mt::MaterialAt, r::Real, n::Int, ω::Real, y::AbstractVector, yp::AbstractVector,
                         porous::Bool)
    L = n * (n + 1)
    U, V = y[1], y[2]
    e = yp[1]; s = 0.5 * (yp[2] - V / r + U / r); a = (U - 0.5L * V) / r; b = V / r
    Kb = porous ? mt.Kd : mt.Ks
    sh = ω * imag(mt.μ) * shear_integral(e, s, a, b, L)
    # Biot bulk dissipation (common.biot_bulk_dissipation), written out for one point
    ev = e + 2a
    bu = 0.5 * ω * imag(Kb) * abs2(ev)
    if porous && mt.ϕ > 0
        p = y[7]
        S = mt.ϕ / mt.Kl + (mt.α - mt.ϕ) / mt.Ks
        bu -= 0.5 * ω * (imag(S) * abs2(p) + 2 * imag(mt.α) * real(p * conj(ev)))
    end
    da = 0.0
    if porous
        y9 = darcy_y9(mt.k, ω, mt.ϕ, mt.ηl, r, mt.ρl, mt.g, y[1], y[5], y[7], y[8])
        da = 0.5 * mt.ϕ^2 * ω^2 * (mt.ηl / mt.k) * (abs2(y[8]) + L * abs2(y9))
    end
    # Rayleigh drag on the tangential (σR) and radial (σRr) motion
    dr = mt.σR > 0 ? 0.5 * mt.ρ * mt.σR * ω^2 * L * abs2(V) : 0.0
    mt.σRr > 0 && (dr += 0.5 * mt.ρ * mt.σRr * ω^2 * abs2(U))
    return (sh, bu, da, dr)
end

# physical state (standard order) of a non-dimensional slot state z of a node with slots `sl`; slot 8 of a mush
# holds W, returned as R = W / phi
function physical_state(z::AbstractVector, sl, Sd, ϕ::Real)
    std_of = (1, 2, 5, 7, 3, 4, 6, 8)        # slot s -> standard component (Y8 inverse)
    y = zeros(ComplexF64, 8)
    for (j, s) in enumerate(sl)
        c = std_of[s]
        y[c] = Sd[c] * z[j]
    end
    length(sl) == 8 && (y[8] /= ϕ)
    return y
end

# physical states (standard order) of every degree block of a chain state x (non-dimensional, slot order)
block_states(x::AbstractVector, sl, Sd, ϕ::Real, K::Int) =
    [physical_state(view(x, (b-1)*length(sl)+1:b*length(sl)), sl, Sd, ϕ) for b in 1:K]

# heating state of a chain: the physical spheroidal blocks (S) and the toroidal W of every toroidal degree (T, scaled as
# V); `scale` divides both (1 / R0 turns a non-dimensional derivative into a physical one)
function chain_state(x::AbstractVector, cls::Symbol, ch::Chain, Sd, ϕ::Real; scale::Real = 1.0)
    sl = node_slots(cls); K = nblocks(ch)
    S = [v ./ scale for v in block_states(x, sl, Sd, ϕ, K)]
    T = ComplexF64[Sd[2] * x[o+1] / scale for o in block_layout(cls, ch).toffs]
    return (S = S, T = T)
end
combine(X, Y, c) = (S = [X.S[b] .+ c .* Y.S[b] for b in eachindex(X.S)], T = X.T .+ c .* Y.T)

# channels of a chain heating state (spheroidal degrees and toroidal degrees summed: they are orthogonal on the sphere)
function chain_densities(mt::MaterialAt, r::Real, ch::Chain, ω::Real, X, Xp, porous::Bool)
    out = zeros(4)
    for (b, l) in enumerate(ch.degrees)
        out .+= collect(point_densities(mt, r, l, ω, X.S[b], Xp.S[b], porous))
    end
    for (t, l) in enumerate(ch.tdeg)
        out .+= toroidal_densities(mt, r, l, ω, X.T[t], Xp.T[t])
    end
    return out
end
# sesquilinear form <X, Y> of the channels by polarisation
function chain_form(mt::MaterialAt, r::Real, ch::Chain, ω::Real, X, Xp, Y, Yp, porous::Bool)
    Q(c) = chain_densities(mt, r, ch, ω, combine(X, Y, c), combine(Xp, Yp, c), porous)
    return 0.25 .* (Q(1) .- Q(-1) .+ 1im .* (Q(-1im) .- Q(1im)))
end

"""
    simpson_cell_heating(fs, sol, i, n, ω; T=nothing) -> 4-vector

Heating channels of a Hermite-Simpson cell without fitted modes in a solid or mush piece: Simpson's rule with the
Hermite-Simpson stage value at the midpoint and y' = A y, summed over the degree blocks of the chain `n`. `T`: see
`cell_heating`.
"""
function simpson_cell_heating(fs, sol, i::Int, n, ω::Real; T = nothing)
    fg = fs.grid; m = fs.material; sc = fs.scales
    ch = as_chain(n); K = nblocks(ch)
    P = fs.pieces[fg.piece[i+1]]
    porous = P.cls === :mush
    sl = node_slots(P.cls)
    ωs = fs.σ / sc.ω0
    kw = (inertial_terms = fs.inertial_terms,)
    ra, rb = fg.r[i], fg.r[i+1]; rm = 0.5 * (ra + rb)
    h = (rb - ra) / sc.R0
    mts = (fs.mat[i], material_at(m, rm, P), fs.mat[i+1])
    Aa = sol.A[i]; Ab = sol.A[i+1]
    Am = node_matrix(mts[2], rm, P.cls, ωs, ch, sc; kw...)
    za = sol.z[i]; zb = sol.z[i+1]
    zm = 0.5 .* (za .+ zb) .+ (h / 8) .* (Aa * za .- Ab * zb)   # Hermite-Simpson stage value
    out = zeros(4)
    # Simpson's rule over a, m, b with y' = A y at each point (A non-dimensional: divide by R0 for d/dr)
    for (q, (A, z, r)) in enumerate(((Aa, za, ra), (Am, zm, rm), (Ab, zb, rb)))
        ys = block_states(z, sl, sc.Sd, mts[q].ϕ, K)
        yps = block_states(A * z, sl, sc.Sd, mts[q].ϕ, K)
        g = zeros(4)                                        # r^2 times the densities at this point
        for b in 1:K
            g .+= r^2 .* point_densities(mts[q], r, ch.degrees[b], ω, ys[b], yps[b] ./ sc.R0, porous)
        end
        if ntor(ch) > 0
            lay = block_layout(P.cls, ch); Az = A * z
            for (t, l) in enumerate(ch.tdeg)
                o = lay.toffs[t]
                W = sc.Sd[2] * z[o+1]; Wp = sc.Sd[2] * Az[o+1] / sc.R0
                g .+= r^2 .* toroidal_densities(mts[q], r, l, ω, W, Wp)
            end
        end
        out .+= ((rb - ra) / 6) * (q == 2 ? 4 : 1) .* g
        store_densities!(T, q, g)
    end
    return out
end

# densities g (times r^2) of Simpson point q of a cell, kept for `layer_heating`; the end-layer columns start at zero
store_densities!(::Nothing, q::Int, g) = nothing
store_densities!(T, q::Int, g) = (q == 1 && (T[:, 4:5] .= 0); T[:, q] .= g; nothing)

"""
    fluid_cell_heating(fs, sol, i, n, ω; T=nothing) -> 4-vector

Heating channels of a Hermite-Simpson cell of a fluid piece: Simpson's rule on the node and stage states, with the
displacement derivatives of the quadratic through the three (fourth order). `T`: see `cell_heating`.
"""
function fluid_cell_heating(fs, sol, i::Int, n, ω::Real; T = nothing)
    fg = fs.grid; sc = fs.scales
    ch = as_chain(n)
    P = fs.pieces[fg.piece[i+1]]
    ra, rb = fg.r[i], fg.r[i+1]; rm = 0.5 * (ra + rb); H = rb - ra
    rs = (ra, rm, rb)
    mts = (fs.mat[i], material_at(fs.material, rm, P), fs.mat[i+1])
    zs = (sol.z[i], simpson_stage(fs, sol, i, ch), sol.z[i+1])
    X = [chain_state(zs[q], P.cls, ch, sc.Sd, mts[q].ϕ) for q in 1:3]
    D = ((-3, 4, -1), (-1, 0, 1), (1, -4, 3))               # derivative of the quadratic at a, m, b, times H
    out = zeros(4)
    for q in 1:3
        d = D[q] ./ H
        Xp = (S = [d[1] .* X[1].S[b] .+ d[2] .* X[2].S[b] .+ d[3] .* X[3].S[b] for b in eachindex(X[q].S)],
              T = d[1] .* X[1].T .+ d[2] .* X[2].T .+ d[3] .* X[3].T)
        g = rs[q]^2 .* chain_densities(mts[q], rs[q], ch, ω, X[q], Xp, false)
        out .+= (H / 6) * (q == 2 ? 4 : 1) .* g
        store_densities!(T, q, g)
    end
    return out
end

"""
    toroidal_densities(mt, r, n, ω, W, Wp) -> 4-vector

Dissipation densities of a toroidal field W C_n (per r^2 dr, as `point_densities`): shear ω Im(μ) times the angular
integral of the strain, 2L |s|^2 + L(L-2) |W/r|^2 / 2 with s = (W' - W/r)/2 and L = n(n+1) (the spheroidal
normalisation of `shear_integral`, with no volume change), and the drag of the tangential motion
ρ σ_R ω^2 L |W|^2 / 2; no bulk or Darcy part (the toroidal relative flow is neglected).
"""
function toroidal_densities(mt::MaterialAt, r::Real, n::Int, ω::Real, W::Number, Wp::Number)
    L = n * (n + 1)
    s = 0.5 * (Wp - W / r)
    sh = ω * imag(mt.μ) * (2L * abs2(s) + 0.5L * (L - 2) * abs2(W / r))
    dr = mt.σR > 0 ? 0.5 * mt.ρ * mt.σR * ω^2 * L * abs2(W) : 0.0
    return [sh, 0.0, 0.0, dr]
end

"""
    face_heating(fs, sol, n) -> NamedTuple

Heating of the face-node solution `sol` (face_solve) per cell: fields `r_cells` (cell boundaries without the links,
for `cell_average`), `shear`, `bulk`, `darcy`, `drag` (shell-mean densities, W m^-3 per |U_T|^2), `P_total` (W per
|U_T|^2), `T` (4 x 5 x cells, the densities of each cell for `layer_heating`) and `seed` (the channels of the sphere
below the first node, W per |U_T|^2, `sphere_heating`; in `P_total`, and in the first layer of `layer_heating`). The
quadrature follows the kind of each cell (`cell_heating`). For a chain of degrees (the `chain` of `sol`) the channels
are summed over the degrees.
"""
function face_heating(fs, sol, n; layer_tol::Real = 1e-12)
    fg = fs.grid
    ω = fs.σ
    ch = haskey(sol, :chain) ? sol.chain : as_chain(n)
    r_cells, cells = cell_faces(fg)
    Nc = length(cells)
    Eμ = zeros(Nc); Eκ = zeros(Nc); El = zeros(Nc); Ed = zeros(Nc)
    T = fill(NaN, 4, 5, Nc)
    # quadrature by the kind of each cell (cellkinds.jl)
    for (c, i) in enumerate(cells)
        Eμ[c], Eκ[c], El[c], Ed[c] = cell_heating(sol.cellinfo[i], fs, sol, i, ch, ω; layer_tol = layer_tol,
                                                  T = view(T, :, :, c))
    end
    seed = sphere_heating(fs, sol, ch, ω, (Eμ[1], Eκ[1], 0.0, Ed[1]))
    P_total = sum(Eμ) + sum(Eκ) + sum(El) + sum(Ed) + sum(seed)
    dvol = 4π / 3 .* (r_cells[2:end] .^ 3 .- r_cells[1:end-1] .^ 3)
    return (r_cells = r_cells, shear = Eμ ./ dvol, bulk = Eκ ./ dvol, darcy = El ./ dvol, drag = Ed ./ dvol,
            P_total = P_total, T = T, seed = seed)
end

"""
    sphere_heating(fs, sol, ch, ω, E1) -> 4 channels

Heating (W per |U_T|^2) of the uniform sphere below the first node, a seed or a solid core: the work flowing into it
through r[1], (σ/2) r^2 Σ Im[y3 conj(U) + L y4 conj(V) + conj(Φ) Ψ / 4πG] over the spheroidal degrees and
(σ/2) r^2 Σ L Im[T conj(W)] over the toroidal ones, which its analytic solution dissipates. A liquid core, or one whose
shear and bulk moduli are both real, is lossless: zeros (the flux into it carries only the solve error of its rows).
The work goes to the channels of its lossy moduli, in the proportions of the first cell's channels `E1` (whose
material a seed continues): exact where one modulus is lossy, as in the solid seeds of the test columns.
"""
function sphere_heating(fs, sol, ch, ω::Real, E1)
    out = zeros(4)
    lossy_sphere(fs) || return out
    lμ, lκ = !iszero(imag(fs.μ_core)), !iszero(imag(fs.κ_core))
    F = 0.0
    for (b, l) in enumerate(ch.degrees)
        y = view(sol.ys[b], :, 1)
        F += imag(y[3] * conj(y[1])) + l * (l + 1) * imag(y[4] * conj(y[2])) + imag(conj(y[5]) * y[6]) / (4π * G)
    end
    for (t, l) in enumerate(ch.tdeg)
        F += l * (l + 1) * imag(sol.ts[t][2, 1] * conj(sol.ts[t][1, 1]))
    end
    F *= 0.5 * ω * fs.grid.r[1]^2
    w = (lμ ? E1[1] : 0.0, lκ ? E1[2] : 0.0, 0.0, E1[4]); s = sum(w)
    s > 0 ? (out .= F .* w ./ s) : (out[lμ ? 1 : 2] = F)
    return out
end

# whether the sphere below the first node dissipates (`sphere_heating` counts it; the first cell then starts at the
# flux into it)
lossy_sphere(fs) = fs.core != "liquid" && (!iszero(imag(fs.μ_core)) || !iszero(imag(fs.κ_core)))

"""
    midpoint_cell_heating(fs, sol, i, ch, ω) -> 4 channels

Heating of a trapezoidal cell: the midpoint values and the node differences of the node states.
"""
function midpoint_cell_heating(fs, sol, i::Int, ch, ω::Real)
    fg = fs.grid; m = fs.material
    ys = haskey(sol, :ys) ? sol.ys : [sol.y]; wsb = haskey(sol, :ws) ? sol.ws : [sol.w]
    P = fs.pieces[fg.piece[i+1]]
    Eμ = 0.0; Eκ = 0.0; El = 0.0; Ed = 0.0
    ra, rb = fg.r[i], fg.r[i+1]
    h = rb - ra; rm = 0.5 * (ra + rb)
    mt = material_at(m, rm, P)
    porous = P.cls === :mush
    wgt = (rb^3 - ra^3) / 3
    Kb = porous ? mt.Kd : mt.Ks
    for (b, l) in enumerate(ch.degrees)
        L = l * (l + 1)
        y = ys[b]
        ym = 0.5 .* (y[:, i] .+ y[:, i+1])
        if porous
            # melt flux W is the continuous state: average it and divide by the midpoint porosity
            ym[8] = 0.5 * (wsb[b][i] + wsb[b][i+1]) / mt.ϕ
        end
        U, V = ym[1], ym[2]
        e = (y[1, i+1] - y[1, i]) / h
        s = 0.5 * ((y[2, i+1] - y[2, i]) / h - V / rm + U / rm)
        a = (U - 0.5L * V) / rm
        bb = V / rm
        p = porous ? ym[7] : 0.0im
        Eμ += ω * imag(mt.μ) * shear_integral(e, s, a, bb, L) * wgt
        Eκ += common.biot_bulk_dissipation([e + 2a], [p], ω, Kb, mt.α, porous ? mt.ϕ : 0.0, mt.Kl, mt.Ks)[1] * wgt
        if porous
            y9 = darcy_y9(mt.k, ω, mt.ϕ, mt.ηl, rm, mt.ρl, mt.g, ym[1], ym[5], ym[7], ym[8])
            El += 0.5 * mt.ϕ^2 * ω^2 * (mt.ηl / mt.k) * (abs2(ym[8]) + L * abs2(y9)) * wgt
        end
        mt.σR > 0 && (Ed += 0.5 * mt.ρ * mt.σR * ω^2 * L * abs2(V) * wgt)
        mt.σRr > 0 && (Ed += 0.5 * mt.ρ * mt.σRr * ω^2 * abs2(U) * wgt)
    end
    # toroidal blocks of a rotating chain: displacement differences, as the spheroidal V
    for (t, l) in enumerate(ch.tdeg)
        ts = sol.ts[t]
        Wm = 0.5 * (ts[1, i] + ts[1, i+1]); Wp = (ts[1, i+1] - ts[1, i]) / h
        dens = toroidal_densities(mt, rm, l, ω, Wm, Wp)
        Eμ += dens[1] * wgt; Ed += dens[4] * wgt
    end
    return Eμ, Eκ, El, Ed
end

"""
    face_solve_column(fs; n=2, cell_rule=:slaved, kwargs...) -> NamedTuple

One frequency of the face-node column: `face_solve` (keyword arguments passed on, `degrees` and `forced` included),
heating and energy closure (P_total over the tidal work of every forced degree). A column without dissipation
(`lossless`: Im k zero to rounding) has closure 1 and is passive.
"""
function face_solve_column(fs; n::Int = 2, cell_rule::Symbol = :slaved, core_route::Symbol = :auto,
                           layer_tol::Real = 1e-12, kwargs...)
    sol = face_solve(fs, n; cell_rule = cell_rule, core_route = core_route, kwargs...)
    h = face_heating(fs, sol, sol.chain; layer_tol = layer_tol)
    ch = sol.chain
    P_tide = sum((tidal_work(sol.ks[b], l, sol.r_top, fs.σ) for (b, l) in enumerate(ch.degrees) if l in ch.forced);
                 init = 0.0)
    nl = lossless(sol)
    return (k = sol.k, h = sol.h, sol = sol, heating = h, P_tide = P_tide, closure = nl ? 1.0 : h.P_total / P_tide,
            passive = nl || sign(fs.σ) * imag(sol.k) <= 0)
end

"""
    layer_heating(H, edges; channel=0) -> Vector{Float64}

Heating of every interior layer [edges[l], edges[l+1]] (W per |U_T|^2) from the face heating `H`, summed over the
channels or of one `channel` (1 to 4: shear, bulk, Darcy, drag): the cell integrals. A cell across an edge is split by
integrating the quadratic through its Simpson densities `H.T` up to the edge (an end layer goes to the side of its
node), and by volume where the cell has none or where they go negative. The parts of a cell add up to its integral and
none is negative. The sphere below the first node (`H.seed`, where given) heats the first layer.
"""
function layer_heating(H, edges::AbstractVector{<:Real}; channel::Int = 0)
    rc = H.r_cells
    E = channel == 0 ? H.shear .+ H.bulk .+ H.darcy .+ H.drag : (H.shear, H.bulk, H.darcy, H.drag)[channel]
    P = E .* (4π / 3) .* (rc[2:end] .^ 3 .- rc[1:end-1] .^ 3)
    out = zeros(length(edges) - 1)
    haskey(H, :seed) && (out[1] += channel == 0 ? sum(H.seed) : H.seed[channel])
    l = 1
    for c in eachindex(P)
        a, b = rc[c], rc[c+1]
        while l < length(out) && edges[l+1] <= a
            l += 1
        end
        # share of the cell in every layer it overlaps
        q = l
        while q <= length(out) && edges[q] < b
            lo = max(a, edges[q]); hi = min(b, edges[q+1])
            hi > lo && (out[q] += cell_part(P[c], view(H.T, :, :, c), channel, a, b, lo, hi))
            q += 1
        end
    end
    return out
end

# integral over [0, s] of the quadratic through (0, t1), (1/2, t2), (1, t3)
quadratic_part(t1, t2, t3, s) = t1 * (2s^3 / 3 - 1.5s^2 + s) + t2 * (2s^2 - 4s^3 / 3) + t3 * (2s^3 / 3 - 0.5s^2)

# whether the densities t of a cell (quadratic through t[1:3] on [0, 1], end layers t[4:5]) are nowhere negative, to
# rounding
function densities_nonneg(t)
    tol = -1e-12 * maximum(abs, t)
    (t[1] < tol || t[3] < tol || t[4] < tol || t[5] < tol) && return false
    qa = 2t[1] - 4t[2] + 2t[3]; qb = -3t[1] + 4t[2] - t[3]   # t(s) = qa s^2 + qb s + t[1]
    s = qa > 0 ? -qb / (2qa) : -1.0                         # interior minimum of a convex quadratic
    return !(0 < s < 1) || t[1] + qb * s + qa * s^2 >= tol
end

# part [lo, hi] of the heating Pc of the cell [a, b] with the densities T of `cell_heating`: by integrating them, or by
# volume where the cell has none (NaN) or where they go negative (a steep layer), so that no part is negative
function cell_part(Pc::Real, T, channel::Int, a::Real, b::Real, lo::Real, hi::Real)
    lo == a && hi == b && return Pc
    isnan(T[1, 1]) && return Pc * (hi^3 - lo^3) / (b^3 - a^3)
    t = channel == 0 ? vec(sum(T, dims = 1)) : T[channel, :]
    densities_nonneg(t) || return Pc * (hi^3 - lo^3) / (b^3 - a^3)
    sa, sb = (lo - a) / (b - a), (hi - a) / (b - a)
    return (b - a) * (quadratic_part(t[1], t[2], t[3], sb) - quadratic_part(t[1], t[2], t[3], sa)) +
           (lo == a ? t[4] : 0.0) + (hi == b ? t[5] : 0.0)
end
