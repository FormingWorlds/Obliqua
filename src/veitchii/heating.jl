# Dissipation of a face-node solution (included in module Veitchii).
#
# Channels and normalisation are those of `get_heating_profile_nodal` (shear, Biot bulk, Darcy, drag; shell means per
# unit forcing). Each channel is a Hermitian quadratic form in the state y and its radial derivative y' at a point
# (`point_densities`); a cell's heating is its integral times r^2 over the cell:
#   - trapezoidal solution, and plain fluid cells: midpoint values and node differences (the displacement-based
#     strain of `strain_parts`; second order). In a fluid y' = A y would divide the tiny Y by mu.
#   - plain Hermite-Simpson cells in solid and mush pieces: Simpson's rule with the Hermite-Simpson stage value at the
#     midpoint and y' = A y (fourth order, `simpson_cell_heating`);
#   - slaved cells (`slaved_cell_heating`) and decoupled end cells (`decoupled_cell_heating`, slaved.jl): Simpson's
#     rule on the state rebuilt from the slaving map, plus the end layer in closed form;
#   - fitted group cells (`fitted_cell_heating`): Simpson's rule on the slow part reconstructed from the slow
#     coordinates, plus the integral of the layer of each group over the cell in closed form (`group_layer_heating`),
#     from the Hermitian form of the channels at the node the layer is attached to.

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
    fitted_cell_heating(fs, sol, i, inf, n, ω; layer_tol=1e-12) -> 4-vector

Heating channels of the fitted group cell i -> i+1 (shell integrals, W per |U_T|^2 divided by 4 pi as in
`face_heating`), summed over the degree blocks of the chain `n` (the channels of different degrees are orthogonal
over the sphere): Simpson's rule on the slow part plus the layer of each group (`group_layer_heating`). A layer whose
amplitude at its node is below `layer_tol` times the node state (||c|| ||R_g|| <= layer_tol ||y||, in the cell
frame) is left out: inside a piece the layers of the previous cell have decayed by exp(-tau) and only rounding is
left, and the error made is at most of order layer_tol L / h of the cell's slow heating (L the scale of the
material, h the cell size); 0 keeps every layer.
"""
function fitted_cell_heating(fs, sol, i::Int, inf, n, ω::Real; layer_tol::Real = 1e-12)
    fg = fs.grid; m = fs.material; sc = fs.scales
    ch = as_chain(n); K = nblocks(ch); ls = ch.degrees
    P = fs.pieces[fg.piece[i+1]]
    porous = P.cls === :mush
    sl = node_slots(P.cls); M = block_layout(P.cls, ch).M        # spheroidal and toroidal slots
    d = inf.d; h = inf.h; hp = h * sc.R0
    ra, rb = fg.r[i], fg.r[i+1]; rm = 0.5 * (ra + rb)
    za = sol.z[i]; zb = sol.z[i+1]
    ỹa = za ./ d; ỹb = zb ./ d                              # node states in the cell frame
    Pa, Pm, Pb = inf.Pa, inf.Pm, inf.Pb
    kept = inf.kept
    # slow coordinates at the nodes, Hermite-Simpson stage value at the midpoint
    σa = Pa.Ls * ỹa; σb = Pb.Ls * ỹb
    σm = 0.5 .* (σa .+ σb) .+ (h / 8) .* (Pa.B * σa .- Pb.B * σb)
    mts = (fs.mat[i], material_at(m, rm, P), fs.mat[i+1])
    # states carry the toroidal W of a rotating chain next to the spheroidal blocks (`chain_state`)
    dens(mt, r, X, Xp) = chain_densities(mt, r, ch, ω, X, Xp, porous)
    form(mt, r, X, Xp, Y, Yp) = chain_form(mt, r, ch, ω, X, Xp, Y, Yp, porous)
    cstate(x, ϕ; scale = 1.0) = chain_state(x, P.cls, ch, sc.Sd, ϕ; scale = scale)
    # slow part (with the slaved fast part) and its derivative at a, m, b, physical, per degree block
    E0x(x) = (v = zeros(ComplexF64, M); v[kept] .= x; v)       # E0 x without the selection matrix
    function slow_state(Pt, σ, ϕ)
        Eσ = E0x(σ)
        s = Pt.S.Π * Eσ
        ỹ = s .+ fast_apply(Pt.S, Pt.Πp * s)
        ỹp = Pt.Πp * Eσ .+ Pt.S.Π * E0x(Pt.B * σ)
        return cstate(d .* ỹ, ϕ), cstate(d .* ỹp, ϕ; scale = sc.R0)
    end
    pts = ((Pa, σa, ra), (Pm, σm, rm), (Pb, σb, rb))
    out = zeros(4)
    us = Vector{Any}(undef, 3)
    for (q, (Pt, σ, r)) in enumerate(pts)
        u, up = slow_state(Pt, σ, mts[q].ϕ)
        us[q] = (u, up)
        out .+= (hp / 6) * (q == 2 ? 4 : 1) * r^2 .* dens(mts[q], r, u, up)
    end
    # layers of the two groups, in closed form
    return out .+ group_layer_heating(inf, ỹa, ỹb, us, mts, ra, rb, hp, d, cstate, form, layer_tol)
end

"""
    group_layer_heating(inf, ỹa, ỹb, us, mts, ra, rb, hp, d, cstate, form, layer_tol) -> 4-vector

Layer heating of a fitted cell written by groups (`fitted_rows_group`): the layer of the upward-decaying group sits at
node a, f(x) = R_u exp(Λ_u x) c (x in [0, hp] from a), that of the downward group at b (x in [-hp, 0] from b), with c
the group amplitudes L_g Dev y at that node. With the Hermitian form of the channels on the basis vectors,
W_jk = <v_j, v_k> (v_j: column j of R_g with its derivative R_g Λ_g), and the slow state u at the node,

    int D(u + f) - D(u) = 2 Re( w' I1 c ) + c' X c,   w_j = <u, v_j>,   I1 = int exp(Λ x) dx,
    Λ' X + X Λ = [exp(Λ' x) W exp(Λ x)] over the interval (a Sylvester equation of the group size),

which for a diagonal Λ is the sum over single modes, 2 Re(<u, v_j> c_j I1_j) + sum_jk conj(c_j) c_k W_jk I2_jk.
"""
function group_layer_heating(inf, ỹa, ỹb, us, mts, ra, rb, hp, d, cstate, form, layer_tol)
    out = zeros(4)
    Pa, Pb = inf.Pa, inf.Pb
    # the upward-decaying group lives at node a, the downward-decaying one at node b; each layer is integrated with
    # the material and slow state of its own node (it is thin, so they do not vary across it)
    for (side, Rg, Lg, Λg, Dev, ỹ, mt, r, (u, up)) in
        ((:a, Pa.S.G.Ru, Pa.S.G.Lu, Pa.S.G.Λu, Pa.Dev, ỹa, mts[1], ra, us[1]),
         (:b, Pb.S.G.Rd, Pb.S.G.Ld, Pb.S.G.Λd, Pb.Dev, ỹb, mts[3], rb, us[3]))
        ng = size(Λg, 1)
        ng == 0 && continue
        # skip a layer whose amplitude is rounding only (see `layer_tol` in fitted_cell_heating)
        c = Lg * (Dev * ỹ)                                   # group amplitudes at the node
        norm(c, Inf) * opnorm(Rg, Inf) > layer_tol * norm(ỹ, Inf) || continue
        R0 = hp / inf.h                                     # radius scale (hp = h R0)
        Λp = Λg ./ R0                                       # [1/m]
        RΛ = Rg * Λg
        # basis vectors v_j (columns of R_g) and their derivatives (columns of R_g Λ_g), physical, per degree block
        vs = [cstate(d .* Rg[:, j], mt.ϕ) for j in 1:ng]
        vps = [cstate(d .* RΛ[:, j], mt.ϕ; scale = R0) for j in 1:ng]
        Iₙ = Matrix{ComplexF64}(I, ng, ng)
        # propagator across the cell and I1 = int exp(Λ x) dx over [0, hp] (side a) or [-hp, 0] (side b)
        Eh = side === :a ? exp(Λp .* hp) : exp(-Λp .* hp)
        I1 = side === :a ? Λp \ (Eh - Iₙ) : Λp \ (Iₙ - Eh)
        Ic = I1 * c
        Wf = [form(mt, r, vs[j], vps[j], vs[k], vps[k]) for j in 1:ng, k in 1:ng]   # 4-vectors (one per channel)
        acc = zeros(ComplexF64, 4)
        # cross terms slow state x layer: 2 Re(w' I1 c)
        for j in 1:ng
            acc .+= 2 .* real.(form(mt, r, u, up, vs[j], vps[j]) .* Ic[j])
        end
        # layer x layer terms per channel: c' X c with X from a Sylvester equation of the group size
        for q in 1:4
            W = [Wf[j, k][q] for j in 1:ng, k in 1:ng]
            rhs = side === :a ? Eh' * W * Eh - W : W - Eh' * W * Eh
            X = sylvester(Matrix(Λp'), Λp, -rhs)              # Λ' X + X Λ = rhs
            acc[q] += dot(c, X * c)
        end
        out .+= r^2 .* real.(acc)
    end
    return out
end

"""
    simpson_cell_heating(fs, sol, i, n, ω) -> 4-vector

Heating channels of a Hermite-Simpson cell without fitted modes in a solid or mush piece: Simpson's rule with the
Hermite-Simpson stage value at the midpoint and y' = A y, summed over the degree blocks of the chain `n`.
"""
function simpson_cell_heating(fs, sol, i::Int, n, ω::Real)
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
    Aa = node_matrix(mts[1], ra, P.cls, ωs, ch, sc; kw...)
    Am = node_matrix(mts[2], rm, P.cls, ωs, ch, sc; kw...)
    Ab = node_matrix(mts[3], rb, P.cls, ωs, ch, sc; kw...)
    za = sol.z[i]; zb = sol.z[i+1]
    zm = 0.5 .* (za .+ zb) .+ (h / 8) .* (Aa * za .- Ab * zb)   # Hermite-Simpson stage value
    out = zeros(4)
    # Simpson's rule over a, m, b with y' = A y at each point (A non-dimensional: divide by R0 for d/dr)
    for (q, (A, z, r)) in enumerate(((Aa, za, ra), (Am, zm, rm), (Ab, zb, rb)))
        ys = block_states(z, sl, sc.Sd, mts[q].ϕ, K)
        yps = block_states(A * z, sl, sc.Sd, mts[q].ϕ, K)
        for b in 1:K
            out .+= ((rb - ra) / 6) * (q == 2 ? 4 : 1) * r^2 .*
                    collect(point_densities(mts[q], r, ch.degrees[b], ω, ys[b], yps[b] ./ sc.R0, porous))
        end
        if ntor(ch) > 0
            lay = block_layout(P.cls, ch); Az = A * z
            for (t, l) in enumerate(ch.tdeg)
                o = lay.toffs[t]
                W = sc.Sd[2] * z[o+1]; Wp = sc.Sd[2] * Az[o+1] / sc.R0
                out .+= ((rb - ra) / 6) * (q == 2 ? 4 : 1) * r^2 .* toroidal_densities(mts[q], r, l, ω, W, Wp)
            end
        end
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
for `cell_average`), `shear`, `bulk`, `darcy`, `drag` (shell-mean densities, W m^-3 per |U_T|^2) and `P_total` (W per
|U_T|^2). The quadrature follows the cell rule of the solution (header of this file). For a chain of degrees (the
`chain` of `sol`) the channels are summed over the degrees.
"""
function face_heating(fs, sol, n; layer_tol::Real = 1e-12)
    fg = fs.grid; m = fs.material
    ω = fs.σ
    ch = haskey(sol, :chain) ? sol.chain : as_chain(n)
    ys = haskey(sol, :ys) ? sol.ys : [sol.y]; wsb = haskey(sol, :ws) ? sol.ws : [sol.w]
    r_cells, cells = cell_faces(fg)
    Nc = length(cells)
    Eμ = zeros(Nc); Eκ = zeros(Nc); El = zeros(Nc); Ed = zeros(Nc)
    rule = get(sol, :rule, :trapezoid)
    cinf = get(sol, :cellinfo, nothing)
    # quadrature by cell kind: end, slaved and fitted cells carry their data in cellinfo
    for (c, i) in enumerate(cells)
        P = fs.pieces[fg.piece[i+1]]
        if cinf !== nothing && cinf[i] !== nothing && haskey(cinf[i], :decoupled)
            Eμ[c], Eκ[c], El[c], Ed[c] = decoupled_cell_heating(fs, sol, i, cinf[i], ch, ω)
            continue
        elseif cinf !== nothing && cinf[i] !== nothing && haskey(cinf[i], :slaved)
            Eμ[c], Eκ[c], El[c], Ed[c] = slaved_cell_heating(fs, sol, i, cinf[i], ch, ω)
            continue
        elseif cinf !== nothing && cinf[i] !== nothing && cinf[i].nf > 0
            Eμ[c], Eκ[c], El[c], Ed[c] = fitted_cell_heating(fs, sol, i, cinf[i], ch, ω; layer_tol = layer_tol)
            continue
        elseif P.cls === :inviscid
            # energy flux through the faces (inviscid.jl); split by volume where it straddles a layer edge
            Eμ[c], Eκ[c], El[c], Ed[c] = inviscid_cell_heating(fs, sol, i, ch, ω)
            continue
        elseif rule !== :trapezoid && P.cls !== :fluid
            Eμ[c], Eκ[c], El[c], Ed[c] = simpson_cell_heating(fs, sol, i, ch, ω)
            continue
        end
        # trapezoidal solution or fluid cell: midpoint values and node differences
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
            Eμ[c] += ω * imag(mt.μ) * shear_integral(e, s, a, bb, L) * wgt
            Eκ[c] += common.biot_bulk_dissipation([e + 2a], [p], ω, Kb, mt.α, porous ? mt.ϕ : 0.0, mt.Kl, mt.Ks)[1] *
                     wgt
            if porous
                y9 = darcy_y9(mt.k, ω, mt.ϕ, mt.ηl, rm, mt.ρl, mt.g, ym[1], ym[5], ym[7], ym[8])
                El[c] += 0.5 * mt.ϕ^2 * ω^2 * (mt.ηl / mt.k) * (abs2(ym[8]) + L * abs2(y9)) * wgt
            end
            mt.σR > 0 && (Ed[c] += 0.5 * mt.ρ * mt.σR * ω^2 * L * abs2(V) * wgt)
            mt.σRr > 0 && (Ed[c] += 0.5 * mt.ρ * mt.σRr * ω^2 * abs2(U) * wgt)
        end
        # toroidal blocks of a rotating chain: displacement differences, as the spheroidal V
        for (t, l) in enumerate(ch.tdeg)
            ts = sol.ts[t]
            Wm = 0.5 * (ts[1, i] + ts[1, i+1]); Wp = (ts[1, i+1] - ts[1, i]) / h
            dens = toroidal_densities(mt, rm, l, ω, Wm, Wp)
            Eμ[c] += dens[1] * wgt; Ed[c] += dens[4] * wgt
        end
    end
    P_total = sum(Eμ) + sum(Eκ) + sum(El) + sum(Ed)
    dvol = 4π / 3 .* (r_cells[2:end] .^ 3 .- r_cells[1:end-1] .^ 3)
    return (r_cells = r_cells, shear = Eμ ./ dvol, bulk = Eκ ./ dvol, darcy = El ./ dvol, drag = Ed ./ dvol,
            P_total = P_total)
end

"""
    face_solve_column(fs; n=2, cell_rule=:trapezoid, kwargs...) -> NamedTuple

One frequency of the face-node column: `face_solve` (keyword arguments passed on, `degrees` and `forced` included),
heating and energy closure (P_total over the tidal work of every forced degree).
"""
function face_solve_column(fs; n::Int = 2, cell_rule::Symbol = :trapezoid, core_route::Symbol = :auto,
                           layer_tol::Real = 1e-12, kwargs...)
    sol = face_solve(fs, n; cell_rule = cell_rule, core_route = core_route, kwargs...)
    h = face_heating(fs, sol, sol.chain; layer_tol = layer_tol)
    ch = sol.chain
    P_tide = sum(tidal_work(sol.ks[b], l, sol.r_top, fs.σ) for (b, l) in enumerate(ch.degrees) if l in ch.forced)
    return (k = sol.k, h = sol.h, sol = sol, heating = h, P_tide = P_tide, closure = h.P_total / P_tide,
            passive = sign(fs.σ) * imag(sol.k) <= 0)
end

"""
    layer_heating(H, edges) -> Vector{Float64}

Heating of every interior layer [edges[l], edges[l+1]] (W per |U_T|^2) from the face heating `H`: the cell integrals,
split by volume where a cell straddles an edge (as `cell_average`). Exact when every edge is a node of the grid.
"""
function layer_heating(H, edges::AbstractVector{<:Real})
    rc = H.r_cells
    P = (H.shear .+ H.bulk .+ H.darcy .+ H.drag) .* (4π / 3) .* (rc[2:end] .^ 3 .- rc[1:end-1] .^ 3)
    out = zeros(length(edges) - 1)
    l = 1
    for c in eachindex(P)
        a, b = rc[c], rc[c+1]
        while l < length(out) && edges[l+1] <= a
            l += 1
        end
        # share of the cell in every layer it overlaps, by volume
        q = l
        while q <= length(out) && edges[q] < b
            lo = max(a, edges[q]); hi = min(b, edges[q+1])
            hi > lo && (out[q] += P[c] * (hi^3 - lo^3) / (b^3 - a^3))
            q += 1
        end
    end
    return out
end
