# Slaved inviscid runs (included in module Veitchii): the buoyancy pair (U, D) of every spheroidal degree eliminated
# onto the slow pair (Phi, Psi~), as the compaction pair of a mush (slaved.jl).
#
# At low frequency the pair decays with λ² ∝ n(n+1) N² / (r² s*), 1/|λ| from metres to millimetres below 1e-12 rad/s.
# A full inviscid cell gets the quasi-static balance of the pair as a cancellation of in-phase terms of size |k|, and
# the nearly imaginary B = n(n+1) / (r² ρ s*) turns the rounding of that cancellation into the out-of-phase part,
# where Im k lives: each full cell adds about 0.1 ε|k| / |Im k| to the rounding of Im k. A slaved cell forms the
# reduced matrix by elimination, which keeps Im B to its own rounding. A slaved node stores (Phi, Psi~) of the cell
# variables; the cells use the density slope of their own quadratic. The zeros of N² inside knot intervals are bridged
# (turning.jl).

# stored state (U, Phi, D, Psi) <-> cell variables (U, Phi, D, Psi~ = Psi + c U), c = 4 pi G rho of the point
function inviscid_tocell(z::AbstractVector, c::Real)
    y = Vector{ComplexF64}(z)
    for b in 1:length(z)÷4
        o = 4(b - 1); y[o+4] += c * y[o+1]
    end
    return y
end
function inviscid_tostored(z::AbstractVector, c::Real)
    y = Vector{ComplexF64}(z)
    for b in 1:length(z)÷4
        o = 4(b - 1); y[o+4] -= c * y[o+1]
    end
    return y
end
# embedding of a slaved inviscid node: reduced cell variables (Phi, Psi~) -> full stored state
function inviscid_embedding(H::AbstractMatrix, ss::SlaveSpec, c::Real)
    E = embedding(H, ss.slow, ss.fast)
    for b in 1:size(E, 1)÷4
        o = 4(b - 1); E[o+4, :] .-= c .* E[o+1, :]
    end
    return E
end

# cell-variable matrix at node i with the mean chord slope of the density to its in-piece neighbours (equal on both
# sides inside a knot interval), for the slaving decision at the node
function inviscid_node_matrix(fs, A::Vector, i::Int, ch::Chain)
    fg = fs.grid; sc = fs.scales; N = length(fg.r)
    sl = 0.0; ns = 0
    for j in (i - 1, i)
        (1 <= j < N && !fg.link[j]) || continue
        sl += (fs.mat[j+1].ρ - fs.mat[j].ρ) / sc.ρ0 / ((fg.r[j+1] - fg.r[j]) / sc.R0); ns += 1
    end
    X = copy(A[i])
    add_density_slope!(X, ns == 0 ? 0.0 : sl / ns, fs.mat[i], ch, sc)
    return X
end

# relative change of the reduced matrix X against Y, real part over |Re Y| and imaginary part over |Im Y| (Inf norms,
# row sums in one pass); a change of Im of at most cfloor ulp of Re Y is rounding and counts as zero
function reduced_change(X::AbstractMatrix, Y::AbstractMatrix, cfloor::Real)
    nR = 0.0; dR = 0.0; dI = 0.0; nI = 0.0
    @inbounds for i in axes(X, 1)
        sR = 0.0; sdR = 0.0; sdI = 0.0; sI = 0.0
        for j in axes(X, 2)
            y = Y[i, j]; d = X[i, j] - y
            sR += abs(real(y)); sdR += abs(real(d)); sdI += abs(imag(d)); sI += abs(imag(y))
        end
        nR = max(nR, sR); dR = max(dR, sdR); dI = max(dI, sdI); nI = max(nI, sI)
    end
    dR /= max(nR, floatmin())
    dI <= cfloor * eps() * nR && return dR
    return max(dR, dI / max(nI, floatmin()))
end

"""
    inviscid_cell_slaving(fs, A, i, ch, ss, bridges, opt; scr=nothing) -> NamedTuple

Slaving data of the inviscid cell i -> i+1: the points at a, m, b with the density slope of the cell's quadratic
(`inviscid_cell_mats!`), the maps and reduced matrices there, `c` = 4 pi G rho at the three points and the
convergence `conv` (`stretch_converge` with the options `opt` of `slave_options`, in the scratch `scr`). A cell
within `opt.band` bridge half widths of a treated zero (`bridges`) takes each point's map and reduced matrix from
`zero_point` (`pointwise`; `bridged` counts its points inside the bridge).
"""
function inviscid_cell_slaving(fs, A::Vector, i::Int, ch::Chain, ss::SlaveSpec, bridges, opt; scr = nothing)
    fg = fs.grid; sc = fs.scales
    P = fs.pieces[fg.piece[i+1]]
    ra, rb = fg.r[i], fg.r[i+1]; rm = 0.5 * (ra + rb); h = rb / sc.R0 - ra / sc.R0    # as x[i+1] - x[i] of the rows
    mtm = material_at(fs.material, rm, P)
    Am = node_matrix(mtm, rm, :inviscid, fs.σ / sc.ω0, ch, sc; inertial_terms = fs.inertial_terms)
    Aa = similar(Am); Ab = similar(Am)
    inviscid_cell_mats!(Aa, Am, Ab, fs, A, i, mtm, ch)
    pa, pm, pb = GPoint(Aa, ss), GPoint(Am, ss), GPoint(Ab, ss)
    c = (inviscid_coeffs(fs.mat[i], sc)[3], inviscid_coeffs(mtm, sc)[3], inviscid_coeffs(fs.mat[i+1], sc)[3])
    rr = (ra, rm, rb)
    zi = findfirst(zb -> zb.lo <= rm <= zb.hi && rb >= zb.r0 - max(opt.band, 1.0) * zb.w &&
                         ra <= zb.r0 + max(opt.band, 1.0) * zb.w, bridges)
    if zi !== nothing
        zb = bridges[zi]
        ev = Tuple(zero_point(fs, zb, r, ch, ss, opt) for r in rr)
        return (Ha = ev[1][1], Ba = ev[1][2], Hm = ev[2][1], Bm = ev[2][2], Hb = ev[3][1], Bb = ev[3][2], h = h,
                pa = pa, pm = pm, pb = pb, ss = ss, c = c, conv = maximum(e[3] for e in ev),
                bridged = count(r -> abs(r - zb.r0) <= zb.w, rr), pointwise = true)
    end
    Hs, Bs, conv = stretch_converge((pa, pm, pb), (pa.H0, pm.H0, pb.H0), h, ss, opt; scr = scr)
    Ha, Hm, Hb = copy.(Hs); Ba, Bm, Bb = copy.(Bs)
    return (Ha = Ha, Ba = Ba, Hm = Hm, Bm = Bm, Hb = Hb, Bb = Bb, h = h, pa = pa, pm = pm, pb = pb, ss = ss, c = c,
            conv = conv, bridged = 0, pointwise = false)
end

# ---- heating and midpoint values of the slaved inviscid kinds

# drag and bulk densities [W m^-3 per |U_T|^2] times r^2 of the stored state z of an inviscid point (material mt, r [m])
function inviscid_densities(fs, z::AbstractVector, mt::MaterialAt, r::Real, ch::Chain, ω::Real)
    sc = fs.scales; Sd = sc.Sd; K = nblocks(ch)
    e = inviscid_parts(mt, r, fs.σ / sc.ω0, ch, sc; inertial_terms = fs.inertial_terms).E * z
    y = inviscid_physical(z, mt, ch, sc)
    dr = 0.0; bu = 0.0
    for (b, l) in enumerate(ch.degrees)
        o = 4(b - 1); U = Sd[1] * z[o+1]; Vt = Sd[2] * e[b]; X = Sd[3] * y[o+3]
        dr += 0.5 * mt.ρ * ω^2 * (mt.σR * l * (l + 1) * abs2(Vt) + mt.σRr * abs2(U))
        bu += 0.5 * ω * imag(mt.Ks) * abs2(X / mt.Ks)
    end
    for (t, l) in enumerate(ch.tdeg)
        dr += 0.5 * mt.ρ * mt.σR * ω^2 * l * (l + 1) * abs2(Sd[2] * e[K+t])
    end
    return dr * r^2, bu * r^2
end

# the stored states of a slaved inviscid cell at a, m and b (the nodes rebuilt with the cell's own maps)
function inviscid_slaved_states(sol, i::Int, c::InvSlavedCell)
    s = c.s
    xa = inviscid_tocell(sol.z[i], c.c[1])[s.slow]; xb = inviscid_tocell(sol.z[i+1], c.c[3])[s.slow]
    xm = 0.5 .* (xa .+ xb) .+ (s.h / 8) .* (s.Ba * xa .- s.Bb * xb)
    return (inviscid_tostored(embed_state(s.Ha, xa, s.slow, s.fast), c.c[1]),
            inviscid_tostored(embed_state(s.Hm, xm, s.slow, s.fast), c.c[2]),
            inviscid_tostored(embed_state(s.Hb, xb, s.slow, s.fast), c.c[3]))
end

"""
    inviscid_slaved_heating(fs, sol, i, c, ch, ω) -> 4-vector

Heating channels of a slaved inviscid cell: Simpson's rule on the drag and bulk densities of the rebuilt states at
a, m and b (the tangential motion from the map E of each point).
"""
function inviscid_slaved_heating(fs, sol, i::Int, c::InvSlavedCell, ch::Chain, ω::Real)
    ra, rb = fs.grid.r[i], fs.grid.r[i+1]; rm = 0.5 * (ra + rb)
    mtm = material_at(fs.material, rm, fs.pieces[fs.grid.piece[i+1]])
    za, zm, zb = inviscid_slaved_states(sol, i, c)
    da = inviscid_densities(fs, za, fs.mat[i], ra, ch, ω)
    dm = inviscid_densities(fs, zm, mtm, rm, ch, ω)
    db = inviscid_densities(fs, zb, fs.mat[i+1], rb, ch, ω)
    w = (rb - ra) / 6
    return [0.0, w * (da[2] + 4dm[2] + db[2]), 0.0, w * (da[1] + 4dm[1] + db[1])]
end

# the nodes of an inviscid end cell in cell variables (the slaved one on the cell's own map)
function inviscid_end_nodes(sol, i::Int, c::InvEndCell)
    e = c.e
    za = inviscid_tocell(sol.z[i], c.c[1]); zb = inviscid_tocell(sol.z[i+1], c.c[3])
    e.ea === nothing && (za = embed_state(e.Ha, za[e.slow], e.slow, e.fast))
    e.eb === nothing && (zb = embed_state(e.Hb, zb[e.slow], e.slow, e.fast))
    return za, zb
end

"""
    inviscid_end_heating(fs, sol, i, c, ch, ω) -> 4-vector

Heating channels of an inviscid end cell: the total from the energy flux through its faces (`inviscid_flux`, which
includes the layer at its full node; none below the first node, as `inviscid_cell_heating`), the bulk channel by the
trapezoidal rule, the drag channel the rest.
"""
function inviscid_end_heating(fs, sol, i::Int, c::InvEndCell, ch::Chain, ω::Real)
    za, zb = inviscid_end_nodes(sol, i, c)
    sa, sb = inviscid_tostored(za, c.c[1]), inviscid_tostored(zb, c.c[3])
    Fa = i == 1 ? 0.0 : inviscid_flux(fs, i, sa, ch)
    total = inviscid_flux(fs, i + 1, sb, ch) - Fa
    ra, rb = fs.grid.r[i], fs.grid.r[i+1]
    bulk = 0.5 * (inviscid_densities(fs, sa, fs.mat[i], ra, ch, ω)[2] +
                  inviscid_densities(fs, sb, fs.mat[i+1], rb, ch, ω)[2]) * (rb - ra)
    return [0.0, bulk, 0.0, total - bulk]
end

inviscid_slaved_stage(sol, i::Int, c::InvSlavedCell) = inviscid_slaved_states(sol, i, c)[2]
inviscid_end_stage(sol, i::Int, c::InvEndCell) =
    inviscid_tostored(decoupled_stage((z = Dict(i => inviscid_tocell(sol.z[i], c.c[1]),
                                                i + 1 => inviscid_tocell(sol.z[i+1], c.c[3])),), i, c.e), c.c[2])
