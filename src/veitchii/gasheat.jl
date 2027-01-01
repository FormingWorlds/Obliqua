# Slaved gas runs under a heating source (included in module Veitchii): the fast states follow the slow ones as
# z = H x + g, with the map H of the unheated run and a particular part g (`source_maps`, `HeatedCell`).

using SparseArrays: findnz

"""
    AffineEmbedding(E, e0)

Full stored state E x + e0 of the reduced state x of a slaved gas node under heating, e0 its particular state (0, g)
(`HeatedCell`); `face_solve` forms it as `emb * x`, as for the linear embeddings of slaved.jl.
"""
struct AffineEmbedding
    E::Matrix{ComplexF64}
    e0::Vector{ComplexF64}
end
Base.:*(a::AffineEmbedding, x::AbstractVector) = a.E * x .+ a.e0

"""
    HeatedCell(cell, ys, f)

Slaved or end cell `cell` of a gas run under a heating source s (`gas_cell_source`, w' = A w + s in the cell
variables). The fast states z = (U, D) follow the slow ones x = (Phi, Psi~) as z = H x + g, with the slaving map H of
the unheated run, so that the heating does not change which nodes are slaved, and the particular part g of

    g' = (A22 - H A12) g + s_f - H s_s        (s_f, s_s: the source on the fast and the slow slots),

slaved as H is (`source_maps`); the slow states obey x' = B x + f, f = A12 g + s_s. `ys` holds the particular states
(0, g) in the cell variables at the points a, m, b of the cell and `f` the sources there. The rows are those of
`cell`, their right-hand side `heated_rhs`; the midpoint value is `heated_stage`.
"""
struct HeatedCell{C<:GapCell} <: GapCell
    cell::C
    ys::NTuple{3,Vector{ComplexF64}}
    f::NTuple{3,Vector{ComplexF64}}
end

is_end(c::HeatedCell) = is_end(c.cell)
cell_stage(c::HeatedCell, fs, sol, i::Int, ch; scratch = nothing) = heated_stage(sol, i, c)
cell_heating(c::HeatedCell, fs, sol, i::Int, ch, ω::Real; layer_tol::Real = 1e-12, T = nothing) =
    gas_cell_heating(fs, sol, i, ch, ω; cell = c)
cell_bytes(c::HeatedCell) = cell_bytes(c.cell) + sum(sizeof, c.ys) + sum(sizeof, c.f)
gas_end_drag(fs, sol, i::Int, c::HeatedCell, ch::Chain, ω::Real) =
    gas_end_drag(fs, sol, i, c.cell, ch, ω; ys = c.ys, f = c.f)
cell_work(fs, heat, sol, i::Int, c::HeatedCell, zm) =
    is_end(c) ? heated_end_work(fs, heat, sol, i, c) : gas_cell_work(fs, heat, sol, i, zm)

"""
    source_maps(Ls, qs, W) -> Vector of g

Particular fast states g_p at points p with the fast matrices Ls[p] = A22 - H A12 and the sources qs[p] = s_f - H s_s:
the solution of L_p g_p - g'_p = -q_p, with g' from the derivative weights W[p] = (points, weights)
(`stencil_weights`, `cell_weights`), the discrete form of g' = L g + q that the slaving iteration g <- L^-1 (g' - q)
converges to. One sparse solve, on rows scaled by powers of 2: the rows hold entries of order 1 / (σ σ_R) next to
entries of order 1, as in `equilibrate_rows`.
"""
function source_maps(Ls::AbstractVector, qs::AbstractVector, W::AbstractVector)
    n = length(Ls); nf = size(Ls[1], 1); nt = n * nf
    Is = Int[]; Js = Int[]; Vs = ComplexF64[]
    for p in 1:n
        o = nf * (p - 1)
        for b in 1:nf, a in 1:nf
            push!(Is, o + a); push!(Js, o + b); push!(Vs, Ls[p][a, b])
        end
        r, w = W[p]
        for (k, q) in enumerate(r), a in 1:nf
            push!(Is, o + a); push!(Js, nf * (q - 1) + a); push!(Vs, -w[k])
        end
    end
    Is, Js, Vs = findnz(sparse(Is, Js, Vs, nt, nt))
    rmax = zeros(nt)
    foreach(k -> rmax[Is[k]] = max(rmax[Is[k]], abs(Vs[k])), eachindex(Vs))
    d = [m > 0 ? exp2(-exponent(m)) : 1.0 for m in rmax]
    g = sparse(Is, Js, d[Is] .* Vs, nt, nt) \ (.-d .* reduce(vcat, qs))
    return [g[nf*(p-1)+1:nf*p] for p in 1:n]
end

# derivative weights of the quadratic through the points a, m, b of a cell of width h (as `cell_derivs`)
cell_weights(h::Real) = [(1:3, [-3.0, 4.0, -1.0] ./ h), (1:3, [-1.0, 0.0, 1.0] ./ h), (1:3, [1.0, -4.0, 3.0] ./ h)]

# sources S (cell variables), fast matrices L = A22 - H A12 and fast sources q = s_f - H s_s at the points G (radii
# r [m], maps H) of a heated gas run
function source_terms(fs, heat, G, H, r, ss::SlaveSpec, ch::Chain)
    M = length(ss.slow) + length(ss.fast)
    S = [gas_cell_source(fs, heat, r[p], ch, M) for p in eachindex(G)]
    Ls = [G[p].A22 .- H[p] * G[p].A12 for p in eachindex(G)]
    qs = [S[p][ss.fast] .- H[p] * S[p][ss.slow] for p in eachindex(G)]
    return S, Ls, qs
end

"""
    range_source(fs, heat, G, W, H, X, ss, ch) -> Vector of g

Particular fast states of a slaved gas range under the heating `heat` at the points of the range (`range_cells`: the
points G at x = X = r / R0, their derivative stencils W and the maps H of the range), one `source_maps` solve.
"""
function range_source(fs, heat, G, W, H, X, ss::SlaveSpec, ch::Chain)
    _, Ls, qs = source_terms(fs, heat, G, H, X .* fs.scales.R0, ss, ch)
    return source_maps(Ls, qs, W)
end

"""
    heated_cell(fs, heat, c, cd, i, ch) -> HeatedCell

The slaved or end gas cell i (kind `c`, slaving data `cd`: the maps Ha, Hm, Hb at the points pa, pm, pb) under the
heating `heat`: g from its range (`cd.g`, `range_source`) or, where the range keeps the maps of its cells, from the
cell's own quadratic (`source_maps` with `cell_weights`).
"""
function heated_cell(fs, heat, c::GapCell, cd, i::Int, ch::Chain)
    ss = cd.ss; M = length(ss.slow) + length(ss.fast)
    r = (fs.grid.r[i], 0.5 * (fs.grid.r[i] + fs.grid.r[i+1]), fs.grid.r[i+1])
    G = (cd.pa, cd.pm, cd.pb)
    S, Ls, qs = source_terms(fs, heat, G, (cd.Ha, cd.Hm, cd.Hb), r, ss, ch)
    g = get(cd, :g, nothing)
    g === nothing && (g = source_maps(Ls, qs, cell_weights(cd.h)))
    ys = ntuple(q -> (y = zeros(ComplexF64, M); y[ss.fast] .= g[q]; y), 3)
    f = ntuple(q -> G[q].A12 * g[q] .+ S[q][ss.slow], 3)
    return HeatedCell(c, ys, f)
end

"""
    heated_rhs(c, Cu, Du, Cl, Dl, up) -> (su, sl)

Right-hand sides of the rows of the heated slaved or end cell `c` (`HeatedCell`; rows C y_a + D y_b = s): the
Hermite-Simpson source of x' = B x + f (of x^ in an end cell), -(h/6 (f_a + f_b) + 2h/3 f_m + h^2/12 B_m (f_a - f_b)),
split into the upper rows (reduced positions `up`) and the lower ones, zero on the layer rows of an end cell; at a
full node of an end cell the rows applied to its particular state (0, g) are added, as its layer state is
z~ = z - H x - g.
"""
function heated_rhs(hc::HeatedCell, Cu, Du, Cl, Dl, up)
    c = hc.cell; fa, fm, fb = hc.f; h = c.h
    S = (h / 6) .* (fa .+ fb) .+ (2h / 3) .* fm .+ (h^2 / 12) .* (c.Bm * (fa .- fb))
    isup = falses(length(S)); isup[up] .= true
    su = zeros(ComplexF64, size(Cu, 1)); sl = zeros(ComplexF64, size(Cl, 1))
    su[1:count(isup)] .= .-S[isup]; sl[1:count(.!isup)] .= .-S[.!isup]
    if c isa EndCell
        c.ea === nothing || (ya = tostored(c.vars[1], hc.ys[1]); su .+= Cu * ya; sl .+= Cl * ya)
        c.eb === nothing || (yb = tostored(c.vars[3], hc.ys[3]); su .+= Du * yb; sl .+= Dl * yb)
    end
    return su, sl
end

"""
    heated_end_work(fs, heat, sol, i, c) -> Float64

Work [W] of the heating on the motion in the heated end cell i (`HeatedCell` of an `EndCell`): Simpson's rule on the
work density (`gas_work_density`) of the states on the slow manifold (`end_cell_parts`), plus the work on the layer of
each full node in closed form. The work density is linear in the layer state: the layer V exp(Λ s) c adds the
density without the heating's own term (`forced = false`) of its integral V I1 c, the coefficients taken at the node.
The divergence of the layer integrates to its jump in U, of order 1/σ under heating (the circulation meets the ground
in the layer): Simpson's rule on the node value put the heating work of the test gas 7.7e-2 low at 4 cells per H.
"""
function heated_end_work(fs, heat, sol, i::Int, hc::HeatedCell)
    ra, rb = fs.grid.r[i], fs.grid.r[i+1]
    us, lays = end_cell_parts(fs, sol, i, hc.cell; ys = hc.ys, f = hc.f)
    W = (rb - ra) / 6 * (gas_work_density(fs, heat, ra, us[1]) + 4gas_work_density(fs, heat, 0.5 * (ra + rb), us[2]) +
                         gas_work_density(fs, heat, rb, us[3]))
    for (q, V, _, _, I1, cc) in lays
        W += gas_work_density(fs, heat, q == 1 ? ra : rb, V * (I1 * cc); forced = false)
    end
    return W
end

# slow states x (x^ in an end cell) and layer states z~ at the nodes of the heated cell i: the node states less their
# particular states (`decoupled_node`)
function heated_nodes(sol, i::Int, hc::HeatedCell)
    c = hc.cell
    wa = tocell(c.vars[1], sol.z[i]) .- hc.ys[1]; wb = tocell(c.vars[3], sol.z[i+1]) .- hc.ys[3]
    c isa EndCell || return wa[c.slow], nothing, wb[c.slow], nothing
    xa, zta = decoupled_node(wa, c.ea, c.slow, c.fast); xb, ztb = decoupled_node(wb, c.eb, c.slow, c.fast)
    return xa, zta, xb, ztb
end

"""
    heated_stage(sol, i, c) -> stored state

Midpoint value of the heated slaved or end cell i (`HeatedCell`), as `slaved_stage` and `decoupled_stage` with the
sources and the particular states: x_m = (x_a + x_b) / 2 + h/8 (B_a x_a + f_a - B_b x_b - f_b), z_m = H_m x_m + g_m,
plus the layers of an end cell.
"""
function heated_stage(sol, i::Int, hc::HeatedCell)
    c = hc.cell; slow, fast = c.slow, c.fast; h = c.h; fa, _, fb = hc.f
    xa, zta, xb, ztb = heated_nodes(sol, i, hc)
    xm = 0.5 .* (xa .+ xb) .+ (h / 8) .* (c.Ba * xa .+ fa .- c.Bb * xb .- fb)
    z = embed_state(c.Hm, xm, slow, fast) .+ hc.ys[2]
    if c isa EndCell
        for (e, zt, sg) in ((c.ea, zta, 1), (c.eb, ztb, -1))
            e === nothing && continue
            w = e.D .* (e.Q1 * (exp(e.T11 .* (sg * h / 2)) * (e.Q1' * (zt ./ e.D))))
            Mw = e.M * w
            z[slow] .+= Mw; z[fast] .+= w .+ c.Hm * Mw              # x = x^ + M z~, z = H x + g + z~
        end
    end
    return tostored(c.vars[2], z)
end
