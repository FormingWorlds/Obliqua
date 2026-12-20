# Goal-oriented error estimate and node spacing of the face-node column (included in module Veitchii).
#
# The error of a solution on a grid G in the quantity k (the Love number of the forced degree) is estimated with the
# grid G2 that halves every cell of G (dual-weighted residual):
#   - the solution on G is prolonged to G2: node values are kept, the new node in the middle of a cell takes the
#     cell's own fourth-order midpoint value (the Hermite-Simpson stage value; for a fitted cell the slow coordinates'
#     stage value with the slaved fast part, as the heating does);
#   - its residual r in the equations of G2 is weighted by the adjoint μ of k on G2 (S2' μ = ∂k/∂y, one transposed
#     banded solve): k(G) - k(G2) = μ' r exactly (the problem is linear), and the part of μ' r that comes from the two
#     half cells of a cell of G is that cell's share of the error.
# The shares give the spacing: a cell whose share is η and whose cost is w is split into n cells, n chosen to make the
# error per unit cost equal everywhere (error of a fourth-order cell ∝ n^-4): n ∝ (η / w)^(1/5), scaled so that the
# predicted total meets the tolerance; n < 1 merges cells. The new nodes follow the resulting local cell size inside
# every piece; breakpoints and interfaces stay nodes.

# material of every node of the grid fg, one-sided at the breakpoints (each node belongs to one piece)
function node_materials(m, pieces, fg::FaceGrid)
    mat = Vector{MaterialAt}(undef, length(fg.r))
    for (i, x) in enumerate(fg.r)
        P = pieces[fg.piece[i]]
        inward = x == P.lo ? 1e-9 * (P.hi - P.lo) : x == P.hi ? -1e-9 * (P.hi - P.lo) : 0.0
        mat[i] = material_at(m, x, P; inward = inward)
    end
    return mat
end

# the face specification `fs` on another grid of the same pieces
with_grid(fs, fg::FaceGrid) = merge(fs, (grid = fg, mat = node_materials(fs.material, fs.pieces, fg)))

"""
    grid_from_nodes(pieces, xs) -> FaceGrid

Face grid with the node radii `xs[j]` (increasing, from `pieces[j].lo` to `.hi`) inside piece j; neighbouring pieces
share their breakpoint node or carry a link exactly as in `face_grid`.
"""
function grid_from_nodes(pieces::Vector{ColumnPiece}, xs::Vector{Vector{Float64}})
    r = Float64[]; pc = Int[]; link = Bool[]
    for (j, P) in enumerate(pieces)
        x = copy(xs[j]); x[1] = P.lo; x[end] = P.hi
        nc = length(x) - 1
        if j == 1
            append!(r, x); append!(pc, fill(j, nc + 1)); append!(link, fill(false, nc))
        elseif same_treatment(pieces[j-1], P)
            append!(r, x[2:end]); append!(pc, fill(j, nc)); append!(link, fill(false, nc))
        else
            push!(link, true)
            append!(r, x); append!(pc, fill(j, nc + 1)); append!(link, fill(false, nc))
        end
    end
    return FaceGrid(r, pc, [pieces[q].cls for q in pc], link)
end

"""
    halved_grid(fs) -> (FaceGrid, parent)

Every cell of `fs.grid` split at its middle; `parent[g]` is the gap of the original grid that gap g of the new grid
comes from (links map to links).
"""
function halved_grid(fs)
    fg = fs.grid; N = length(fg.r)
    r = Float64[fg.r[1]]; pc = Int[fg.piece[1]]; link = Bool[]; parent = Int[]
    for i in 1:N-1
        if fg.link[i]
            push!(r, fg.r[i+1]); push!(pc, fg.piece[i+1]); push!(link, true); push!(parent, i)
        else
            push!(r, 0.5 * (fg.r[i] + fg.r[i+1])); push!(pc, fg.piece[i+1]); push!(link, false); push!(parent, i)
            push!(r, fg.r[i+1]); push!(pc, fg.piece[i+1]); push!(link, false); push!(parent, i)
        end
    end
    return FaceGrid(r, pc, [fs.pieces[q].cls for q in pc], link), parent
end

"""
    banded_system(B1, Cu, Du, Cl, Dl, Bt) -> (AB, kl, ku, offs, n)

The block system of `henyey_solve!` as one banded matrix in LAPACK band storage (rows in block-row order: block row
i holds the lower rows of gap i-1 and the upper rows of gap i), with the node offsets `offs` (states of node i at
offs[i]+1 : offs[i+1]).
"""
function banded_system(B1, Cu, Du, Cl, Dl, Bt)
    N = length(Cu) + 1
    Ms = [size(Cu[1], 2); [size(Du[g], 2) for g in 1:N-1]]
    offs = cumsum([0; Ms]); n = offs[end]
    entries = Tuple{Int,Int,ComplexF64}[]                   # nonzeros (row, column, value) of the block system
    put!(r0, c0, X) = for b in 1:size(X, 2), a in 1:size(X, 1)
        iszero(X[a, b]) || push!(entries, (r0 + a, c0 + b, X[a, b]))
    end
    rowstart(i) = offs[i] + (i == 1 ? size(B1, 1) : size(Cl[i-1], 1))
    put!(offs[1], offs[1], B1)
    for g in 1:N-1
        put!(rowstart(g), offs[g], Cu[g]); put!(rowstart(g), offs[g+1], Du[g])
        put!(offs[g+1], offs[g], Cl[g]); put!(offs[g+1], offs[g+1], Dl[g])
    end
    put!(rowstart(N), offs[N], Bt)
    # band widths; band storage with kl extra rows for the fill-in of the LU
    kl = maximum(e[1] - e[2] for e in entries; init = 0); ku = maximum(e[2] - e[1] for e in entries; init = 0)
    AB = zeros(ComplexF64, 2kl + ku + 1, n)
    for (a, b, v) in entries
        AB[kl+ku+1+a-b, b] += v
    end
    return AB, kl, ku, offs, n, rowstart
end

"""
    face_error_estimate(fs, n=2; kwargs...) -> NamedTuple

Error of k on the grid of `fs` and each cell's share of it (header of this file). Keyword arguments go to
`slaved_gap_rows` (default rule :slaved) or `face_gap_rows`. Returns `k` (grid of fs), `k2` (halved grid),
`share` (complex share of k - k2 per gap of fs, zero for links), `total` (sum of the shares, equal to k - k2 to
rounding), `cost` (relative cost of each gap: `fitted_cost` for a fitted group cell, 1 for plain, slaved and
decoupled cells), `fs2`, the total heating on both grids (`P`, `P2`) and each cell's heating minus that of its two
halves (`hshare`, summing to P - P2).
"""
function face_error_estimate(fs, n::Int = 2; cell_rule::Symbol = :slaved, core_route::Symbol = :auto,
                             fitted_cost::Real = 25.0, chain = nothing, kwargs...)
    ch = chain === nothing ? Chain(n) : chain
    sol = face_solve(fs, n; cell_rule = cell_rule, core_route = core_route, chain = ch, kwargs...)
    fg2, parent = halved_grid(fs)
    fs2 = with_grid(fs, fg2)
    A2 = face_node_matrices(fs2, ch)
    N2 = length(fg2.r)
    # rows on the halved grid; slaved nodes carry their reduced state (embedding emb2)
    if cell_rule === :slaved
        Cu, Du, Cl, Dl, nfast2, cellinfo2, emb2, _ = slaved_gap_rows(fs2, A2, ch; kwargs...)
    else
        Cu, Du, Cl, Dl, nfast2, cellinfo2 = face_gap_rows(fs2, A2, ch; cell_rule = cell_rule, kwargs...)
        emb2 = fill(nothing, N2)
    end
    B1, _, Bt, bt = face_boundary_rows(fs2, ch; core_route = core_route)
    AB, kl, ku, offs, ntot, rowstart = banded_system(B1, Cu, Du, Cl, Dl, Bt)
    # right-hand side (surface rows) and the fine solution, from one banded factorisation
    rhs = zeros(ComplexF64, ntot); rhs[rowstart(N2)+1:rowstart(N2)+length(bt)] .= bt
    AB, ipiv = LAPACK.gbtrf!(kl, ku, ntot, AB)
    y2 = LAPACK.gbtrs!('N', kl, ku, ntot, AB, ipiv, copy(rhs))
    # goal: k = Sd[Φ] z_N[Φ slot] - 1
    slN = node_slots(fg2.types[N2]); jΦ = findfirst(==(SΦ), slN)
    gk = zeros(ComplexF64, ntot); gk[offs[N2]+jΦ] = fs.scales.Sd[5]
    μ = LAPACK.gbtrs!('T', kl, ku, ntot, AB, ipiv, gk)
    k2 = fs.scales.Sd[5] * y2[offs[N2]+jΦ] - 1
    # prolongation of the coarse node states to the halved grid
    fg = fs.grid; N = length(fg.r)
    zp = Vector{Vector{ComplexF64}}(undef, N2)
    j2 = 1; zp[1] = sol.z[1]
    sc = fs.scales; m = fs.material; ωs = fs.σ / sc.ω0
    for i in 1:N-1
        if fg.link[i]
            j2 += 1; zp[j2] = sol.z[i+1]
            continue
        end
        # midpoint: the cell's own fourth-order value
        ci = sol.cellinfo[i]
        zp[j2+1] = ci === nothing ? simpson_stage(fs, sol, i, ch) :
                   haskey(ci, :decoupled) ? decoupled_stage(sol, i, ci) :
                   haskey(ci, :slaved) ? slaved_stage(fs, sol, i, ci, ch) : fitted_stage(fs, sol, i, ci)
        zp[j2+2] = sol.z[i+1]
        j2 += 2
    end
    # reduced states at the slaved nodes of the halved grid (their slow slots)
    red(j) = emb2[j] === nothing ? zp[j] : zp[j][SlaveSpec(fg2.types[j], ch).slow]
    yp = reduce(vcat, [red(j) for j in 1:N2])
    # residual of the prolonged solution, per gap of the halved grid, weighted by the adjoint
    share = zeros(ComplexF64, N - 1)
    for g in 1:N2-1
        ra = rowstart(g); rb = offs[g+1]                    # upper rows in block row g, lower rows in g + 1
        za = view(yp, offs[g]+1:offs[g+1]); zb = view(yp, offs[g+1]+1:offs[g+2])
        ru = Cu[g] * za .+ Du[g] * zb; rl = Cl[g] * za .+ Dl[g] * zb
        share[parent[g]] += transpose(view(μ, ra+1:ra+length(ru))) * ru + transpose(view(μ, rb+1:rb+length(rl))) * rl
    end
    cost = [fg.link[i] ? 0.0 : (sol.nfast[i] > 0 ? Float64(fitted_cost) : 1.0) for i in 1:N-1]
    # heating: each cell of fs against its two halves on the halved grid with the halved-grid solution (discretisation
    # and quadrature together)
    z2 = [emb2[i] === nothing ? y2[offs[i]+1:offs[i+1]] : emb2[i] * y2[offs[i]+1:offs[i+1]] for i in 1:N2]
    ys2, ws2 = face_states(fs2, z2, ch)
    sol2 = (k = k2, y = ys2[1], w = ws2[1], ys = ys2, ws = ws2, z = z2, chain = ch, cellinfo = cellinfo2,
            nfast = nfast2, rule = cell_rule, ts = toroidal_states(fs2, z2, ch))
    H = face_heating(fs, sol, n); H2 = face_heating(fs2, sol2, n)
    cellP(Hx) = (Hx.shear .+ Hx.bulk .+ Hx.darcy .+ Hx.drag) .* (4π / 3) .* (Hx.r_cells[2:end] .^ 3 .- Hx.r_cells[1:end-1] .^ 3)
    Pc = cellP(H); Pc2 = cellP(H2)                          # heating per cell [W per |U_T|^2]
    _, cells = cell_faces(fg); _, cells2 = cell_faces(fg2)
    hshare = zeros(N - 1)
    for (c, i) in enumerate(cells)
        hshare[i] += Pc[c]
    end
    for (c, g) in enumerate(cells2)
        hshare[parent[g]] -= Pc2[c]
    end
    return (k = sol.k, k2 = k2, share = share, total = sum(share), cost = cost, fs2 = fs2, sol = sol,
            nfast2 = nfast2, P = H.P_total, P2 = H2.P_total, hshare = hshare, H = H)
end

# Hermite-Simpson stage value of the plain cell i (non-dimensional node states)
function simpson_stage(fs, sol, i::Int, ch::Chain)
    fg = fs.grid; sc = fs.scales
    P = fs.pieces[fg.piece[i+1]]
    P.cls === :inviscid && return inviscid_frame_stage(fs, sol, i, ch)
    ωs = fs.σ / sc.ω0; kw = (inertial_terms = fs.inertial_terms,)
    h = (fg.r[i+1] - fg.r[i]) / sc.R0
    Aa = node_matrix(fs.mat[i], fg.r[i], P.cls, ωs, ch, sc; kw...)
    Ab = node_matrix(fs.mat[i+1], fg.r[i+1], P.cls, ωs, ch, sc; kw...)
    za = sol.z[i]; zb = sol.z[i+1]
    return 0.5 .* (za .+ zb) .+ (h / 8) .* (Aa * za .- Ab * zb)
end

# midpoint value of the fitted cell i: stage value of the slow coordinates with the slaved fast part (the layers have
# decayed there), as in `fitted_cell_heating`
function fitted_stage(fs, sol, i::Int, inf)
    d = inf.d; h = inf.h; M = length(d)
    ỹa = sol.z[i] ./ d; ỹb = sol.z[i+1] ./ d
    Pa, Pm, Pb = inf.Pa, inf.Pm, inf.Pb
    σa = Pa.Ls * ỹa; σb = Pb.Ls * ỹb
    σm = 0.5 .* (σa .+ σb) .+ (h / 8) .* (Pa.B * σa .- Pb.B * σb)
    v = zeros(ComplexF64, M); v[inf.kept] .= σm
    s = Pm.S.Π * v
    return d .* (s .+ fast_apply(Pm.S, Pm.Πp * s))
end

"""
    with_nodes(fs, radii; merge_tol=1.0) -> face specification

The face specification `fs` on a grid built from the node radii `radii` (any order; from a grid of another frequency
or interior, whose pieces may differ): inside every piece of fs the radii strictly inside it, with its breakpoints
added; radii within `merge_tol` [m] of a breakpoint or of each other are dropped. Pieces left without an inner radius
are one cell.
"""
function with_nodes(fs, radii::AbstractVector{<:Real}; merge_tol::Real = 1.0)
    rs = sort(unique(Float64.(radii)))
    xs = Vector{Vector{Float64}}(undef, length(fs.pieces))
    for (j, P) in enumerate(fs.pieces)
        x = [P.lo]
        for v in rs
            (P.lo + merge_tol < v < P.hi - merge_tol && v > x[end] + merge_tol) && push!(x, v)
        end
        push!(x, P.hi)
        xs[j] = x
    end
    return with_grid(fs, grid_from_nodes(fs.pieces, xs))
end

"""
    target_sizes(est; tol, p=4, hmin=10.0, hmax=Inf, goal=(:imk, :heat)) -> Vector{NTuple{3,Float64}}

Cell sizes asked for by the error shares of `face_error_estimate`, as intervals (lo, hi, h) [m] of the grid of the
estimate: cell c (share η_c of a goal relative to that goal, Im k and the total heating by default, `:k` for |k|;
cost w_c) is replaced by n_c cells of equal size, n_c = (Λ η_c / w_c)^(1/(p+1)), with Λ such that the predicted error
Σ η_c n_c^-p equals `tol` (equal error per unit cost, cells of order p); each goal meets `tol` on its own and a cell
takes the smallest size of the goals, bounded by `hmin` and `hmax`. Goal `:layers` (needs the interior layer edges
`edges`, which should be nodes) holds the heating of every interior layer to `layer_tol` of its own value (of
`layer_floor` times the total for weaker layers), the cells of a layer sharing that tolerance.
"""
function target_sizes(est; tol::Real, p::Real = 4, hmin::Real = 10.0, hmax::Real = Inf, goal = (:imk, :heat),
                      edges = nothing, layer_floor::Real = 1e-3, layer_tol::Real = tol)
    goals = goal isa Symbol ? (goal,) : Tuple(goal)
    foreach(g -> check_option("target_sizes", "goal", g, (:k, :imk, :heat, :layers)), goals)
    check_arg(!(:layers in goals && edges === nothing), "target_sizes: the :layers goal needs `edges`")
    fg = est.sol.r
    link = [est.cost[i] == 0 for i in eachindex(est.cost)]
    cells = [i for i in eachindex(est.cost) if !link[i]]
    h = Dict(i => Float64(hmax) for i in cells)
    # equal error per unit cost over the cells `sub` with error shares η (relative to the goal) and target t
    function apply!(sub, η, t)
        isempty(sub) && return
        w = [max(est.cost[i], 1e-3) for i in sub]
        e = [max(η[i], 1e-300) for i in sub]
        # Λ such that the predicted error Σ η_c n_c^-p equals t
        Σ = sum(e[c]^(1 / (p + 1)) * w[c]^(p / (p + 1)) for c in eachindex(sub))
        Λ = (Σ / t)^((p + 1) / p)
        for (c, i) in enumerate(sub)
            nc = (Λ * e[c] / w[c])^(1 / (p + 1))
            h[i] = min(h[i], clamp((fg[i+1] - fg[i]) / nc, hmin, hmax))
        end
    end
    for gl in goals
        if gl === :layers
            # every interior layer to `layer_tol` of its own heating (layers below `layer_floor` of the total: of
            # layer_floor times the total), the cells of a layer sharing its tolerance
            mids = [0.5 * (fg[i] + fg[i+1]) for i in eachindex(est.cost)]
            lay = [searchsortedlast(edges, x) for x in mids]
            Pl = layer_heating(est.H, edges)
            for l in 1:length(edges)-1
                sub = [i for i in cells if lay[i] == l]
                ref = max(abs(Pl[l]), layer_floor * abs(est.P))
                apply!(sub, abs.(est.hshare) ./ ref, layer_tol)
            end
            continue
        end
        # share of the error relative to the goal: |k|, Im k (Im of the complex shares, which add), total heating
        η = gl === :k ? abs.(est.share) ./ abs(est.k) : gl === :imk ? abs.(imag.(est.share)) ./ abs(imag(est.k)) :
            abs.(est.hshare) ./ abs(est.P)
        apply!(cells, η, tol)
    end
    return [(fg[i], fg[i+1], h[i]) for i in cells]
end

"""
    nodes_from_sizes(lo, hi, sizes; min_cells=1) -> Vector{Float64}

Node radii between `lo` and `hi` (both included) whose cell sizes follow the smallest of the size intervals `sizes`
(vectors of (lo, hi, h); outside every interval no constraint but hi - lo): the count is the integral of 1/h, rounded up
(at least `min_cells`), and the nodes sit at equal steps of that integral.
"""
function nodes_from_sizes(lo::Real, hi::Real, sizes::AbstractVector; min_cells::Int = 1)
    # breakpoints of the size function inside [lo, hi]
    bs = Float64[lo, hi]
    for S in sizes, (a, b, _) in S
        lo < a < hi && push!(bs, a); lo < b < hi && push!(bs, b)
    end
    bs = sort(unique(bs))
    # smallest size asked for at x by any frequency
    hof(x) = minimum((minimum((h for (a, b, h) in S if a <= x <= b); init = Inf) for S in sizes); init = Inf)
    dens = [1 / min(hof(0.5 * (bs[q] + bs[q+1])), hi - lo) for q in 1:length(bs)-1]
    # cumulative node count (integral of 1/h); nodes at equal steps of it
    cum = vcat(0.0, cumsum([dens[q] * (bs[q+1] - bs[q]) for q in eachindex(dens)]))
    nc = max(min_cells, Int(ceil(cum[end] - 1e-9)))
    x = Float64[]
    for t in range(0, cum[end], length = nc + 1)
        q = clamp(searchsortedlast(cum, t), 1, length(dens))
        push!(x, bs[q] + (t - cum[q]) / dens[q])
    end
    x[1] = lo; x[end] = hi
    return x
end

"""
    adapt_nodes(make_fs, ωs; tol=1e-3, passes=3, start=nothing, kwargs...) -> (radii, estimates)

Node radii for a band of forcing frequencies: `make_fs(ω)` builds the face specification at ω (its own pieces and a
starting grid), `start` optionally gives starting radii. Each pass estimates the error at every ω on the current radii
(`with_nodes`, `face_error_estimate`) and builds new radii from the smallest sizes of all of them (`target_sizes`,
`nodes_from_sizes` over the pieces of the first frequency, whose breakpoints the other frequencies add again).
`keep` are radii that every grid contains (e.g. the edges of the interior layers, so that no cell straddles one and the
heating of a layer is the sum of its cells). Keyword arguments go to `target_sizes` (`goal`, `p`, `hmin`, `hmax`) and
to `face_error_estimate`.
"""
function adapt_nodes(make_fs, ωs; tol::Real = 1e-3, passes::Int = 3, start = nothing, p::Real = 4,
                     hmin::Real = 10.0, hmax::Real = Inf, goal = (:imk, :heat), min_cells::Int = 1,
                     keep::AbstractVector{<:Real} = Float64[], edges = nothing, layer_floor::Real = 1e-3,
                     layer_tol::Real = tol, kwargs...)
    fss = [make_fs(ω) for ω in ωs]
    radii = vcat(start === nothing ? copy(fss[1].grid.r) : collect(Float64, start), keep)
    ests = nothing
    for _ in 1:passes
        ests = [face_error_estimate(with_nodes(fs, radii); kwargs...) for fs in fss]
        sizes = [target_sizes(e; tol = tol, p = p, hmin = hmin, hmax = hmax, goal = goal, edges = edges,
                              layer_floor = layer_floor, layer_tol = layer_tol) for e in ests]
        rC = minimum(P.lo for P in fss[1].pieces); R = maximum(P.hi for P in fss[1].pieces)
        # one size function over the whole column, nodes placed between the kept radii (no slivers next to them);
        # every frequency adds its own breakpoints in with_nodes
        cuts = sort(unique(vcat(rC, filter(x -> rC < x < R, Float64.(keep)), R)))
        radii = reduce(vcat, [nodes_from_sizes(cuts[q], cuts[q+1], sizes; min_cells = min_cells) for q in 1:length(cuts)-1])
    end
    return radii, ests
end
