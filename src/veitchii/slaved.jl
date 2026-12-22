# Slaved runs: the fast pair of every degree eliminated inside a run of mush or fluid nodes (included in module
# Veitchii).
#
# In a mush the pair (P, W) of each spheroidal degree carries the compaction modes (1/|lambda| from mm to 100 m on the
# benchmark states); in a fluid the pairs (V, Y) of each spheroidal and (W, T) of each toroidal degree carry the
# viscous shear (drag) layers (tens to hundreds of metres). Both are far faster than the slow spectrum, and away from
# the faces of a run they follow the slow states x:
#
#     z = H x,   H' + H (A11 + A12 H) = A21 + A22 H          (A11, A12, A21, A22: blocks of A on slow and fast slots)
#     H0 = -A22 \ A21,   H_{k+1} = A22 \ (H_k' + H_k A11 + H_k A12 H_k - A21)   (each step gains |lambda| / |slow|)
#
# Inside a run the nodes carry the slow states only and the cells are Hermite-Simpson cells of x' = (A11 + A12 H) x.
# The boundary layers sit at the ends of a run (faces, core, surface): the end cell writes its full node in the
# decoupled coordinates z~ = z - H x, x^ = x - M z~ (`decoupled_cell`), so that only the layer's own fast block needs a
# Schur form.

using SparseArrays: sparse, SparseMatrixCSC

# embedding of a reduced state x into the full state: y[slow] = x, y[fast] = H x
function embedding(H::AbstractMatrix, slow::Vector{Int}, fast::Vector{Int}; work = nothing)
    E = wzeros(work, length(slow) + length(fast), length(slow))
    for (j, s) in enumerate(slow)
        E[s, j] = 1
    end
    E[fast, :] .= H
    return E
end

# derivative at x2 of the quadratic through (x1, f1), (x2, f2), (x3, f3); `d3!` writes it into D
function d3(f1, f2, f3, x1, x2, x3)
    h1 = x2 - x1; h2 = x3 - x2
    return (-h2 / (h1 * (h1 + h2))) .* f1 .+ ((h2 - h1) / (h1 * h2)) .* f2 .+ (h1 / (h2 * (h1 + h2))) .* f3
end
function d3!(D, f1, f2, f3, x1, x2, x3)
    h1 = x2 - x1; h2 = x3 - x2
    D .= (-h2 / (h1 * (h1 + h2))) .* f1 .+ ((h2 - h1) / (h1 * h2)) .* f2 .+ (h1 / (h2 * (h1 + h2))) .* f3
    return D
end

"""
    SlaveSpec(cls, ch)

Slots of a node of class `cls` in the chain `ch` that are slaved (`fast`) and kept (`slow`), and the positions in the
reduced state of its upper half for the recursion (`up`):
- mush: fast = P and W of every spheroidal degree (the compaction pairs, 2 x 2 blocks uncoupled between degrees);
- fluid: fast = V and Y of every spheroidal degree and W and T of every toroidal degree (the viscous shear pairs,
  coupled between degrees by the Coriolis force); slow = U, Phi, X, Psi.
"""
struct SlaveSpec
    cls::Symbol
    slow::Vector{Int}
    fast::Vector{Int}
    up::Vector{Int}
end
function SlaveSpec(cls::Symbol, ch::Chain)
    check_option("SlaveSpec", "class", cls, (:mush, :fluid))
    lay = block_layout(cls, ch)
    if cls === :mush
        fast = sort(reduce(vcat, [[o + SP, o + SR] for o in lay.offs]))
    else
        sl = node_slots(:fluid); jV = findfirst(==(SV), sl); jY = findfirst(==(SY), sl)
        fast = sort(vcat(reduce(vcat, [[o + jV, o + jY] for o in lay.offs]),
                         reduce(vcat, [[o + 1, o + 2] for o in lay.toffs]; init = Int[])))
    end
    slow = setdiff(1:lay.M, fast)
    upset = Set(lay.upper)
    up = [j for (j, q) in enumerate(slow) if q in upset]
    return SlaveSpec(cls, slow, fast, up)
end

"""
    GPoint(A, ss; work=nothing)

The parts of a node matrix A that the slaving needs at one point, for any fast block: A (by reference), A11 in sparse
form, A12, A21, A22 and its LU factors, and H0 = -A22 \\ A21; the dense parts from the workspace `work`.
"""
struct GPoint{T<:AbstractMatrix,F}
    A::T
    A11s::SparseMatrixCSC{ComplexF64,Int}
    A12::Matrix{ComplexF64}
    A21::Matrix{ComplexF64}
    A22::Matrix{ComplexF64}
    F22::F
    H0::Matrix{ComplexF64}
end
function GPoint(A::AbstractMatrix, ss::SlaveSpec; work = nothing)
    nf = length(ss.fast); ns = length(ss.slow)
    A22 = copyto!(wmat(work, nf, nf), view(A, ss.fast, ss.fast)); F22 = lu!(copyto!(wmat(work, nf, nf), A22))
    A21 = copyto!(wmat(work, nf, ns), view(A, ss.fast, ss.slow))
    A12 = copyto!(wmat(work, ns, nf), view(A, ss.slow, ss.fast))
    H0 = ldiv!(F22, copyto!(wmat(work, nf, ns), A21)); H0 .= .-H0
    return GPoint(A, sparse(view(A, ss.slow, ss.slow)), A12, A21, A22, F22, H0)
end
# one fixed-point step H <- A22 \ (Hp + H A11 + H A12 H - A21), with Hp the derivative of the current H; the result in
# `out` (not H) and H A12 in `scratch` when given
function gstep(p::GPoint, H::AbstractMatrix, Hp::AbstractMatrix; out = nothing, scratch = nothing)
    R = out === nothing ? H * p.A11s : mul!(out, H, p.A11s)
    HA12 = scratch === nothing ? H * p.A12 : mul!(scratch, H, p.A12)
    mul!(R, HA12, H, 1, 1)
    R .+= Hp .- p.A21
    return ldiv!(p.F22, R)
end
# reduced matrix A11 + A12 H, written into B
function greduced!(B::AbstractMatrix, p::GPoint, ss::SlaveSpec, H::AbstractMatrix)
    copyto!(B, view(p.A, ss.slow, ss.slow))
    mul!(B, p.A12, H, 1, 1)
    return B
end
greduced(p::GPoint, ss::SlaveSpec, H::AbstractMatrix) =
    greduced!(Matrix{ComplexF64}(undef, length(ss.slow), length(ss.slow)), p, ss, H)
# slowest decay rate |Re lambda| of the fast block
gdecay(p::GPoint) = minimum(x -> abs(real(x)), eigvals(p.A22))

"""
    class_runs(fs, cls) -> Vector{UnitRange{Int}}

Runs of consecutive nodes of class `cls` not separated by a link, as node index ranges.
"""
function class_runs(fs, cls::Symbol)
    fg = fs.grid; N = length(fg.r)
    runs = UnitRange{Int}[]
    i = 1
    while i <= N
        if fg.types[i] !== cls
            i += 1
            continue
        end
        j = i
        while j < N && !fg.link[j] && fg.types[j+1] === cls
            j += 1
        end
        push!(runs, i:j)
        i = j + 1
    end
    return runs
end

# derivatives at the nodes and the midpoint of a cell of non-dimensional size h from the values at a, m, b (quadratic);
# `cell_derivs!` writes them into D = (Da, Dm, Db)
cell_derivs(Fa, Fm, Fb, h) = ((-3 .* Fa .+ 4 .* Fm .- Fb) ./ h, (Fb .- Fa) ./ h, (Fa .- 4 .* Fm .+ 3 .* Fb) ./ h)
function cell_derivs!(D, Fa, Fm, Fb, h)
    D[1] .= (-3 .* Fa .+ 4 .* Fm .- Fb) ./ h; D[2] .= (Fb .- Fa) ./ h; D[3] .= (Fa .- 4 .* Fm .+ 3 .* Fb) ./ h
    return D
end

"""
    end_layer(L, A12, B, H, M0, Mp, ss, side, h; end_decay) -> NamedTuple or nothing

Decoupled coordinates at the full node on `side` (:a or :b) of a cell: fibre map M from one step with the derivative
of M0 = A12 L^-1, the invariant subspace Q1 (balanced, z~ = D Q1 w, w' = T11 w) of the layer decaying into the cell
from that node (Re < 0 at a, Re > 0 at b), the map P of the node state to x^ and the layer rows Fr (Q2' D^-1 z~ = 0:
no layer arriving from the other end). Nothing when the layer does not decay by exp(-end_decay) across the cell.
"""
function end_layer(L, A12, B, H, M0, Mp, ss::SlaveSpec, side::Symbol, h::Real; end_decay::Real = 15.0)
    Mr = length(ss.slow); Fn = length(ss.fast); K = Fn ÷ 2; M = Mr + Fn
    Mf = (A12 .+ B * M0 .- Mp) / L                          # one fixed-point step of M at the node
    # ordered Schur form of the balanced fast matrix D^-1 L D (a fluid's has entries of order 1/mu next to entries of
    # order one; without the balancing its Schur form misplaces the eigenvalues)
    Lbal = Matrix{ComplexF64}(L)
    _, _, D = LAPACK.gebal!('S', Lbal)
    S = schur(Lbal)
    sel = side === :a ? real.(S.values) .< 0 : real.(S.values) .> 0
    count(sel) == K || return nothing
    S = ordschur(S, sel)
    Q1 = S.Z[:, 1:K]; Q2 = S.Z[:, K+1:end]; T11 = S.T[1:K, 1:K]
    minimum(x -> abs(real(x)), diag(T11)) * h >= end_decay || return nothing
    # x^ = P y and z~ = Z y of the node state y
    P = zeros(ComplexF64, Mr, M); Z = zeros(ComplexF64, Fn, M)
    P[:, ss.slow] .= Matrix{ComplexF64}(I, Mr, Mr) .+ Mf * H; P[:, ss.fast] .= -Mf
    Z[:, ss.slow] .= -H; Z[:, ss.fast] .= Matrix{ComplexF64}(I, Fn, Fn)
    return (H = Matrix{ComplexF64}(H), M = Mf, Q1 = Q1, T11 = T11, D = D, P = P, Fr = Q2' * (Z ./ D))
end

"""
    decoupled_cell(cd, pa, pm, pb, ss, h, P1, P2; full_a, full_b, end_decay) -> (Cu, Du, Cl, Dl, EndCell) or nothing

Cell between a full node and a slaved one: the full node is at a (`full_a`) or at b (`full_b`). A full
node is written in the decoupled coordinates of the singularly perturbed system,

    z~ = z - H x  (fast, z~' = (A22 - H A12) z~),     x^ = x - M z~  (slow, x^' = B x^ exactly),

with the slaving map H of the cell (`cd`, as for the slaved cells) and the fibre map M (`end_layer`). The rows are
Hermite-Simpson on x^ between the nodes (x^ = x at a slaved node) and, at each full node, zero amplitude of the layer
that would arrive from the other end (`end_layer`). Each layer must decay by exp(-end_decay) across the cell, so that
it has died out at the other node. The `EndCell` holds what the heating and the midpoint value need.
"""
function decoupled_cell(cd, pa::GPoint, pm::GPoint, pb::GPoint, ss::SlaveSpec, h::Real, P1::AbstractMatrix,
                        P2::AbstractMatrix; full_a::Bool, full_b::Bool, end_decay::Real = 15.0)
    Mr = length(ss.slow); Fn = length(ss.fast); K = Fn ÷ 2; M = Mr + Fn
    # fast matrix on the slow manifold, L = A22 - H A12, and M0 = A12 L^-1 at a, m, b
    La = pa.A22 .- cd.Ha * pa.A12; Lm = pm.A22 .- cd.Hm * pm.A12; Lb = pb.A22 .- cd.Hb * pb.A12
    M0a = pa.A12 / La; M0m = pm.A12 / Lm; M0b = pb.A12 / Lb
    Mpa, _, Mpb = cell_derivs(M0a, M0m, M0b, h)
    ea = full_a ? end_layer(La, pa.A12, cd.Ba, cd.Ha, M0a, Mpa, ss, :a, h; end_decay = end_decay) : nothing
    (full_a && ea === nothing) && return nothing
    eb = full_b ? end_layer(Lb, pb.A12, cd.Bb, cd.Hb, M0b, Mpb, ss, :b, h; end_decay = end_decay) : nothing
    (full_b && eb === nothing) && return nothing
    # Hermite-Simpson on x^ between the nodes: Mr rows, split into the upper (`ss.up`) and lower halves
    cu, du, cl, dl = simpson_rows(cd.Ba, cd.Bm, cd.Bb, h, ss.up, P1, P2)
    # column counts: a full node carries all M slots, a slaved one only its Mr slow slots
    na = full_a ? M : Mr; nb = full_b ? M : Mr
    # at a full node the Simpson rows act on x^ = P y, so they are mapped onto the full state
    on_a(X) = full_a ? X * ea.P : X
    on_b(X) = full_b ? X * eb.P : X
    # a full node at a adds its Fn - K layer rows (no layer arriving from b) to the upper block row, with zero
    # coefficients on node b; a full node at b does the same in the lower block row. This keeps each block row square:
    # upper rows of a = half of a's state, lower rows of b = half of b's state.
    Cu = full_a ? vcat(on_a(cu), ea.Fr) : on_a(cu)
    Du = full_a ? vcat(on_b(du), zeros(ComplexF64, Fn - K, nb)) : on_b(du)
    Cl = full_b ? vcat(on_a(cl), zeros(ComplexF64, Fn - K, na)) : on_a(cl)
    Dl = full_b ? vcat(on_b(dl), eb.Fr) : on_b(dl)
    info = EndCell(ss.cls, Float64(h), ss.slow, ss.fast, cd.Ha, cd.Hm, cd.Hb, cd.Ba, cd.Bm, cd.Bb, ea, eb)
    return Cu, Du, Cl, Dl, info
end

# fitted group cells, the tests' reference rule: the methods are added by test/veitchii_fitted.jl
function fitted_piece_rows! end
function fitted_scratch end

"""
    slaved_gap_rows(fs, A, ch; slave_classes=(:mush,), slave_tol=0.3, slave_order=2, end_decay=15.0,
                    slave_tol1=1e-6, tau=Inf, gap=4, sep=1e3, fit_track=true)
        -> (Cu, Du, Cl, Dl, nfast, cellinfo, emb, diag)

Gap rows of the face-node column with slaved runs of the classes `slave_classes` (`SlaveSpec`: the compaction pairs
of a mush, the viscous shear pairs of a fluid). A node strictly inside a run is slaved when the first correction of
its slaving map is small, |H1 - H0| <= `slave_tol` |H0| (Inf norms). Cells between two slaved nodes are
Hermite-Simpson cells of the reduced matrix, with two steps (`slave_order`) of the slaving map whose derivative is that
of the previous iterate inside the cell (one step where the first correction of both nodes is below `slave_tol1`, since
the second would change H by about the square of that). The cell between a slaved node and a full one is a decoupled
cell (`decoupled_cell`), whose layer must decay by exp(-`end_decay`) across it, else its slaved node is released. All
other cells are Hermite-Simpson cells. With a finite `tau` (the tests' reference rule, test/veitchii_fitted.jl), a mush
cell between two full nodes is instead a fitted group cell where its fast pressure layers allow one
(`fitted_piece_rows!` with `tau`, `gap`, `sep`, `fit_track`; runs of such cells share their node data). `nfast[i]` is
the number of fast modes of a fitted cell (0 otherwise), `emb[i]` the embedding of a slaved node (or nothing); `diag`
holds the slaving data per node.

The ratio grows as 1/σ in chains of many degrees (a slow mode of the reduced matrix of size about √L / σ): the default
`slave_tol` 0.3 keeps the runs slaved, and the heating closed, down to about 1e-8 rad/s at n_max 20 (1e-2 released
them at 1e-7 rad/s). Below about 3e-9 rad/s the ratio exceeds 0.3, and the released mush cells are Hermite-Simpson
cells whose heating does not close.

Fluid runs (`slave_classes = (:mush, :fluid)`) are optional: they make the fluid heating converge at 1e-6 to 1e-4 rad/s
in rotating chains (closure of the thick ocean 1.2e-3 -> 1.3e-5 at 1e-6 rad/s, n_max 20), but cost more than they save
(the fast block of a fluid node is nearly as large as its reduced state; thick ocean 1.15 -> 1.86 s) and the thin
ocean at 1e-7 rad/s lost its heating closure (0.12) with them.
"""
function slaved_gap_rows(fs, A::Vector, ch::Chain; slave_classes = (:mush,), slave_tol::Real = 0.3,
                         slave_order::Int = 2, end_decay::Real = 15.0,
                         slave_tol1::Real = 1e-6, tau::Real = Inf, gap::Real = 4.0, sep::Real = 1e3,
                         fit_track::Bool = true, timer = nothing, work = nothing)
    check_arg(all(in((:mush, :fluid)), slave_classes), "slaved_gap_rows: slave_classes may hold :mush and :fluid")
    fg = fs.grid; sc = fs.scales; m = fs.material
    t = fg.types; N = length(fg.r)
    ωs = fs.σ / sc.ω0
    kw = (inertial_terms = fs.inertial_terms,)
    x = fg.r ./ sc.R0
    specs = Dict(c => SlaveSpec(c, ch) for c in slave_classes)
    # scratch per class: derivatives (D), two sets of intermediate iterates (T, U), H A12 (HA)
    scr = Dict(c => (D = Tuple(wmat(work, length(s.fast), length(s.slow)) for _ in 1:3),
                     T = Tuple(wmat(work, length(s.fast), length(s.slow)) for _ in 1:3),
                     U = Tuple(wmat(work, length(s.fast), length(s.slow)) for _ in 1:3),
                     HA = wmat(work, length(s.fast), length(s.fast))) for (c, s) in specs)
    t0 = time_ns()

    # ---- 0. slaving data at every node of a slaved class: the point, H0, and inside a run the first correction
    # (derivative of H0 through the neighbouring nodes) for the decision and the embedding
    pts = Vector{Any}(nothing, N); Hn = Vector{Any}(nothing, N)
    for i in 1:N
        haskey(specs, t[i]) && (pts[i] = GPoint(A[i], specs[t[i]]; work = work))
    end
    # ---- 1. which nodes are slaved
    # slave an inner node when its first correction is small; the first and last node of a run stay full (the boundary
    # layers of the run sit there)
    slaved = falses(N); ratio = fill(NaN, N)
    for c in slave_classes, run in class_runs(fs, c), i in first(run)+1:last(run)-1
        p = pts[i]; sb = scr[c]
        Hp = d3!(sb.D[1], pts[i-1].H0, p.H0, pts[i+1].H0, x[i-1], x[i], x[i+1])
        H = gstep(p, p.H0, Hp; out = wmat(work, size(p.H0)...), scratch = sb.HA)
        Hn[i] = H
        sb.D[2] .= H .- p.H0
        ratio[i] = opnorm(sb.D[2], Inf) / opnorm(p.H0, Inf)
        slaved[i] = ratio[i] <= slave_tol
    end
    # an end cell (one slaved node) needs every layer to decay by exp(-end_decay) across it: release the slaved node of
    # an end cell that fails this, until none does
    lre = Dict{Int,Float64}()
    decay(i) = get!(() -> gdecay(pts[i]), lre, i)
    decays(i) = min(decay(i), decay(i + 1)) * (x[i+1] - x[i]) >= end_decay
    endcell(i) = !fg.link[i] && (slaved[i] ⊻ slaved[i+1])
    function release_short!()
        changed = true
        while changed
            changed = false
            for i in 1:N-1
                (endcell(i) && !decays(i)) || continue
                slaved[slaved[i+1] ? i + 1 : i] = false
                changed = true
            end
        end
    end
    release_short!()
    tick!(timer, :slaving, t0); t0 = time_ns()

    # ---- outputs and scratch
    # Cu[i], Du[i]: rows of gap i in block row i (on nodes i, i+1); Cl[i], Dl[i]: rows in block row i+1
    Cu = Vector{Matrix{ComplexF64}}(undef, N - 1); Du = similar(Cu); Cl = similar(Cu); Dl = similar(Cu)
    nfast = zeros(Int, N - 1)                         # fast modes of a fitted cell, 0 otherwise
    cellinfo = Vector{GapCell}(undef, N - 1)          # per gap: its kind, with the data of its heating and midpoint
    emb = Vector{Any}(nothing, N)                     # per slaved node: full state = emb * reduced state
    Mmax = maximum(size(a, 1) for a in A)
    Xm = wzeros(work, Mmax, Mmax); P1 = wmat(work, Mmax, Mmax); P2 = wmat(work, Mmax, Mmax)

    inner(j) = 1 < j < N && fg.piece[j-1] == fg.piece[j] == fg.piece[j+1] && !fg.link[j-1] && !fg.link[j] &&
               Hn[j] !== nothing && ratio[j] <= slave_tol1
    # slaving data at the nodes and the midpoint of cell i -> i+1: `slave_order` steps from H0, each with the derivative
    # of the previous iterate inside the cell (quadratic through a, m, b), so that the terms in the derivatives of the
    # corrections are kept (H' jumps at the knots of the profile)
    function cell_slaving(i)
        P = fs.pieces[fg.piece[i+1]]; ss = specs[P.cls]; sb = scr[P.cls]
        rm = 0.5 * (fg.r[i] + fg.r[i+1]); h = x[i+1] - x[i]
        Mf = size(A[i], 1); Mr = length(ss.slow); Fn = length(ss.fast)
        Am = node_matrix!(view(Xm, 1:Mf, 1:Mf), material_at(m, rm, P), rm, P.cls, ωs, ch, sc; kw...)
        pa, pm, pb = pts[i], GPoint(Am, ss; work = work), pts[i+1]
        if inner(i) && inner(i + 1)
            # both nodes inside the piece with a negligible second correction: their maps from the node pass
            # (derivative through the neighbouring nodes, the profile being smooth there), one step at the midpoint
            Ha, Hb = Hn[i], Hn[i+1]
            sb.D[2] .= (pb.H0 .- pa.H0) ./ h
            Hm = gstep(pm, pm.H0, sb.D[2]; out = wmat(work, Fn, Mr), scratch = sb.HA)
        else
            Ha, Hm, Hb = pa.H0, pm.H0, pb.H0
            # a second step only where the first correction is not negligible (its own error is of the order of its
            # square)
            rc = max(ratio[i], ratio[i+1])
            nsteps = isfinite(rc) && rc <= slave_tol1 ? 1 : slave_order
            for s in 1:nsteps
                cell_derivs!(sb.D, Ha, Hm, Hb, h)
                # intermediate iterates in the scratch sets in turn, the last one kept in the workspace
                o = s == nsteps ? Tuple(wmat(work, Fn, Mr) for _ in 1:3) : isodd(s) ? sb.T : sb.U
                Ha, Hm, Hb = gstep(pa, Ha, sb.D[1]; out = o[1], scratch = sb.HA),
                             gstep(pm, Hm, sb.D[2]; out = o[2], scratch = sb.HA),
                             gstep(pb, Hb, sb.D[3]; out = o[3], scratch = sb.HA)
            end
        end
        B(p, H) = greduced!(wmat(work, Mr, Mr), p, ss, H)
        return (Ha = Ha, Ba = B(pa, Ha), Hm = Hm, Bm = B(pm, Hm), Hb = Hb, Bb = B(pb, Hb), h = h, pm = pm, ss = ss)
    end

    # ---- 2. end cells (one slaved and one full node)
    # decoupled cell i -> i+1 with a full node at a and/or b; nothing when it cannot be written
    function dec_cell(i)
        cd = cell_slaving(i)
        ss = cd.ss; Mr = length(ss.slow)
        return decoupled_cell(cd, pts[i], cd.pm, pts[i+1], ss, cd.h, view(P1, 1:Mr, 1:Mr), view(P2, 1:Mr, 1:Mr);
                              full_a = !slaved[i], full_b = !slaved[i+1], end_decay = end_decay)
    end
    # end cells; a failure releases its slaved node and the end cells next to that node are redone
    ends = Dict{Int,Any}()
    while true
        failed = 0
        for i in 1:N-1
            (endcell(i) && !haskey(ends, i)) || continue
            r = dec_cell(i)
            if r === nothing
                failed = slaved[i+1] ? i + 1 : i
                break
            end
            ends[i] = r
        end
        failed == 0 && break
        slaved[failed] = false
        delete!(ends, failed - 1); delete!(ends, failed)
        release_short!()
        filter!(kv -> endcell(kv.first), ends)
    end
    # embeddings of the slaved nodes from the node pass
    for i in 1:N
        slaved[i] && (emb[i] = embedding(Hn[i], specs[t[i]].slow, specs[t[i]].fast; work = work))
    end
    # a slaved node next to an end cell takes the cell's map there (the one its rows were written with). A node between
    # two end cells has two such maps, equal to the cells' truncation error; in gap order the cell above it wins. Only
    # the reported node state uses emb: the heating of each cell embeds the reduced states with the cell's own maps.
    for i in sort!(collect(keys(ends)))
        r = ends[i]
        s = slaved[i+1] ? i + 1 : i
        emb[s] = embedding(s == i ? r[5].Ha : r[5].Hb, r[5].slow, r[5].fast; work = work)
    end
    tick!(timer, :end_cells, t0); t0 = time_ns()

    # ---- 3. with a finite tau, mush cells between two full nodes: fitted group cells, one call per run of such cells
    # within a piece (the runs share node splits and the frame), Hermite-Simpson where no fast set qualifies
    fitted = isfinite(tau)
    fitted && check_arg(!isempty(methods(fitted_scratch)),
                        "slaved_gap_rows: a finite tau needs the fitted cells of the tests (test/veitchii_fitted.jl)")
    fullmush(i) = fitted && !fg.link[i] && fs.pieces[fg.piece[i+1]].cls === :mush && !slaved[i] && !slaved[i+1] &&
                  !haskey(ends, i)
    rows = (Cu, Du, Cl, Dl, nfast, cellinfo)
    fscratch = fitted ? fitted_scratch(Mmax, P1, P2) : nothing
    i = 1
    while fitted && i <= N - 1
        if !fullmush(i)
            i += 1
            continue
        end
        j = i
        while j < N - 1 && fullmush(j + 1) && fg.piece[j+2] == fg.piece[i+1]
            j += 1
        end
        fitted_piece_rows!(rows, fs, A, ch, i:j, fs.pieces[fg.piece[i+1]]; scratch = fscratch, tau = tau, gap = gap,
                           sep = sep, fit_track = fit_track)
        i = j + 1
    end
    tick!(timer, :fitted_cells, t0); t0 = time_ns()

    # ---- 4. remaining gaps: links, decoupled end cells, slaved cells (Hermite-Simpson on the reduced state) and plain
    # Hermite-Simpson cells
    for i in 1:N-1
        fullmush(i) && continue                                   # filled above
        if fg.link[i]
            pores = link_pores(fs.pieces[fg.piece[i]], fs.pieces[fg.piece[i+1]], fs.pores)
            Cu[i], Du[i], Cl[i], Dl[i] = link_rows(t[i], t[i+1], ch; slip = fs.slip, pores = pores)
            cellinfo[i] = LinkCell()
            continue
        end
        h = x[i+1] - x[i]
        P = fs.pieces[fg.piece[i+1]]
        if haskey(ends, i)
            Cu[i], Du[i], Cl[i], Dl[i], cellinfo[i] = ends[i]
        elseif P.cls === :gas
            Cu[i], Du[i], Cl[i], Dl[i] = gas_cell_rows(fs, A, i, ch)
            cellinfo[i] = GasCell()
        elseif slaved[i] && slaved[i+1]
            cd = cell_slaving(i)
            ss = cd.ss; Mr = length(ss.slow)
            Cu[i], Du[i], Cl[i], Dl[i] = simpson_rows(cd.Ba, cd.Bm, cd.Bb, h, ss.up, view(P1, 1:Mr, 1:Mr),
                                                      view(P2, 1:Mr, 1:Mr); work = work)
            cellinfo[i] = SlavedCell(ss.cls, h, ss.slow, ss.fast, cd.Ha, cd.Hm, cd.Hb, cd.Ba, cd.Bm, cd.Bb)
        else
            M = size(A[i], 1)
            rm = 0.5 * (fg.r[i] + fg.r[i+1])
            Am = node_matrix!(view(Xm, 1:M, 1:M), material_at(m, rm, P), rm, P.cls, ωs, ch, sc; kw...)
            if P.cls === :inviscid
                # condensed in the buoyancy frame (inviscid.jl)
                Cu[i], Du[i], Cl[i], Dl[i] = inviscid_cell_rows(fs, A, i, Am, ch, view(P1, 1:M, 1:M),
                                                                view(P2, 1:M, 1:M))
                cellinfo[i] = InviscidCell()
            else
                Cu[i], Du[i], Cl[i], Dl[i] = simpson_rows(A[i], Am, A[i+1], h, block_layout(P.cls, ch).upper,
                                                          view(P1, 1:M, 1:M), view(P2, 1:M, 1:M); work = work)
                cellinfo[i] = PlainCell()
            end
        end
    end
    tick!(timer, :cells, t0)
    return Cu, Du, Cl, Dl, nfast, cellinfo, emb, (slaved = slaved, ratio = ratio, nends = length(ends))
end

# full state of the reduced state v at a point with slaving map H, and of its derivative v' (the fast part's
# derivative H' v + H v')
function embed_state(H, v, slow, fast)
    z = zeros(ComplexF64, length(slow) + length(fast))
    z[slow] .= v; z[fast] .= H * v
    return z
end
embed_deriv(H, Hp, v, vp, slow, fast) = (z = zeros(ComplexF64, length(slow) + length(fast)); z[slow] .= vp;
                                         z[fast] .= Hp * v .+ H * vp; z)

"""
    slaved_cell_heating(fs, sol, i, inf, n, ω; T=nothing) -> 4-vector

Heating channels of a cell between two slaved nodes: Simpson's rule on the reduced states (Hermite-Simpson stage
value at the midpoint, x' = B x with the cell's reduced matrices), embedded into the full state at each point, with
the derivative of the fast part H' x + H x' (H' inside the cell, quadratic through the nodes and the midpoint). `T`:
see `cell_heating`.
"""
function slaved_cell_heating(fs, sol, i::Int, inf, n, ω::Real; T = nothing)
    fg = fs.grid; m = fs.material; sc = fs.scales
    ch = as_chain(n); K = nblocks(ch)
    P = fs.pieces[fg.piece[i+1]]
    cls = inf.cls; porous = cls === :mush
    sl = node_slots(cls)
    ra, rb = fg.r[i], fg.r[i+1]; rm = 0.5 * (ra + rb)
    h = inf.h
    mts = (fs.mat[i], material_at(m, rm, P), fs.mat[i+1])
    Hs = (inf.Ha, inf.Hm, inf.Hb)
    Bs = (inf.Ba, inf.Bm, inf.Bb)
    Hps = cell_derivs(Hs..., h)
    # Hermite-Simpson stage value at the midpoint
    xa = sol.z[i][inf.slow]; xb = sol.z[i+1][inf.slow]
    xm = 0.5 .* (xa .+ xb) .+ (h / 8) .* (Bs[1] * xa .- Bs[3] * xb)
    lay = block_layout(cls, ch)
    out = zeros(4)
    for (q, (xq, r)) in enumerate(((xa, ra), (xm, rm), (xb, rb)))
        xp = Bs[q] * xq
        z = embed_state(Hs[q], xq, inf.slow, inf.fast); zp = embed_deriv(Hs[q], Hps[q], xq, xp, inf.slow, inf.fast)
        ys = block_states(z, sl, sc.Sd, mts[q].ϕ, K)
        yps = block_states(zp, sl, sc.Sd, mts[q].ϕ, K)
        g = zeros(4)                                        # r^2 times the densities at this point
        for b in 1:K
            g .+= r^2 .* point_densities(mts[q], r, ch.degrees[b], ω, ys[b], yps[b] ./ sc.R0, porous)
        end
        for (tt, l) in enumerate(ch.tdeg)
            o = lay.toffs[tt]
            W = sc.Sd[2] * z[o+1]; Wp = sc.Sd[2] * zp[o+1] / sc.R0
            g .+= r^2 .* toroidal_densities(mts[q], r, l, ω, W, Wp)
        end
        out .+= ((rb - ra) / 6) * (q == 2 ? 4 : 1) .* g
        store_densities!(T, q, g)
    end
    return out
end

# slow state x^ and layer z~ of node state y in the decoupled coordinates of `e` (end_layer); x and nothing at a
# slaved node (e === nothing)
function decoupled_node(y, e, slow, fast)
    x = y[slow]
    e === nothing && return x, nothing
    zt = y[fast] .- e.H * x
    return x .- e.M * zt, zt
end

"""
    decoupled_cell_heating(fs, sol, i, inf, n, ω; T=nothing) -> 4-vector

Heating channels of a decoupled cell (`decoupled_cell`): Simpson's rule on the slow part (x^ embedded on the slow
manifold at the nodes and the midpoint) plus the layer at each full node in closed form, as `group_layer_heating`:
with the layer z~(s) = Q1 exp(T11 s) c (s the distance from the full node into the cell), its full states F Q1 (F =
[M; I + H M]) and the slow state u at the node, int D(u + f) - D(u) = 2 Re(w' I1 c) + c' X c. `T`: see `cell_heating`.
"""
function decoupled_cell_heating(fs, sol, i::Int, inf, n, ω::Real; T = nothing)
    fg = fs.grid; m = fs.material; sc = fs.scales
    ch = as_chain(n)
    P = fs.pieces[fg.piece[i+1]]
    cls = inf.cls; porous = cls === :mush
    ra, rb = fg.r[i], fg.r[i+1]; rm = 0.5 * (ra + rb)
    h = inf.h; hp = rb - ra
    slow, fast = inf.slow, inf.fast
    Fn = length(fast)
    xa, zta = decoupled_node(sol.z[i], inf.ea, slow, fast)
    xb, ztb = decoupled_node(sol.z[i+1], inf.eb, slow, fast)
    # Hermite-Simpson stage value at the midpoint
    xm = 0.5 .* (xa .+ xb) .+ (h / 8) .* (inf.Ba * xa .- inf.Bb * xb)
    mts = (fs.mat[i], material_at(m, rm, P), fs.mat[i+1])
    cstate(v, ϕ; scale = 1.0) = chain_state(v, cls, ch, sc.Sd, ϕ; scale = scale)
    Hs = (inf.Ha, inf.Hm, inf.Hb); Bs = (inf.Ba, inf.Bm, inf.Bb)
    Hps = cell_derivs(Hs..., h)
    out = zeros(4)
    us = Vector{Any}(undef, 3)
    for (q, (xq, r)) in enumerate(((xa, ra), (xm, rm), (xb, rb)))
        xp = Bs[q] * xq
        u = cstate(embed_state(Hs[q], xq, slow, fast), mts[q].ϕ)
        up = cstate(embed_deriv(Hs[q], Hps[q], xq, xp, slow, fast), mts[q].ϕ; scale = sc.R0)
        us[q] = (u, up)
        g = r^2 .* chain_densities(mts[q], r, ch, ω, u, up, porous)
        out .+= (hp / 6) * (q == 2 ? 4 : 1) .* g
        store_densities!(T, q, g)
    end
    # layer at each full node (decaying upward from a, downward from b)
    for (e, zt, q, atf) in ((inf.ea, zta, 1, true), (inf.eb, ztb, 3, false))
        e === nothing && continue
        K = size(e.Q1, 2)
        c = e.Q1' * (zt ./ e.D)                             # layer amplitudes in the Schur basis
        mt = mts[q]; r = q == 1 ? ra : rb; (u, up) = us[q]
        # full states of the layer modes, F = [M; I + H M], and their derivatives
        Fm = zeros(ComplexF64, length(slow) + Fn, Fn)
        Fm[slow, :] .= e.M; Fm[fast, :] .= Matrix{ComplexF64}(I, Fn, Fn) .+ e.H * e.M
        V = Fm * (e.D .* e.Q1); VΛ = V * e.T11
        vs = [cstate(V[:, j], mt.ϕ) for j in 1:K]
        vps = [cstate(VΛ[:, j], mt.ϕ; scale = sc.R0) for j in 1:K]
        form(X, Xp, Y, Yp) = chain_form(mt, r, ch, ω, X, Xp, Y, Yp, porous)
        Λp = e.T11 ./ sc.R0
        Iₙ = Matrix{ComplexF64}(I, K, K)
        # propagator across the cell and I1 = integral of exp(Λ s) over the cell
        Eh = atf ? exp(Λp .* hp) : exp(-Λp .* hp)
        I1 = atf ? Λp \ (Eh - Iₙ) : Λp \ (Iₙ - Eh)
        Ic = I1 * c
        Wf = [form(vs[j], vps[j], vs[k], vps[k]) for j in 1:K, k in 1:K]
        # cross term 2 Re(w' I1 c) and quadratic term c' X c (X from a Lyapunov equation in Λ)
        acc = zeros(ComplexF64, 4)
        for j in 1:K
            acc .+= 2 .* real.(form(u, up, vs[j], vps[j]) .* Ic[j])
        end
        for qq in 1:4
            W = [Wf[j, k][qq] for j in 1:K, k in 1:K]
            rhs = atf ? Eh' * W * Eh - W : W - Eh' * W * Eh
            X = sylvester(Matrix(Λp'), Λp, -rhs)
            acc[qq] += dot(c, X * c)
        end
        out .+= r^2 .* real.(acc)
        T === nothing || (T[:, atf ? 4 : 5] .= r^2 .* real.(acc))
    end
    return out
end

"""
    decoupled_stage(sol, i, inf) -> non-dimensional full state

Value of the decoupled cell i at its midpoint: the Hermite-Simpson stage value of x^ on the slow manifold, plus each
layer of a full node at half the cell (fibre map M of that node, H of the midpoint).
"""
function decoupled_stage(sol, i::Int, inf)
    slow, fast = inf.slow, inf.fast; h = inf.h
    xa, zta = decoupled_node(sol.z[i], inf.ea, slow, fast)
    xb, ztb = decoupled_node(sol.z[i+1], inf.eb, slow, fast)
    xm = 0.5 .* (xa .+ xb) .+ (h / 8) .* (inf.Ba * xa .- inf.Bb * xb)
    z = embed_state(inf.Hm, xm, slow, fast)
    for (e, zt, sg) in ((inf.ea, zta, 1), (inf.eb, ztb, -1))
        e === nothing && continue
        w = e.D .* (e.Q1 * (exp(e.T11 .* (sg * h / 2)) * (e.Q1' * (zt ./ e.D))))
        Mw = e.M * w
        z[slow] .+= Mw; z[fast] .+= w .+ inf.Hm * Mw          # x = x^ + M z~, z = H x + z~
    end
    return z
end

"""
    slaved_stage(sol, i, inf) -> non-dimensional full state

Value of the slaved cell i at its midpoint: Hermite-Simpson stage value of x, embedded with the midpoint map.
"""
function slaved_stage(sol, i::Int, inf)
    xa = sol.z[i][inf.slow]; xb = sol.z[i+1][inf.slow]
    xm = 0.5 .* (xa .+ xb) .+ (inf.h / 8) .* (inf.Ba * xa .- inf.Bb * xb)
    return embed_state(inf.Hm, xm, inf.slow, inf.fast)
end
