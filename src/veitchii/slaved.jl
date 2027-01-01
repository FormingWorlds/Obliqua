# Slaved runs: the fast states of every degree eliminated inside a run of mush, fluid or solid nodes (included in module
# Veitchii).
#
# In a mush the pair (P, W) of each spheroidal degree carries the compaction modes (1/|lambda| from mm to 100 m on the
# benchmark states); in a fluid or a soft solid the shear pairs (V, Y) and (W, T) carry the viscous shear layers, and
# where the buoyancy layers of (U, X) are as thin, the four (U, V, X, Y) are fast together. All are far faster than the
# slow spectrum, and away from the faces of a run they follow the slow states x:
#
#     z = H x,   H' + H (A11 + A12 H) = A21 + A22 H          (A11, A12, A21, A22: blocks of A on slow and fast slots)
#     H0 = -A22 \ A21,   H_{k+1} = H_k + (A22 - H_k A12) \ (H_k' + H_k A11 + H_k A12 H_k - A21 - A22 H_k)
#     (`fstep`; each step gains about |lambda| / |slow|)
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
- fluid and solid, `set = :quartet`: fast = U, V, X and Y of every spheroidal degree and W and T of every toroidal
  degree (shear and buoyancy layers of similar width, as in a thin fluid at low frequency); slow = Phi, Psi;
- fluid and solid, `set = :pair`: fast = V and Y of every spheroidal degree and W and T of every toroidal degree (shear
  layers far thinner than the buoyancy ones, as in a thick magma ocean); slow = U, Phi, X, Psi;
- inviscid: fast = U and D of every spheroidal degree (the buoyancy pairs, coupled by the Coriolis force); slow = Phi
  and Psi~ of the cell variables (invslaved.jl).
"""
struct SlaveSpec
    cls::Symbol
    slow::Vector{Int}
    fast::Vector{Int}
    up::Vector{Int}
end
function SlaveSpec(cls::Symbol, ch::Chain; set::Symbol = :quartet)
    check_option("SlaveSpec", "class", cls, (:mush, :fluid, :solid, :inviscid))
    check_option("SlaveSpec", "set", set, (:quartet, :pair))
    lay = block_layout(cls, ch)
    if cls === :mush
        fast = sort(reduce(vcat, [[o + SP, o + SR] for o in lay.offs]))
    elseif cls === :inviscid
        fast = sort(reduce(vcat, [[o + 1, o + 3] for o in lay.offs]))
    else
        sl = node_slots(:fluid); js = [findfirst(==(q), sl) for q in (set === :quartet ? (SU, SV, SX, SY) : (SV, SY))]
        fast = sort(vcat(reduce(vcat, [o .+ js for o in lay.offs]),
                         reduce(vcat, [[o + 1, o + 2] for o in lay.toffs]; init = Int[])))
    end
    slow = setdiff(1:lay.M, fast)
    upset = Set(lay.upper)
    up = [j for (j, q) in enumerate(slow) if q in upset]
    return SlaveSpec(cls, slow, fast, up)
end

"""
    slave_options(; tol=1e-4, stop=1e-6, order=6, cell_order=16, resolve=4.0, inner=1e-6, cfloor=100.0, kappa=10.0,
                  band=3.0)

Settings of the slaved runs (`slaved_gap_rows`), one set for every class. A node is slaved when its slaving map,
iterated with the derivative through its neighbours (`fstep`), changes by at most `tol` (relative) at two steps in a
row within its first `order` steps (`node_convergence!`). Each step divides by the fast block of the current map, so it
contracts by about the ratio of the fastest kept to the slowest eliminated eigenvalue: the test holds where that ratio
is below about 0.2, and fails where the set is not a fast one (a shear pair whose buoyancy modes are as fast, the four
states of a thick fluid near a dense centre). A cell iterates its three maps with the derivative of the iterates until
a step changes its reduced matrices by at most `stop`, for at most `cell_order` steps (that derivative slows the
iteration to about 0.25 per step in a thick soft fluid, 0.45 in the solid cells of a soft fluid stack), and passes when
the larger of its last two changes is at most `tol` (`stretch_converge`). A change of Im B within `cfloor` ulp of Re B
counts as rounding: Im B is only known to that level where it is about 1e-12 of Re B. A cell between two inner nodes
whose first corrections
are at most `inner` takes their converged maps (a second correction would change H by about the square of that).

The kept modes must be resolved by the cells as well: the largest |eigenvalue| of the reduced matrix at the ends and
middle of a cell times its width is at most `resolve`. A shear pair keeps the buoyancy modes, which can be far faster
than the cells (|λ| h up to 4600 in the buried fluid of a viscous-ocean state at 1e-8 rad/s, whose Im k then came out
0.11 off with the wrong sign); with the same pair on grids graded to |λ| h <= 64, 16, 4 and 1 its k was 1.1e-3,
1.5e-5, 1.3e-6 and 1.4e-6 off (the last two the error of the full rule on its own grid).

A zero of N² inside an inviscid knot interval is bridged over `kappa` inner widths; the nodes within `band` bridge half
widths of a treated zero are slaved with their stretch without a node test, and their cells are evaluated pointwise
(turning.jl).
"""
slave_options(; tol::Real = 1e-4, stop::Real = 1e-6, order::Int = 6, cell_order::Int = 16, resolve::Real = 4.0,
              inner::Real = 1e-6, cfloor::Real = 100.0, kappa::Real = 10.0, band::Real = 3.0) =
    (tol = Float64(tol), stop = Float64(stop), order = order, cell_order = cell_order, resolve = Float64(resolve),
     inner = Float64(inner), cfloor = Float64(cfloor), kappa = Float64(kappa), band = Float64(band))

# ||X - Y||_Inf and ||X||_Inf with |z| = sqrt(abs2(z)): no temporaries and no hypot (a third of the cost of opnorm)
function infdiff(X::AbstractMatrix, Y::AbstractMatrix)
    r = 0.0
    @inbounds for i in axes(X, 1)
        s = 0.0
        for j in axes(X, 2)
            s += sqrt(abs2(X[i, j] - Y[i, j]))
        end
        r = max(r, s)
    end
    return r
end
function infnorm(X::AbstractMatrix)
    r = 0.0
    @inbounds for i in axes(X, 1)
        s = 0.0
        for j in axes(X, 2)
            s += sqrt(abs2(X[i, j]))
        end
        r = max(r, s)
    end
    return r
end
# min(||X||_1, ||X||_Inf) in one pass, row sums in rs
function minnorm!(rs::Vector{Float64}, X::AbstractMatrix)
    fill!(rs, 0.0); c = 0.0
    @inbounds for j in axes(X, 2)
        s = 0.0
        for i in axes(X, 1)
            v = sqrt(abs2(X[i, j])); s += v; rs[i] += v
        end
        c = max(c, s)
    end
    return min(c, maximum(rs))
end

# larger relative change of the last two of up to `order` further fsteps of the map H at a node (Hp fixed, first change
# c0), stopping once both are below ctol (one small step can sit in an oscillation); H ends as the last map
function node_convergence!(H, p, Hp, order::Int, ctol::Real; scratch = nothing, c0 = Inf)
    n0 = infnorm(p.H0); c = c0; Hn = similar(H)
    for _ in 1:order
        fstep(p, H, Hp; out = Hn, scratch = scratch)
        c1 = infdiff(Hn, H) / n0
        H .= Hn
        isfinite(c1) || return Inf
        max(c, c1) <= ctol && return max(c, c1)
        c = c1
    end
    return Inf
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
# one step H <- H + (A22 - H A12) \ (Hp + H A11 + H A12 H - A21 - A22 H): as gstep, but with the fast block of the
# current map, which differs from A22 where H A12 is not small (contracts by about |eig B| / |eig (A22 - H A12)|).
# A singular fast block (a diverging iteration) gives NaN maps, which every caller counts as not converged
function fstep(p::GPoint, H::AbstractMatrix, Hp::AbstractMatrix; out = nothing, scratch = nothing)
    R = out === nothing ? H * p.A11s : mul!(out, H, p.A11s)
    HA12 = scratch === nothing ? H * p.A12 : mul!(scratch, H, p.A12)
    mul!(R, HA12, H, 1, 1)
    R .+= Hp .- p.A21
    mul!(R, p.A22, H, -1, 1)
    HA12 .= p.A22 .- HA12
    F = lu!(HA12; check = false)
    issuccess(F) || return fill!(R, NaN)
    return ldiv!(F, R) .+= H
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
# largest |eigenvalue| of the reduced matrix of a slaved cell at its ends and middle, times its width
kept_resolution(c) = c.h * maximum(B -> maximum(abs, eigvals(Matrix(B))), (c.Ba, c.Bm, c.Bb))
# whether kept_resolution(c) <= lim: first by |eig B| <= ||X^k||^(1/k) of the balanced X = D^-1 B D h, k = 1, 2, 4, 8
# (1.4 to 1.8 times |eig B| h at k = 8 on the test stacks, a tenth of the cost), the eigenvalues where that bound fails
function resolved(c, lim::Real)
    n = size(c.Bm, 1); rs = Vector{Float64}(undef, n); X = Matrix{ComplexF64}(undef, n, n); Y = similar(X)
    function bounded(B)
        P, Q = X, Y
        P .= B .* c.h
        LAPACK.gebal!('S', P)
        for k in (1, 2, 4, 8)
            minnorm!(rs, P)^(1 / k) <= lim && return true
            k == 8 && break
            mul!(Q, P, P); P, Q = Q, P
        end
        return false
    end
    return all(bounded, (c.Ba, c.Bm, c.Bb)) || kept_resolution(c) <= lim
end

"""
    class_runs(fs, cls; gas=true) -> Vector{UnitRange{Int}}

Runs of consecutive nodes of class `cls` not separated by a link, as node index ranges; gas nodes (of type :inviscid)
only with `gas` (the ground link separates them from the nodes below).
"""
function class_runs(fs, cls::Symbol; gas::Bool = true)
    fg = fs.grid; N = length(fg.r)
    runs = UnitRange{Int}[]
    of(i) = fg.types[i] === cls && (gas || !gas_node(fs, i))
    i = 1
    while i <= N
        if !of(i)
            i += 1
            continue
        end
        j = i
        while j < N && !fg.link[j] && of(j + 1)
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
# scratch of the cell iteration for nf fast and ns slow states: derivatives (D), two sets of iterates (T, U) and of
# reduced matrices (B), H A12 (HA)
cell_scratch(nf::Int, ns::Int; work = nothing) =
    (D = Tuple(wmat(work, nf, ns) for _ in 1:3), T = Tuple(wmat(work, nf, ns) for _ in 1:3),
     U = Tuple(wmat(work, nf, ns) for _ in 1:3), HA = wmat(work, nf, nf),
     B = (Tuple(wmat(work, ns, ns) for _ in 1:3), Tuple(wmat(work, ns, ns) for _ in 1:3)))

"""
    stretch_converge(pts, Hs, h, ss, opt; scr=nothing) -> (maps, Bs, conv)

Slaving maps of a cell of non-dimensional size h: `fstep` at its three points `pts` from the maps `Hs`, the derivative
of each iterate from its quadratic through the points, until a step changes the reduced matrices A11 + A12 H by at most
`opt.stop` (`reduced_change`: real and imaginary parts each relative to their own size, a change of Im B within
`opt.cfloor` ulp of Re B counted as rounding), at most `opt.cell_order` steps (`slave_options`). `conv` is the larger
of the last two changes (one small step can sit in an oscillation between two maps). The maps and the reduced matrices
`Bs` are those of the last step, in the buffers of `scr` (`cell_scratch`).
"""
function stretch_converge(pts, Hs, h::Real, ss::SlaveSpec, opt; scr = nothing)
    nf, ns = size(Hs[1])
    scr === nothing && (scr = cell_scratch(nf, ns))
    Ts = (scr.T, scr.U); Bs = scr.B
    foreach(q -> greduced!(Bs[1][q], pts[q], ss, Hs[q]), 1:3)
    Ha, Hm, Hb = Hs; prev = Inf; conv = Inf; Bn = Bs[1]
    for s in 1:opt.cell_order
        cell_derivs!(scr.D, Ha, Hm, Hb, h)
        o = Ts[isodd(s) ? 1 : 2]; Bp = Bs[isodd(s) ? 1 : 2]; Bn = Bs[isodd(s) ? 2 : 1]
        Ha, Hm, Hb = fstep(pts[1], Ha, scr.D[1]; out = o[1], scratch = scr.HA),
                     fstep(pts[2], Hm, scr.D[2]; out = o[2], scratch = scr.HA),
                     fstep(pts[3], Hb, scr.D[3]; out = o[3], scratch = scr.HA)
        foreach(q -> greduced!(Bn[q], pts[q], ss, (Ha, Hm, Hb)[q]), 1:3)
        c1 = maximum(q -> reduced_change(Bn[q], Bp[q], opt.cfloor), 1:3)
        conv = isfinite(c1) ? max(prev, c1) : Inf
        (conv <= opt.stop || !isfinite(c1)) && break
        prev = c1
    end
    return (Ha, Hm, Hb), Bn, conv
end

# weights of the derivative at x0 of the polynomial through the values at the points xs (Lagrange)
function deriv_weights(xs::AbstractVector, x0::Real)
    n = length(xs); w = zeros(n)
    for k in 1:n, l in 1:n
        l == k && continue
        p = 1.0 / (xs[k] - xs[l])
        for q in 1:n
            (q == k || q == l) || (p *= (x0 - xs[q]) / (xs[k] - xs[q]))
        end
        w[k] += p
    end
    return w
end

# derivative stencils at the points X (increasing): the five nearest points of X, fewer where X has fewer. Three or four
# points at the ends instead put Im k of a stratified shell at 1e-6 rad/s off by 1.5e-5 instead of 7.3e-6 (63 nodes)
function stencil_weights(X::AbstractVector)
    n = length(X); k = min(5, n)
    return map(1:n) do p
        a = clamp(p - k ÷ 2, 1, n - k + 1)
        (a:a+k-1, deriv_weights(view(X, a:a+k-1), X[p]))
    end
end

"""
    stretch_maps(G, W, H, fixed, ss, opt) -> (H, B, conv)

Slaving maps along a slaved range, one per point: the points `G` (`GPoint`; nodes and cell midpoints in order, the full
nodes of its end cells included) with the derivative of the maps from their stencils `W`, from the maps `H`. Each round
is the step of `fstep` at all points at once with the change of the derivative kept: (A22 - H A12) dH_p - sum_q w_pq
dH_q = R_p (R the residual of `fstep`), one band solve (LAPACK gbtrf, a quarter of the time of a sparse LU on 5000
points); the factors of the first round serve the later rounds (on a rotating fluid range 0.70 of the time, k within
2e-9); points marked `fixed` keep their maps. Stepping each point with the derivative of the last round instead left the
maps of a soft fluid at 1e-14 rad/s changing by 3e-4 after 16 rounds. Rounds until the reduced matrices `B` change by at
most `opt.stop` in two rounds in a row (`reduced_change`, as `stretch_converge`), at most `opt.cell_order` rounds, and
stops early when a round does not halve the change; `conv` is the larger change of the last two. With Im B 6e-12 of Re B
(fluid shear ranges at 1e-12 rad/s), each round moved Im B by 5000 ulp of Re B: the change stalls there at 0.1 and the
range keeps the maps of its cells.
"""
function stretch_maps(G::AbstractVector, W::AbstractVector, H::AbstractVector, fixed::AbstractVector{Bool},
                      ss::SlaveSpec, opt)
    n = length(G); nf, Mr = size(H[1])
    free = findall(!, fixed); blk = zeros(Int, n); blk[free] = eachindex(free); nt = nf * length(free)
    B = [greduced!(zeros(ComplexF64, Mr, Mr), G[p], ss, H[p]) for p in 1:n]; Bp = deepcopy(B)
    isempty(free) && return H, B, 0.0
    D = zeros(ComplexF64, nf, Mr); Rt = similar(D); R = zeros(ComplexF64, nt, Mr); HA = zeros(ComplexF64, nf, nf)
    # band widths of the system: the furthest free point of a stencil, in unknowns
    bw = maximum(p -> maximum(q -> fixed[q] ? 0 : abs(blk[q] - blk[p]), W[p][1]), free)
    kl = ku = nf * bw + nf - 1; AB = zeros(ComplexF64, 2kl + ku + 1, nt)
    at!(i, j, v) = (AB[kl+ku+1+i-j, j] += v)
    prev = Inf; conv = Inf; ipiv = Int[]
    for it in 1:opt.cell_order
        for p in free
            r, w = W[p]; fill!(D, 0)
            for (k, q) in enumerate(r)
                D .+= w[k] .* H[q]
            end
            g = G[p]; o = nf * (blk[p] - 1); Hq = H[p]
            # the residual of `fstep` and its block A22 - H A12
            mul!(HA, Hq, g.A12); mul!(Rt, Hq, g.A11s); Rt .+= D .- g.A21
            mul!(Rt, HA, Hq, 1, 1); mul!(Rt, g.A22, Hq, -1, 1); R[o+1:o+nf, :] .= Rt
            it == 1 || continue
            for b in 1:nf, a in 1:nf
                at!(o + a, o + b, g.A22[a, b] - HA[a, b])
            end
            for (k, q) in enumerate(r)
                fixed[q] && continue
                oq = nf * (blk[q] - 1)
                for a in 1:nf
                    at!(o + a, oq + a, -w[k])
                end
            end
        end
        # a singular or non-finite system (a diverging round) counts as not converged
        all(isfinite, R) || (conv = Inf; break)
        # the system of the first round serves every round (the maps start from the cell maps, and later rounds
        # change its block A22 - H A12 by about the first correction)
        it == 1 && (ipiv = try
            LAPACK.gbtrf!(kl, ku, nt, AB)[2]
        catch err
            err isa Union{LinearAlgebra.LAPACKException,SingularException} || rethrow()
            conv = Inf; break
        end)
        dH = LAPACK.gbtrs!('N', kl, ku, nt, AB, ipiv, R)
        c1 = 0.0
        for p in free
            o = nf * (blk[p] - 1)
            H[p] .+= view(dH, o+1:o+nf, :)
            copyto!(Bp[p], B[p]); greduced!(B[p], G[p], ss, H[p])
            c1 = max(c1, reduced_change(B[p], Bp[p], opt.cfloor))
        end
        conv = isfinite(c1) ? max(prev, c1) : Inf
        (conv <= opt.stop || !isfinite(c1) || c1 > prev / 2) && break
        prev = c1
    end
    return H, B, conv
end

"""
    end_layer(L, A12, B, H, M0, Mp, ss, side, h; end_decay, Lp=nothing) -> NamedTuple or nothing

Decoupled coordinates at the full node on `side` (:a or :b) of a cell: fibre map M from one step with the derivative
of M0 = A12 L^-1, the invariant subspace Q1 (balanced, z~ = D Q1 w, w' = T11 w) of the layer decaying into the cell
from that node (Re < 0 at a, Re > 0 at b), the map P of the node state to x^ and the layer rows Fr (Q2' D^-1 z~ = 0:
no layer arriving from the other end). Nothing when the layer does not decay by exp(-end_decay) across the cell.
With the slope `Lp` of L at the node, the layer rows take the layer subspace of z~' = L(x) z~ to first order in
1 / (|λ| L_s) (L_s the length over which L changes) instead of the invariant subspace of the frozen L, which is off by
about 1 / (2 |λ| L_s): two Sylvester solves in the Schur form, T22 Y - Y T11 = -Q2' Lp Q1, T22 R - R T11 = Y, and
the rows (Q2' - R Q1') D^-1 z~ = 0.
"""
function end_layer(L, A12, B, H, M0, Mp, ss::SlaveSpec, side::Symbol, h::Real; end_decay::Real = 15.0, Lp = nothing)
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
    # with the slope Lp of L: the layer subspace of z~' = L(x) z~ to first order, span(Q1 + Q2 R)
    Q2r = Matrix(Q2')
    if Lp !== nothing
        T22 = S.T[K+1:end, K+1:end]
        Y = sylvester(T22, -T11, Q2r * ((Lp .* transpose(D)) ./ D) * Q1)
        Q2r .-= sylvester(T22, -T11, -Y) * Q1'
    end
    # x^ = P y and z~ = Z y of the node state y
    P = zeros(ComplexF64, Mr, M); Z = zeros(ComplexF64, Fn, M)
    P[:, ss.slow] .= Matrix{ComplexF64}(I, Mr, Mr) .+ Mf * H; P[:, ss.fast] .= -Mf
    Z[:, ss.slow] .= -H; Z[:, ss.fast] .= Matrix{ComplexF64}(I, Fn, Fn)
    return (H = Matrix{ComplexF64}(H), M = Mf, Q1 = Q1, T11 = T11, D = D, P = P, Fr = Q2r * (Z ./ D))
end

"""
    decoupled_cell(cd, pa, pm, pb, ss, h, P1, P2; full_a, full_b, end_decay, layer_order=0)
        -> (Cu, Du, Cl, Dl, EndCell) or nothing

Cell between a full node and a slaved one: the full node is at a (`full_a`) or at b (`full_b`). A full
node is written in the decoupled coordinates of the singularly perturbed system,

    z~ = z - H x  (fast, z~' = (A22 - H A12) z~),     x^ = x - M z~  (slow, x^' = B x^ exactly),

with the slaving map H of the cell (`cd`, as for the slaved cells) and the fibre map M (`end_layer`). The rows are
Hermite-Simpson on x^ between the nodes (x^ = x at a slaved node) and, at each full node, zero amplitude of the layer
that would arrive from the other end (`end_layer`). Each layer must decay by exp(-end_decay) across the cell, so that
it has died out at the other node. With `layer_order = 1` the layer rows take the first-order layer subspace
(`end_layer`, the slope of L from the cell's quadratic). The `EndCell` holds what the heating and the midpoint value
need.
"""
function decoupled_cell(cd, pa::GPoint, pm::GPoint, pb::GPoint, ss::SlaveSpec, h::Real, P1::AbstractMatrix,
                        P2::AbstractMatrix; full_a::Bool, full_b::Bool, end_decay::Real = 15.0,
                        layer_order::Int = 0)
    Mr = length(ss.slow); Fn = length(ss.fast); K = Fn ÷ 2; M = Mr + Fn
    # fast matrix on the slow manifold, L = A22 - H A12, and M0 = A12 L^-1 at a, m, b
    La = pa.A22 .- cd.Ha * pa.A12; Lm = pm.A22 .- cd.Hm * pm.A12; Lb = pb.A22 .- cd.Hb * pb.A12
    M0a = pa.A12 / La; M0m = pm.A12 / Lm; M0b = pb.A12 / Lb
    Mpa, _, Mpb = cell_derivs(M0a, M0m, M0b, h)
    Lpa, _, Lpb = layer_order == 1 ? cell_derivs(La, Lm, Lb, h) : (nothing, nothing, nothing)
    ea = full_a ? end_layer(La, pa.A12, cd.Ba, cd.Ha, M0a, Mpa, ss, :a, h; end_decay = end_decay, Lp = Lpa) : nothing
    (full_a && ea === nothing) && return nothing
    eb = full_b ? end_layer(Lb, pb.A12, cd.Bb, cd.Hb, M0b, Mpb, ss, :b, h; end_decay = end_decay, Lp = Lpb) : nothing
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
    info = EndCell(ss.cls, Float64(h), ss.slow, ss.fast, cd.Ha, cd.Hm, cd.Hb, cd.Ba, cd.Bm, cd.Bb, ea, eb, cd.vars)
    return Cu, Du, Cl, Dl, info
end

# fitted group cells, the tests' reference rule: the methods are added by test/veitchii_fitted.jl
function fitted_piece_rows! end
function fitted_scratch end

"""
    slaved_gap_rows(fs, A, ch; slave_classes=(:mush, :inviscid), slaving=slave_options(), end_decay=15.0, tau=Inf,
                    gap=4, sep=1e3, fit_track=true, heat=nothing, layer_order=0)
        -> (Cu, Du, Cl, Dl, nfast, cellinfo, emb, diag)

Gap rows of the face-node column with slaved runs of the classes `slave_classes` (`SlaveSpec`: the compaction pairs of a
mush, the buoyancy pair of an inviscid fluid (invslaved.jl), the shear and buoyancy states of a fluid or a solid). One
rule decides every run, with the settings `slaving` (`slave_options`). A run is slaved on stretches: ranges of its inner
nodes less end margins, each margin grown until its end cell is wide enough for the layer to decay by
exp(-`end_decay`) and its maps converge with the kept modes resolved. Inside a stretch every node converges
(`node_convergence!`) and every cell converges with its kept modes resolved (`stretch_converge`, `resolved`). The first
node of a range that does not converge, or the first inner cell that does not (it releases its two nodes), splits the
range, and each part takes its own margins. Fluid and solid runs try the four states U, V, X, Y of every spheroidal
degree (`SlaveSpec` set `:quartet`), then the shear pairs alone (`:pair`): a run takes the first set whose stretches
need no split, else the one that slaves the most nodes.

Cells between two slaved nodes are Hermite-Simpson cells of the reduced matrix; the cell between a slaved node and a
full one is a decoupled cell (`decoupled_cell`). Their maps are those of the slaved range as a whole (`stretch_maps`):
one map per node for both of its cells, one per side at a knot of the profile, where the coefficients jump; the full
node of an end cell keeps the end cell's own map. A range whose maps do not converge keeps the maps of its cells. All
other cells are Hermite-Simpson cells. With a finite `tau` (the tests' reference rule, test/veitchii_fitted.jl), a mush
cell between two full nodes is instead a fitted group cell where its fast pressure layers allow one
(`fitted_piece_rows!` with `tau`, `gap`, `sep`, `fit_track`; runs of such cells share their node data). `nfast[i]` is
the number of fast modes of a fitted cell (0 otherwise), `emb[i]` the embedding of a slaved node (or nothing); `diag`
holds the slaving data per node, with `diag.slow[i]` the slow slots of node i's run (its reduced state when slaved).

Inviscid cells use the cell variables with the density slope of their own quadratic. The zeros of N² inside
knot intervals are bridged (turning.jl): a zero is treated when the anchor cells of its bridge converge, and the nodes
near it are slaved with their stretch without a node test, their cells evaluated pointwise. Gas nodes are inviscid
nodes whose matrices carry the profile's slope (gas.jl); under a heating source `heat` (`gas_heating`) their cells
are `HeatedCell`s and their embeddings affine (gasheat.jl), on the stretches of the unheated run.
End cells take the layer rows of order `layer_order` (`decoupled_cell`), gas end cells always the first-order ones:
the frozen layer subspace put Im k of an uncooled gas 3.2e-3 and 1.0e-3 off at 1e-8 and 1e-9 rad/s (1 / (2 |λ| H)
with |λ| H = 157 and 500), the first-order one 1.7e-5 and 5.5e-6 with end cells of H / 4.

The maps are iterated with `fstep`, as the coupling of the fast states through the slow ones makes `gstep` slow or
divergent in a soft fluid. Before the margins, a full node between slaved stretches put the heating of the test stack
off by 0.8 to 70 at 1e-14 rad/s (5e-5 with one stretch) and turned the sign of its Im k at 1e-12 rad/s; with them, a
full node forced between two stretches of the soft fluid moved k by 2e-8. Without margins a rotating mush state at
7.9e-12 rad/s (m = 2) left a 30 km fluid run full for an end cell of 45 m, under-resolved on 5 nodes, with Im k 1.2e-3
off a reference on 8374 nodes; with them 2.6e-5 on the same grid. An inner core at 1e-12 rad/s slaved at one node, whose
end cells did not converge (changes 7.2 and 1.8), had a heating closure off by 8.8. Next to a zero of N² that is not
bridged (1e-9 rad/s) one stretch per run left an inviscid shell full, its Im k 0.83 apart on grids of 50 and 25 km;
split stretches slave both sides (1.0e-7 apart). The cell test is the change of B, not of the maps: in a soft solid at
1e-14 rad/s, where Im B is 1e-13 of Re B, the maps changed by 6e-6 at the step cap while Im B still changed by 2e-3.
Most cells of a fluid run take the node maps for their test (7500 of 7660 in the grid of the mush column at 1e-4 rad/s);
iterating them all took up to 42 % longer. With a map per cell, the maps of a stratified inviscid shell at 1e-6 rad/s
differed at the shared nodes by 6e-8 to 2e-6, and the energy flux jumped there by up to 4e-5 of the tidal power: the
grid adapted to 1e-5 in Im k was 1.6e-5 off (8.8e-6 on 50 nodes with the maps of the range). At a knot one map for both
cells put the heating closure of the molten column at 1e-7 rad/s off by 1.3e-4 (4.8e-6 with a map per side).
"""
function slaved_gap_rows(fs, A::Vector, ch::Chain; slave_classes = (:mush, :inviscid), slaving = slave_options(),
                         end_decay::Real = 15.0, tau::Real = Inf, gap::Real = 4.0, sep::Real = 1e3,
                         fit_track::Bool = true, heat = nothing, layer_order::Int = 0, timer = nothing,
                         work = nothing)
    check_arg(all(in((:mush, :fluid, :solid, :inviscid)), slave_classes),
              "slaved_gap_rows: slave_classes may hold :mush, :fluid, :solid and :inviscid")
    fg = fs.grid; sc = fs.scales; m = fs.material
    t = fg.types; N = length(fg.r)
    ωs = fs.σ / sc.ω0
    kw = (inertial_terms = fs.inertial_terms,)
    x = fg.r ./ sc.R0
    opt = slaving
    isshear(c) = c === :fluid || c === :solid
    sets(c) = isshear(c) ? (:quartet, :pair) : (:quartet,)
    specs = Dict(c => SlaveSpec(c, ch) for c in slave_classes if !isshear(c))
    # fluid and solid runs try the quartet, then the pair
    sspecs = Dict((c, s) => (c === :inviscid ? specs[c] : SlaveSpec(c, ch; set = s))
                  for c in slave_classes for s in sets(c))
    # scratch per spec (`cell_scratch`)
    mkscr(s) = cell_scratch(length(s.fast), length(s.slow); work = work)
    scr = Dict(c => mkscr(s) for (c, s) in specs)
    sscr = Dict(k => mkscr(s) for (k, s) in sspecs)
    t0 = time_ns()

    # ---- 0. slaving data at every node of a slaved class: the point and its leading map H0
    pts = Vector{Any}(nothing, N); Hn = Vector{Any}(nothing, N)
    nspec = Vector{Any}(nothing, N); nscr = Vector{Any}(nothing, N)      # spec and scratch of each node's run
    isinv(i) = t[i] === :inviscid && haskey(specs, :inviscid)
    for i in 1:N
        haskey(specs, t[i]) || continue
        nspec[i] = specs[t[i]]; nscr[i] = scr[t[i]]
        pts[i] = isinv(i) ? GPoint(inviscid_node_matrix(fs, A, i, ch), specs[:inviscid]) :
                 GPoint(A[i], specs[t[i]]; work = work)
    end
    # ---- 1. which nodes are slaved (the first and last node of a run stay full: the boundary layers of the run sit
    # there)
    slaved = falses(N); ratio = fill(NaN, N)
    # inner node i (points p, its neighbours pl, pr): its converged map, the ratio of its first correction, and whether
    # it converges; a small first step is no test on its own (it can be followed by a large one)
    function node_test(i, p, pl, pr, sb)
        Hp = d3!(sb.D[1], pl.H0, p.H0, pr.H0, x[i-1], x[i], x[i+1])
        H = fstep(p, p.H0, Hp; out = wmat(work, size(p.H0)...), scratch = sb.HA)
        sb.D[2] .= H .- p.H0
        r = opnorm(sb.D[2], Inf) / opnorm(p.H0, Inf)
        ok = node_convergence!(H, p, Hp, opt.order - 1, opt.tol; scratch = sb.HA, c0 = r) <= opt.tol
        return H, r, ok
    end
    # the runs and their stretches are decided below, once their cells can be written
    qruns = UnitRange{Int}[]; qsets = Symbol[]; qspans = UnitRange{Int}[]
    # inviscid: bridges of the zeros of N², treated where their anchor cells converge; the nodes near a treated zero
    # skip the node test (not the ends of a run, whose rows link to the next piece)
    zall = any(isinv, 1:N) ? zero_bridges(fs, ch, specs[:inviscid], opt) : Any[]
    bridges = [zb for zb in zall if zb.conv <= opt.tol]
    interior(i) = 1 < i < N && !fg.link[i-1] && !fg.link[i] && t[i-1] === t[i] === t[i+1]
    # (with its stretch, without a node test)
    nforced = 0; forced = falses(N)
    for i in 1:N
        (isinv(i) && !slaved[i] && interior(i)) || continue
        any(zb -> abs(fg.r[i] - zb.r0) <= opt.band * zb.w, bridges) || continue
        forced[i] = true; nforced += 1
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
    icache = Dict{Int,Any}()
    icell(i) = get!(() -> inviscid_cell_slaving(fs, A, i, ch, specs[:inviscid], bridges, opt;
                                                scr = sscr[(:inviscid, :quartet)]), icache, i)
    tick!(timer, :slaving, t0); t0 = time_ns()

    # ---- outputs and scratch
    # Cu[i], Du[i]: rows of gap i in block row i (on nodes i, i+1); Cl[i], Dl[i]: rows in block row i+1
    Cu = Vector{Matrix{ComplexF64}}(undef, N - 1); Du = similar(Cu); Cl = similar(Cu); Dl = similar(Cu)
    nfast = zeros(Int, N - 1)                         # fast modes of a fitted cell, 0 otherwise
    cellinfo = Vector{GapCell}(undef, N - 1)          # per gap: its kind, with the data of its heating and midpoint
    emb = Vector{Any}(nothing, N)                     # per slaved node: full state = emb * reduced state
    Mmax = maximum(size(a, 1) for a in A)
    Xm = wzeros(work, Mmax, Mmax); P1 = wmat(work, Mmax, Mmax); P2 = wmat(work, Mmax, Mmax)
    isc = inviscid_scratch(fs, ch)

    inner(j) = 1 < j < N && fg.piece[j-1] == fg.piece[j] == fg.piece[j+1] && !fg.link[j-1] && !fg.link[j] &&
               Hn[j] !== nothing && ratio[j] <= opt.inner
    # slaving data at the nodes and the midpoint of cell i -> i+1 (`stretch_converge`: the derivative of each iterate
    # from the quadratic through a, m, b, so that the terms in the derivatives of the corrections are kept)
    function cell_slaving(i)
        P = fs.pieces[fg.piece[i+1]]
        P.cls in (:inviscid, :gas) && return icell(i)
        ss = nspec[i]; sb = nscr[i]
        rm = 0.5 * (fg.r[i] + fg.r[i+1]); h = x[i+1] - x[i]
        Mf = size(A[i], 1); Mr = length(ss.slow); Fn = length(ss.fast)
        Am = node_matrix!(view(Xm, 1:Mf, 1:Mf), material_at(m, rm, P), rm, P.cls, ωs, ch, sc; kw...)
        pa, pm, pb = pts[i], GPoint(Am, ss; work = work), pts[i+1]
        if inner(i) && inner(i + 1)
            # both nodes inside the piece with a negligible second correction: their maps from the node pass
            # (derivative through the neighbouring nodes, the profile being smooth there), one step at the midpoint
            Ha, Hb = Hn[i], Hn[i+1]
            sb.D[2] .= (pb.H0 .- pa.H0) ./ h
            Hm = fstep(pm, pm.H0, sb.D[2]; out = wmat(work, Fn, Mr), scratch = sb.HA)
            B(p, H) = greduced!(wmat(work, Mr, Mr), p, ss, H)
            all(isfinite, Hm) && return (Ha = Ha, Ba = B(pa, Ha), Hm = Hm, Bm = B(pm, Hm), Hb = Hb, Bb = B(pb, Hb),
                                         h = h, pa = pa, pm = pm, pb = pb, ss = ss, conv = 0.0,
                                         vars = (NOVARS, NOVARS, NOVARS))
        end
        # iterated until its reduced matrices settle; their change is the cell's test
        (Ha, Hm, Hb), Bn, conv = stretch_converge((pa, pm, pb), (pa.H0, pm.H0, pb.H0), h, ss, opt; scr = sb)
        Ha, Hm, Hb = (copyto!(wmat(work, Fn, Mr), X) for X in (Ha, Hm, Hb))
        Ba, Bm, Bb = (copyto!(wmat(work, Mr, Mr), X) for X in Bn)
        return (Ha = Ha, Ba = Ba, Hm = Hm, Bm = Bm, Hb = Hb, Bb = Bb, h = h, pa = pa, pm = pm, pb = pb, ss = ss,
                conv = conv, vars = (NOVARS, NOVARS, NOVARS))
    end
    # each cell's slaving data once (end cells may be written more than once)
    scache = Dict{Int,Any}()
    scell(i) = get!(() -> cell_slaving(i), scache, i)
    # the stretches of run lo:hi with set s and the number of splits (at the first failing node or inner cell)
    function run_stretches(lo, hi, c, s)
        ss = sspecs[(c, s)]; sb = sscr[(c, s)]
        setp(i) = pts[i] === nothing && (pts[i] = GPoint(A[i], ss; work = work); nspec[i] = ss; nscr[i] = sb)
        cok = Dict{Int,Bool}(); nok = Dict{Int,Bool}()
        cellok(i) = get!(() -> (cl = scell(i); cl.conv <= opt.tol && resolved(cl, opt.resolve)), cok, i)
        nodeok(i) = get!(nok, i) do
            forced[i] && return true
            Hn[i], ratio[i], okn = node_test(i, pts[i], pts[i-1], pts[i+1], sb)
            return okn
        end
        segs = [(lo + 1, hi - 1)]; out = UnitRange{Int}[]; nsplit = 0
        while !isempty(segs)
            a, b = popfirst!(segs)
            a <= b || continue
            setp(a - 1); setp(a)
            while a <= b && !(decays(a - 1) && cellok(a - 1))
                a += 1; setp(a)
            end
            setp(b + 1); setp(b)
            while b >= a && !(decays(b) && cellok(b))
                b -= 1; setp(b)
            end
            a <= b || continue
            foreach(setp, a:b)
            j = findfirst(i -> !nodeok(i), a:b)
            gap = j === nothing ? nothing : (a + j - 1):(a + j - 1)
            if gap === nothing
                j = findfirst(i -> !cellok(i), a:b-1)
                gap = j === nothing ? nothing : (a + j - 1):(a + j)
            end
            if gap === nothing
                push!(out, a:b)
            else
                push!(segs, (a, first(gap) - 1), (last(gap) + 1, b)); nsplit += 1
            end
        end
        return sort!(out, by = first), nsplit
    end
    # each run takes the first set whose stretches need no split, else the set that slaves the most nodes, the first on
    # a tie
    for c in slave_classes, run in class_runs(fs, c)
        length(run) > 2 || continue
        lo, hi = first(run), last(run)
        function reset!()
            slaved[run] .= false; Hn[run] .= nothing
            # (the inviscid points carry the density slope and are kept)
            c === :inviscid || (pts[run] .= nothing; nspec[run] .= nothing; nscr[run] .= nothing)
            foreach(i -> delete!(scache, i), lo:hi-1); foreach(i -> delete!(lre, i), run)
        end
        cand = Tuple{Symbol,Int}[]; chosen = nothing; sl_ = sets(c)
        for (k, s) in enumerate(sl_)
            st, nsplit = run_stretches(lo, hi, c, s)
            n = sum(length, st; init = 0)
            if (nsplit == 0 && n > 0) || (k == length(sl_) && n > 0 && all(x -> n > x[2], cand))
                chosen = (s, st); break
            end
            push!(cand, (s, n)); reset!()
        end
        if chosen === nothing && !isempty(cand) && maximum(last, cand) > 0
            s = cand[argmax(last.(cand))][1]
            chosen = (s, first(run_stretches(lo, hi, c, s)))
        end
        if chosen === nothing
            push!(qruns, run); push!(qsets, :none); push!(qspans, 1:0)
        else
            for r in chosen[2]
                slaved[r] .= true; push!(qruns, run); push!(qsets, chosen[1]); push!(qspans, r)
            end
        end
    end

    # ---- the slaving data of the rows: the maps of each slaved range with its two end cells (`stretch_maps`); bridged
    # cells keep their own (pointwise) data
    knots = fs.material.p.knots
    rcache = Dict{Tuple{Int,Int},Any}(); mchange = 0.0; nkept = 0
    # the slaved range lo:hi of the slaved node(s) of cell i (within one run, so lo - 1 and hi + 1 are its full nodes)
    function slaved_range(i)
        j = slaved[i] ? i : i + 1
        lo = j; while slaved[lo-1] && !fg.link[lo-1]; lo -= 1; end
        hi = j; while slaved[hi+1] && !fg.link[hi]; hi += 1; end
        return lo, hi
    end
    # the cell data of a range: its cells' own maps (`scell`) when the maps of the range change by more than opt.tol in
    # their last round
    function range_cells(lo, hi)
        cells = lo-1:hi; K = length(cells)
        inv = t[lo] === :inviscid; ss = inv ? specs[:inviscid] : nspec[lo]; Mr = length(ss.slow)
        iscut(i) = any(z -> abs(z - fg.r[i]) <= 1e-9 * sc.R0, knots)
        nodept(i) = pts[i] !== nothing && nspec[i] === ss ? pts[i] : GPoint(A[i], ss; work = work)
        # the points: nodes and midpoints in order; a node inside the range has one point for both of its cells, a
        # knot (the profile's slope jumps) one for each side, and the knots split the range into segments
        X = Float64[]; G = Any[]; H = Any[]; fixed = Bool[]; seg = Int[]; ia = zeros(Int, K); im = similar(ia)
        ib = similar(ia)
        function point!(xp, g, h0, sg)
            push!(X, xp); push!(G, g); push!(H, copy(h0)); push!(fixed, false); push!(seg, sg)
            return length(X)
        end
        sg = 1
        for (q, i) in enumerate(cells)
            ci = scell(i); rm = 0.5 * (fg.r[i] + fg.r[i+1])
            if q > 1 && !iscut(i)
                ia[q] = ib[q-1]
                # inviscid: the shared node iterates with the mean of its two cells' matrices (their quadratic slopes)
                inv && (G[ia[q]] = GPoint(0.5 .* (icell(i - 1).pb.A .+ icell(i).pa.A), ss))
            else
                q > 1 && (sg += 1)
                ia[q] = point!(x[i], inv ? icell(i).pa : nodept(i), ci.Ha, sg)
            end
            P = fs.pieces[fg.piece[i+1]]
            im[q] = point!(0.5 * (x[i] + x[i+1]), inv ? icell(i).pm :
                           GPoint(node_matrix(material_at(m, rm, P), rm, P.cls, ωs, ch, sc; kw...), ss), ci.Hm, sg)
            ib[q] = point!(x[i+1], inv ? icell(i).pb : nodept(i + 1), ci.Hb, sg)
        end
        # bridged cells keep their pointwise maps, and the full nodes the maps of their end cells
        for (q, i) in enumerate(cells)
            inv && icell(i).pointwise || continue
            ci = icell(i); H[ia[q]] = copy(ci.Ha); H[im[q]] = copy(ci.Hm); H[ib[q]] = copy(ci.Hb)
            fixed[ia[q]] = fixed[im[q]] = fixed[ib[q]] = true
        end
        fixed[ia[1]] = fixed[ib[K]] = true
        # the derivative stencils inside each segment
        W = Vector{Tuple{UnitRange{Int},Vector{Float64}}}(undef, length(X))
        for g in 1:sg
            idx = findall(==(g), seg)
            for (k, (r, w)) in enumerate(stencil_weights(X[idx]))
                W[idx[k]] = (idx[first(r)]:idx[last(r)], w)
            end
        end
        H, B, change = stretch_maps(identity.(G), W, Matrix{ComplexF64}.(H), fixed, ss, opt)
        change <= opt.tol || (nkept += 1; return Dict{Int,Any}(i => scell(i) for i in cells))
        mchange = max(mchange, change)
        # a heated gas range: its particular fast states at the same points (gasheat.jl)
        heated = heat !== nothing && gas_node(fs, lo)
        check_arg(!heated || !any(i -> icell(i).pointwise, cells),
                  "slaved_gap_rows: a heated gas range next to a bridged zero of N² is not supported")
        gs = heated ? range_source(fs, heat, identity.(G), W, H, X, ss, ch) : nothing
        out = Dict{Int,Any}()
        for (q, i) in enumerate(cells)
            a, mi, b = ia[q], im[q], ib[q]
            if inv && icell(i).pointwise
                out[i] = icell(i)
            elseif inv
                ci = icell(i); rd(p, H) = greduced!(wmat(work, Mr, Mr), p, ss, H)
                out[i] = (Ha = H[a], Ba = rd(ci.pa, H[a]), Hm = H[mi], Bm = rd(ci.pm, H[mi]), Hb = H[b],
                          Bb = rd(ci.pb, H[b]), h = x[i+1] - x[i], pa = ci.pa, pm = ci.pm, pb = ci.pb, ss = ss,
                          conv = change, vars = ci.vars, bridged = 0, pointwise = false,
                          g = gs === nothing ? nothing : (gs[a], gs[mi], gs[b]))
            else
                out[i] = (Ha = H[a], Ba = B[a], Hm = H[mi], Bm = B[mi], Hb = H[b], Bb = B[b], h = x[i+1] - x[i],
                          pa = G[a], pm = G[mi], pb = G[b], ss = ss, conv = change, vars = (NOVARS, NOVARS, NOVARS))
            end
        end
        return out
    end
    rmaps(key) = get!(() -> range_cells(key...), rcache, key)
    rcell(i) = rmaps(slaved_range(i))[i]

    # ---- 2. end cells (one slaved and one full node)
    # decoupled cell i -> i+1 with a full node at a and/or b; nothing when it cannot be written
    function dec_cell(i)
        cd = rcell(i)
        ss = cd.ss; Mr = length(ss.slow)
        r = decoupled_cell(cd, cd.pa, cd.pm, cd.pb, ss, cd.h, view(P1, 1:Mr, 1:Mr), view(P2, 1:Mr, 1:Mr);
                           full_a = !slaved[i], full_b = !slaved[i+1], end_decay = end_decay,
                           layer_order = gas_node(fs, i + 1) ? 1 : layer_order)
        r === nothing && return r
        # the full node's columns act on its stored state
        cu, du, cl, dl, _ = r
        slaved[i] || (cell_rows!(cd.vars[1], cu); cell_rows!(cd.vars[1], cl))
        slaved[i+1] || (cell_rows!(cd.vars[3], du); cell_rows!(cd.vars[3], dl))
        return r
    end
    # end cells; a failure releases its slaved node, and the end cells of a range that changed are redone (its maps
    # change with it). Every slaved range has two end cells, so this also computes the maps of every range
    ends = Dict{Int,Any}(); endkey = Dict{Int,Tuple{Int,Int}}()
    while true
        failed = 0
        for i in 1:N-1
            endcell(i) || continue
            key = slaved_range(i)
            haskey(ends, i) && endkey[i] == key && continue
            r = dec_cell(i)
            if r === nothing
                failed = slaved[i+1] ? i + 1 : i
                break
            end
            ends[i] = r; endkey[i] = key
        end
        failed == 0 && break
        slaved[failed] = false
        release_short!()
        filter!(kv -> endcell(kv.first), ends)
    end
    # embeddings of the slaved nodes: the map of their range (inviscid: in the cell variables, below)
    embH = Vector{Any}(nothing, N)
    for i in 1:N
        slaved[i] || continue
        Ha = rcell(i).Ha
        isinv(i) ? (embH[i] = Ha) : (emb[i] = embedding(Ha, nspec[i].slow, nspec[i].fast; work = work))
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
            Cu[i], Du[i], Cl[i], Dl[i] = gap_link_rows(fs, i, ch)
            cellinfo[i] = LinkCell()
            continue
        end
        h = x[i+1] - x[i]
        P = fs.pieces[fg.piece[i+1]]
        if haskey(ends, i)
            Cu[i], Du[i], Cl[i], Dl[i], cellinfo[i] = ends[i]
        elseif slaved[i] && slaved[i+1]
            cd = rcell(i)
            ss = cd.ss; Mr = length(ss.slow)
            Cu[i], Du[i], Cl[i], Dl[i] = simpson_rows(cd.Ba, cd.Bm, cd.Bb, h, ss.up, view(P1, 1:Mr, 1:Mr),
                                                      view(P2, 1:Mr, 1:Mr); work = work)
            cellinfo[i] = SlavedCell(ss.cls, h, ss.slow, ss.fast, cd.Ha, cd.Hm, cd.Hb, cd.Ba, cd.Bm, cd.Bb, cd.vars)
        elseif P.cls === :gas
            Cu[i], Du[i], Cl[i], Dl[i] = gas_cell_rows(fs, A, i, ch)
            cellinfo[i] = GasCell()
        else
            M = size(A[i], 1)
            rm = 0.5 * (fg.r[i] + fg.r[i+1])
            mtm = material_at(m, rm, P)
            Am = node_matrix!(view(Xm, 1:M, 1:M), mtm, rm, P.cls, ωs, ch, sc; kw..., scratch = isc)
            if P.cls === :inviscid
                # in the cell variables (U, Phi, D, Psi~) with the cell's density slope (inviscid.jl)
                Cu[i], Du[i], Cl[i], Dl[i] = inviscid_cell_rows(fs, A, i, Am, ch, view(P1, 1:M, 1:M),
                                                                view(P2, 1:M, 1:M); mtm = mtm, work = work)
                cellinfo[i] = InviscidCell()
            else
                Cu[i], Du[i], Cl[i], Dl[i] = simpson_rows(A[i], Am, A[i+1], h, block_layout(P.cls, ch).upper,
                                                          view(P1, 1:M, 1:M), view(P2, 1:M, 1:M); work = work)
                cellinfo[i] = PlainCell()
            end
        end
        # a slaved or end cell of a heated gas: its particular states and sources (gasheat.jl)
        (heat !== nothing && gas_node(fs, i + 1) && cellinfo[i] isa Union{SlavedCell,EndCell}) &&
            (cellinfo[i] = heated_cell(fs, heat, cellinfo[i], rcell(i), i, ch))
    end
    for i in 1:N
        (slaved[i] && isinv(i)) || continue
        E = stored_embedding!(point_vars(:inviscid, fs.mat[i], ch, sc),
                              embedding(embH[i], specs[:inviscid].slow, specs[:inviscid].fast))
        # a heated gas node: plus its particular state, from the cell above it
        c = cellinfo[i]
        emb[i] = c isa HeatedCell ? AffineEmbedding(E, tostored(c.cell.vars[1], c.ys[1])) : E
    end
    qsh = [isshear(t[first(r)]) for r in qruns]
    tick!(timer, :cells, t0)
    return Cu, Du, Cl, Dl, nfast, cellinfo, emb,
           (slaved = slaved, ratio = ratio, slow = [s === nothing ? nothing : s.slow for s in nspec],
            nends = length(ends), nforced = nforced, map_change = mchange, cell_maps = nkept,
            ntreated = length(bridges), zeros = zall, convs = Dict(i => v.conv for (i, v) in icache),
            sconvs = Dict(i => v.conv for (i, v) in scache if v.ss.cls !== :inviscid),
            shear_runs = qruns[qsh], shear_sets = qsets[qsh], shear_spans = qspans[qsh],
            stretch_runs = qruns, stretch_sets = qsets, stretch_spans = qspans,
            nbridged = count(v -> v.bridged > 0, values(icache)), npointwise = count(v -> v.pointwise, values(icache)))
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

Value of the decoupled cell i at its midpoint (stored state): the Hermite-Simpson stage value of x^ on the slow
manifold, plus each layer of a full node at half the cell (fibre map M of that node, H of the midpoint), formed in the
cell variables (`inf.vars`).
"""
function decoupled_stage(sol, i::Int, inf)
    slow, fast = inf.slow, inf.fast; h = inf.h
    xa, zta = decoupled_node(tocell(inf.vars[1], sol.z[i]), inf.ea, slow, fast)
    xb, ztb = decoupled_node(tocell(inf.vars[3], sol.z[i+1]), inf.eb, slow, fast)
    xm = 0.5 .* (xa .+ xb) .+ (h / 8) .* (inf.Ba * xa .- inf.Bb * xb)
    z = embed_state(inf.Hm, xm, slow, fast)
    for (e, zt, sg) in ((inf.ea, zta, 1), (inf.eb, ztb, -1))
        e === nothing && continue
        w = e.D .* (e.Q1 * (exp(e.T11 .* (sg * h / 2)) * (e.Q1' * (zt ./ e.D))))
        Mw = e.M * w
        z[slow] .+= Mw; z[fast] .+= w .+ inf.Hm * Mw          # x = x^ + M z~, z = H x + z~
    end
    return tostored(inf.vars[2], z)
end

"""
    slaved_stage(sol, i, inf) -> non-dimensional full state

Value of the slaved cell i at its midpoint (stored state): Hermite-Simpson stage value of x, embedded with the
midpoint map, formed in the cell variables (`inf.vars`).
"""
function slaved_stage(sol, i::Int, inf)
    xa = tocell(inf.vars[1], sol.z[i])[inf.slow]; xb = tocell(inf.vars[3], sol.z[i+1])[inf.slow]
    xm = 0.5 .* (xa .+ xb) .+ (inf.h / 8) .* (inf.Ba * xa .- inf.Bb * xb)
    return tostored(inf.vars[2], embed_state(inf.Hm, xm, inf.slow, inf.fast))
end
