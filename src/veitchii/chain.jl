# Chains of degrees on one column (included in module Veitchii).
#
# A node may carry the states of several spherical-harmonic degrees at once (a chain), stacked block by block: block b
# holds the slots of the node class (`node_slots`) for degree `degrees[b]`, so a node of class cls carries
# M = K * length(node_slots(cls)) states for K degrees, followed in a rotating chain by one toroidal block (W, T) per
# toroidal degree. Without rotation the blocks are uncoupled and the node matrix is block diagonal; the Coriolis force
# (coriolis.jl) only adds off-diagonal blocks. Every row set that a single degree splits into an upper and a lower
# half (cells, links, core and surface rows) is split block by block, so each
# block keeps the halves of the single-degree recursion: the first half of the slots of every block forms the upper
# set. Splitting by row index over the whole stack instead would hand all equations of one degree to one node, i.e.
# shoot that degree across the column.

"""
    Chain(degrees, forced; tdeg=Int[], Ω=0.0, m=0, full=true, cor_classes=Symbol[])
    Chain(n)

Degrees carried by every node: the spheroidal `degrees` (in block order), those forced by a unit tidal potential
(`forced`, a subset), and for a rotating column the toroidal degrees `tdeg` (blocks W, T after the spheroidal ones),
the spin rate Ω [rad/s], the order m, the full (`full = true`) or traditional Coriolis force, and the node classes
that feel it (`cor_classes`, empty for all). The column can also switch the force off per region (`coriolis_off` of
`face_spec`, carried by the node material); a node feels it where both allow. `Chain(n)` is the single degree n,
forced, without rotation; `rotating_chain` builds the chain of one forced mode.
"""
struct Chain
    degrees::Vector{Int}
    forced::Vector{Int}
    tdeg::Vector{Int}
    Ω::Float64
    m::Int
    full::Bool
    cor_classes::Vector{Symbol}
    function Chain(degrees::AbstractVector{<:Integer}, forced::AbstractVector{<:Integer};
                   tdeg::AbstractVector{<:Integer} = Int[], Ω::Real = 0.0, m::Integer = 0, full::Bool = true,
                   cor_classes::AbstractVector{Symbol} = Symbol[])
        # the messages are built only when a check fails (a chain is built at every node of some stages)
        bad(msg) = throw(ArgumentError(msg))
        isempty(degrees) && bad("Chain: no degree")
        allunique(degrees) || bad("Chain: repeated degree in $(degrees)")
        all(>=(1), degrees) || bad("Chain: degrees must be >= 1")
        all(in(degrees), forced) || bad("Chain: forced degrees $(forced) not all in $(degrees)")
        allunique(tdeg) && all(>=(1), tdeg) || bad("Chain: toroidal degrees must be distinct and >= 1")
        isfinite(Ω) || bad("Chain: Ω = $Ω must be finite")
        m >= 0 && all(>=(m), degrees) && all(>=(m), tdeg) || bad("Chain: every degree must be >= the order m = $m")
        foreach(c -> check_option("Chain", "cor_classes", c, (:solid, :mush, :fluid, :inviscid)), cor_classes)
        return new(collect(Int, degrees), collect(Int, forced), collect(Int, tdeg), Float64(Ω), Int(m), full,
                   collect(Symbol, cor_classes))
    end
end
Chain(n::Integer) = Chain([n], [n])
ntor(ch::Chain) = length(ch.tdeg)
rotating(ch::Chain) = ch.Ω != 0
# a single spheroidal degree: the plain single-degree matrices and rows
single(ch::Chain) = nblocks(ch) == 1 && ntor(ch) == 0
# whether nodes of class cls carry the Coriolis terms of the chain (an inviscid node also where the fluid does)
coriolis_at(ch::Chain, cls::Symbol) = rotating(ch) && (isempty(ch.cor_classes) || cls in ch.cor_classes ||
                                                      (cls === :inviscid && :fluid in ch.cor_classes))
as_chain(n::Integer) = Chain(n)
as_chain(c::Chain) = c
nblocks(ch::Chain) = length(ch.degrees)

"""
    with_forced(ch, forced) -> Chain

The chain `ch` with the unit-forced degrees `forced` instead of its own (`Int[]` for a solve under heating alone).
"""
with_forced(ch::Chain, forced::AbstractVector{<:Integer}) =
    Chain(ch.degrees, forced; tdeg = ch.tdeg, Ω = ch.Ω, m = ch.m, full = ch.full, cor_classes = ch.cor_classes)

"""
    block_layout(cls, ch) -> (offs, Mb, M, upper, lower, toffs)

Layout of a node of class `cls` carrying the chain `ch`: spheroidal block offsets, block size, node size, the upper
and lower row sets (first and second half of the slots of every block; W of a toroidal block upper, T lower), and the
toroidal block offsets. It depends on the class and the numbers of spheroidal and toroidal blocks only and is built
once per such triple (`LAYOUTS`); the vectors are shared, so callers do not modify them.
"""
block_layout(cls::Symbol, ch::Chain) = cached_layout(cls, nblocks(ch), cls === :inviscid ? 0 : ntor(ch))

const Layout = NamedTuple{(:offs, :Mb, :M, :upper, :lower, :toffs),
                          Tuple{Vector{Int},Int,Int,Vector{Int},Vector{Int},Vector{Int}}}
const LAYOUTS = Dict{Tuple{Symbol,Int,Int},Layout}()
const LAYOUTS_LOCK = ReentrantLock()

function cached_layout(cls::Symbol, K::Int, KT::Int)
    lock(LAYOUTS_LOCK)
    try
        return get!(() -> make_layout(cls, K, KT), LAYOUTS, (cls, K, KT))
    finally
        unlock(LAYOUTS_LOCK)
    end
end

function make_layout(cls::Symbol, K::Int, KT::Int)::Layout
    # Mb slots per spheroidal block (6 solid and fluid, 8 mush with pore pressure and flux, 4 inviscid), K spheroidal,
    # KT toroidal (none on an inviscid node: W follows from the other states)
    Mb = length(node_slots(cls))
    # state vector: [S block 1 | ... | S block K | (W, T) 1 | ... | (W, T) KT], offsets are 0-based
    offs = [(b - 1) * Mb for b in 1:K]
    toffs = [K * Mb + 2(t - 1) for t in 1:KT]
    # rows split per block, never over the whole stack: first half of each S block and W upper, the rest lower
    upper = vcat(reduce(vcat, [o .+ (1:Mb÷2) for o in offs]), [o + 1 for o in toffs])
    lower = vcat(reduce(vcat, [o .+ (Mb÷2+1:Mb) for o in offs]), [o + 2 for o in toffs])
    return (offs = offs, Mb = Mb, M = K * Mb + 2KT, upper = upper, lower = lower, toffs = toffs)
end

# block-diagonal matrix of the blocks `Bs` (rectangular blocks allowed)
function blockdiag(Bs::AbstractVector)
    nr = sum(size(B, 1) for B in Bs); nc = sum(size(B, 2) for B in Bs)
    X = zeros(ComplexF64, nr, nc)
    r = 0; c = 0                                          # top-left corner of the next block, 0-based
    for B in Bs
        # blocks may be rectangular (link rows: half the slots by all the slots), so rows and columns advance apart
        X[r+1:r+size(B, 1), c+1:c+size(B, 2)] .= B
        r += size(B, 1); c += size(B, 2)
    end
    return X
end

"""
    node_matrix(mt, r, cls, ωs, ch::Chain, sc; inertial_terms) -> Matrix{ComplexF64}

Motion matrix of a chain node: the single-degree matrices of every spheroidal and toroidal degree of `ch` on the
diagonal, plus the Coriolis coupling of a rotating chain (`coriolis!`, in the classes of `coriolis_at` and where the
material allows it, `mt.cor`).
"""
function node_matrix(mt::MaterialAt, r::Real, cls::Symbol, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool,
                     work = nothing, scratch = nothing)
    if single(ch)
        # an inviscid node of a single degree with the scratch of its stage (copied: the scratch is reused)
        cls === :inviscid && scratch !== nothing &&
            return copy(inviscid_parts!(scratch, mt, r, ωs, ch, sc; inertial_terms = inertial_terms).A)
        return node_matrix(mt, r, cls, ωs, ch.degrees[1], sc; inertial_terms = inertial_terms)
    end
    M = block_layout(cls, ch).M
    return node_matrix!(wzeros(work, M, M), mt, r, cls, ωs, ch, sc; inertial_terms = inertial_terms, scratch = scratch)
end

# the same written into X (at least M x M; the leading M x M block is set, the rest untouched); an inviscid node of a
# chain with the scratch `scratch` (`InviscidScratch`) when given
function node_matrix!(X::AbstractMatrix, mt::MaterialAt, r::Real, cls::Symbol, ωs::Real, ch::Chain, sc::Scales;
                      inertial_terms::Bool, scratch = nothing)
    cls === :inviscid && return inviscid_matrix!(X, mt, r, ωs, ch, sc; inertial_terms = inertial_terms,
                                                 scratch = scratch)
    lay = block_layout(cls, ch); Mb = lay.Mb; M = lay.M
    fill!(view(X, 1:M, 1:M), 0)                           # X is reused scratch: clear the old off-diagonal blocks
    # diagonal: the single-degree spheroidal matrix of every degree (Mb x Mb) ...
    for (b, l) in enumerate(ch.degrees)
        o = lay.offs[b]
        X[o+1:o+Mb, o+1:o+Mb] .= node_matrix(mt, r, cls, ωs, l, sc; inertial_terms = inertial_terms)
    end
    # ... and the toroidal matrix of every toroidal degree (2 x 2)
    for (t, l) in enumerate(ch.tdeg)
        o = lay.toffs[t]
        X[o+1:o+2, o+1:o+2] .= toroidal_matrix(mt, r, l, ωs, sc)
    end
    # off-diagonal and m-dependent diagonal terms of the Coriolis force (none without rotation or in a piece without)
    coriolis_at(ch, cls) && mt.cor && coriolis!(X, mt, cls, ωs, ch, sc, lay)
    return X
end

"""
    link_rows(lo, hi, ch; slip, pores) -> (Cu, Du, Cl, Dl)

Interface link of a chain: the single-degree link of every spheroidal block (the interface conditions do not depend
on the degree) and the toroidal link of every toroidal block (`toroidal_link`), rows stacked block by block.
"""
function link_rows(lo::Symbol, hi::Symbol, ch::Chain; slip::Symbol, pores::Symbol)
    single(ch) && return link_rows(lo, hi; slip = slip, pores = pores)
    # C acts on the lower node (class lo), D on the upper node (class hi); u/l are the upper and lower row halves
    cu, du, cl, dl = link_rows(lo, hi; slip = slip, pores = pores)
    K = nblocks(ch); KT = ntor(ch)
    tu, tdu, tl, tdl = toroidal_link(lo, hi; slip = slip)
    # same S rows for every degree, then the toroidal rows; block order matches `block_layout` on both nodes
    return (blockdiag(vcat(fill(cu, K), fill(tu, KT))), blockdiag(vcat(fill(du, K), fill(tdu, KT))),
            blockdiag(vcat(fill(cl, K), fill(tl, KT))), blockdiag(vcat(fill(dl, K), fill(tdl, KT))))
end
