# Chains of degrees on one column (included in module Veitchii).
#
# A node may carry the states of several spherical-harmonic degrees at once (a chain), stacked block by block: block b
# holds the slots of the node class (`node_slots`) for degree `degrees[b]`, so a node of class cls carries
# M = K * length(node_slots(cls)) states for K degrees. Without rotation the blocks are uncoupled and the node matrix is
# block diagonal; a coupling between degrees (Coriolis, not in this version) would add off-diagonal blocks. Every row set that a single
# degree splits into an upper and a lower half (cells, links, core and surface rows) is split block by block, so each
# block keeps the halves of the single-degree recursion: the first half of the slots of every block forms the upper
# set. Splitting by row index over the whole stack instead would hand all equations of one degree to one node, i.e.
# shoot that degree across the column.

"""
    Chain(degrees, forced)
    Chain(n)

Spheroidal degrees carried by every node (`degrees`, in block order) and those forced by a unit tidal potential
(`forced`, a subset). `Chain(n)` is the single degree n, forced.
"""
struct Chain
    degrees::Vector{Int}
    forced::Vector{Int}
    function Chain(degrees::AbstractVector{<:Integer}, forced::AbstractVector{<:Integer})
        check_arg(!isempty(degrees), "Chain: no degree")
        check_arg(allunique(degrees), "Chain: repeated degree in $(degrees)")
        check_arg(all(>=(1), degrees), "Chain: degrees must be >= 1")
        check_arg(all(in(degrees), forced), "Chain: forced degrees $(forced) not all in $(degrees)")
        return new(collect(Int, degrees), collect(Int, forced))
    end
end
Chain(n::Integer) = Chain([n], [n])
as_chain(n::Integer) = Chain(n)
as_chain(c::Chain) = c
nblocks(ch::Chain) = length(ch.degrees)

"""
    block_layout(cls, ch) -> (offs, Mb, M, upper, lower)

Layout of a node of class `cls` carrying the chain `ch`: block offsets, block size, node size, and the upper and lower
row sets (first and second half of the slots of every block).
"""
function block_layout(cls::Symbol, ch::Chain)
    Mb = length(node_slots(cls)); K = nblocks(ch)
    offs = [(b - 1) * Mb for b in 1:K]
    upper = reduce(vcat, [o .+ (1:Mb÷2) for o in offs])
    lower = reduce(vcat, [o .+ (Mb÷2+1:Mb) for o in offs])
    return (offs = offs, Mb = Mb, M = K * Mb, upper = upper, lower = lower)
end

# block-diagonal matrix of the blocks `Bs` (rectangular blocks allowed)
function blockdiag(Bs::AbstractVector)
    nr = sum(size(B, 1) for B in Bs); nc = sum(size(B, 2) for B in Bs)
    X = zeros(ComplexF64, nr, nc)
    r = 0; c = 0
    for B in Bs
        X[r+1:r+size(B, 1), c+1:c+size(B, 2)] .= B
        r += size(B, 1); c += size(B, 2)
    end
    return X
end

"""
    node_matrix(mt, r, cls, ωs, ch::Chain, sc; inertial_terms) -> Matrix{ComplexF64}

Motion matrix of a chain node: the single-degree matrices of every degree of `ch` on the diagonal (no coupling
between degrees without rotation).
"""
function node_matrix(mt::MaterialAt, r::Real, cls::Symbol, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool)
    nblocks(ch) == 1 && return node_matrix(mt, r, cls, ωs, ch.degrees[1], sc; inertial_terms = inertial_terms)
    M = block_layout(cls, ch).M
    return node_matrix!(zeros(ComplexF64, M, M), mt, r, cls, ωs, ch, sc; inertial_terms = inertial_terms)
end

# the same written into X (at least M x M; the leading M x M block is set, the rest untouched)
function node_matrix!(X::AbstractMatrix, mt::MaterialAt, r::Real, cls::Symbol, ωs::Real, ch::Chain, sc::Scales;
                      inertial_terms::Bool)
    lay = block_layout(cls, ch); Mb = lay.Mb; M = lay.M
    fill!(view(X, 1:M, 1:M), 0)
    for (b, l) in enumerate(ch.degrees)
        o = (b - 1) * Mb
        X[o+1:o+Mb, o+1:o+Mb] .= node_matrix(mt, r, cls, ωs, l, sc; inertial_terms = inertial_terms)
    end
    return X
end

"""
    link_rows(lo, hi, ch; slip, pores) -> (Cu, Du, Cl, Dl)

Interface link of a chain: the single-degree link of every block (the interface conditions do not depend on the
degree), rows stacked block by block.
"""
function link_rows(lo::Symbol, hi::Symbol, ch::Chain; slip::Symbol, pores::Symbol)
    nblocks(ch) == 1 && return link_rows(lo, hi; slip = slip, pores = pores)
    cu, du, cl, dl = link_rows(lo, hi; slip = slip, pores = pores)
    K = nblocks(ch)
    return (blockdiag(fill(cu, K)), blockdiag(fill(du, K)), blockdiag(fill(cl, K)), blockdiag(fill(dl, K)))
end
