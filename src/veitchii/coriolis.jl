# Rotating column: toroidal blocks and the Coriolis force (included in module Veitchii).
#
# At fixed order m a forcing degree n_f couples, through the Coriolis force 2 i σ ρ Ω z × u, to the spheroidal degrees
# of its parity and the toroidal degrees of the other parity (S2, T3, S4, T5, ... for m = n_f = 2). The node state is
# the spheroidal blocks of `node_slots` followed by toroidal blocks (W, T) (`block_layout`); the node matrix is the
# block diagonal of the single-degree matrices and of
#
#   A_T = [ 1/r                                1/μ  ]
#         [ (n-1)(n+2) μ / r^2 - ρ σ σ*       -3/r  ]     (σ* = σ - i σ_R in the dragged region),
#
# plus 2 i σ ρ Ω times the projections of z × u on the basis P_n = r Y, B_n = ∇₁Y, C_n = -r × ∇₁Y, placed in the
# momentum rows X (radial), Y and T (tangential, divided by n(n+1), the norm of B_n and C_n). `full = false` keeps the
# traditional subset (drops the radial row and the U columns). The relative melt flow of a mush feels no Coriolis
# force. Toroidal interfaces follow the spheroidal slip condition: with free slip, T = 0 on both sides of a fluid face
# with a solid or mush (W free), continuity of W and T elsewhere. T = 0 on the mantle side of the core and at the
# surface.

q_coeff(n::Int, m::Int) = n < m ? 0.0 : sqrt((n^2 - m^2) / (4n^2 - 1))

"""
    rotating_chain(nf, m, nmax; Ω, full=true, cor_classes=Symbol[]) -> Chain

Chain of the forced mode (nf, m) in a body spinning at Ω [rad/s]: spheroidal degrees of the parity of `nf` and
toroidal degrees of the other parity, from max(m, 1) to `nmax`, forced at `nf` (the n = 0 radial system of m = 0
with the full force is not included). `full = false` gives the traditional approximation.
"""
function rotating_chain(nf::Int, m::Int, nmax::Int; Ω::Real, full::Bool = true,
                        cor_classes::AbstractVector{Symbol} = Symbol[])
    check_arg(nmax >= nf, "rotating_chain: nmax = $nmax below the forcing degree $nf")
    lo = max(m, 1)
    S = [n for n in lo:nmax if iseven(n - nf)]; T = [n for n in lo:nmax if isodd(n - nf)]
    return Chain(S, [nf]; tdeg = T, Ω = Ω, m = m, full = full, cor_classes = cor_classes)
end

# non-dimensional toroidal matrix of degree n at radius r (the frame modulus in a mush, the melt modulus in a fluid)
function toroidal_matrix(mt::MaterialAt, r::Real, n::Int, ωs::Real, sc::Scales)
    rs = r / sc.R0; ρs = mt.ρ / sc.ρ0; μs = mt.μ / sc.μ0; σd = mt.σR / sc.ω0
    return ComplexF64[1/rs 1/μs; (n - 1) * (n + 2) * μs / rs^2 - ρs * ωs * (ωs - 1im * σd) -3/rs]
end

# toroidal rows of a link between classes lo and hi (Cu, Du upper row on the lower node's block row; Cl, Dl lower)
function toroidal_link(lo::Symbol, hi::Symbol; slip::Symbol = :freeslip)
    if lo === :inviscid || hi === :inviscid
        # an inviscid node has no toroidal state: no traction on the other side (T = 0), nothing on its own
        nl = lo === :inviscid ? 0 : 2; nh = hi === :inviscid ? 0 : 2
        tu = zeros(ComplexF64, nl ÷ 2, nl); tdu = zeros(ComplexF64, nl ÷ 2, nh)
        tl = zeros(ComplexF64, nh ÷ 2, nl); tdl = zeros(ComplexF64, nh ÷ 2, nh)
        nl > 0 && (tu[1, 2] = 1)
        nh > 0 && (tdl[1, 2] = 1)
        return tu, tdu, tl, tdl
    end
    if slip === :freeslip && (lo === :fluid) != (hi === :fluid)
        # free slip: T- = 0 (upper), T+ = 0 (lower); W free on both sides
        return ComplexF64[0 1], zeros(ComplexF64, 1, 2), zeros(ComplexF64, 1, 2), ComplexF64[0 1]
    end
    # continuity of W (upper) and T (lower): y- - y+ = 0
    return ComplexF64[1 0], ComplexF64[-1 0], ComplexF64[0 1], ComplexF64[0 -1]
end

const CORIOLIS_TV_SIGN = Ref(1.0)          # sign of the T <- V coupling; -1 breaks the anti-Hermitian form (tests)

"""
    coriolis!(X, mt, cls, ωs, ch, sc, lay)

Add 2 i σ ρ Ω K (non-dimensional) to the node matrix X of a rotating chain: rows X_n, Y_n of the spheroidal blocks
and T_n of the toroidal blocks, columns U, V of the spheroidal and W of the toroidal blocks of the same or the
neighbouring degrees in the chain.
"""
function coriolis!(X::AbstractMatrix, mt::MaterialAt, cls::Symbol, ωs::Real, ch::Chain, sc::Scales, lay)
    # prefactor 2 i σ ρ Ω in the scales of the column (ωs = σ / ω0)
    c = 2im * ωs * (mt.ρ / sc.ρ0) * (ch.Ω / sc.ω0)
    # NT = 0 (traditional) drops every term with the radial row X or a radial column U
    m = ch.m; NT = ch.full ? 1.0 : 0.0
    sl = node_slots(cls)
    loc(s) = findfirst(==(s), sl)
    jU, jV, jX, jY = loc(SU), loc(SV), loc(SX), loc(SY)                     # slot positions within a block
    Sidx = Dict(n => lay.offs[b] for (b, n) in enumerate(ch.degrees))       # offset of the S block of degree n
    Tidx = Dict(n => lay.toffs[t] for (t, n) in enumerate(ch.tdeg))         # offset of the T block of degree n
    add!(row, col, v) = (X[row, col] += c * v)
    # spheroidal rows: X (radial momentum) and Y (tangential, projected on ∇₁Y, hence / L)
    for (n, o) in Sidx
        L = n * (n + 1); qn = q_coeff(n, m); qn1 = q_coeff(n + 1, m)
        # same degree: terms proportional to m (none for m = 0)
        add!(o + jX, o + jV, -1im * m * NT)
        add!(o + jY, o + jV, -1im * m / L)
        add!(o + jY, o + jU, -1im * m * NT / L)
        # neighbouring toroidal degrees n - 1 and n + 1 (weights q_n, q_{n+1}), column W (slot 1)
        if haskey(Tidx, n - 1)
            add!(o + jX, Tidx[n-1] + 1, NT * (n - 1) * qn)
            add!(o + jY, Tidx[n-1] + 1, (n - 1) * (n + 1) * qn / L)
        end
        if haskey(Tidx, n + 1)
            add!(o + jX, Tidx[n+1] + 1, -NT * (n + 2) * qn1)
            add!(o + jY, Tidx[n+1] + 1, n * (n + 2) * qn1 / L)
        end
    end
    # toroidal rows: T (slot 2, tangential, projected on C_n, hence / L)
    for (n, o) in Tidx
        L = n * (n + 1); qn = q_coeff(n, m); qn1 = q_coeff(n + 1, m)
        # same degree: W couples to itself through m
        add!(o + 2, o + 1, -1im * m / L)
        # neighbouring spheroidal degrees n - 1 and n + 1: tangential V always, radial U only with the full force
        if haskey(Sidx, n - 1)
            add!(o + 2, Sidx[n-1] + jV, -CORIOLIS_TV_SIGN[] * (n - 1) * (n + 1) * qn / L)
            add!(o + 2, Sidx[n-1] + jU, NT * (n + 1) * qn / L)
        end
        if haskey(Sidx, n + 1)
            add!(o + 2, Sidx[n+1] + jV, -CORIOLIS_TV_SIGN[] * n * (n + 2) * qn1 / L)
            add!(o + 2, Sidx[n+1] + jU, -NT * n * qn1 / L)
        end
    end
    return X
end
