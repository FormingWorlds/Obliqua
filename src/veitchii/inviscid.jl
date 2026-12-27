# Inviscid fluid nodes (included in module Veitchii).
#
# A fluid without shear stress (μ = 0): Y = 0 in every spheroidal block and T = 0 in every toroidal block, so the
# tangential momentum rows are algebraic. They give V of every spheroidal and W of every toroidal degree from the node
# state through inertia, drag and, in a rotating chain, the Coriolis force; the node keeps four states per spheroidal
# degree and none per toroidal degree. Faces with other classes are free slip.
# The viscous shear layers of the fluid class (thickness about (η / ρ σ)^1/2, 0.3 m at 1e-2 Pa s and 1e-5 rad/s) are
# absent.
# The tangential rows need inertia or drag: without either a static fluid's V is not set by the momentum balance.
#
# A node stores (U, Phi, D, Psi) per spheroidal degree with the dynamic pressure D = ρgU - X - ρΦ in the slot of X, and
# cells use Psi~ = Psi + 4πGρU: every large entry (B = n(n+1) / (r² ρ s*)) then multiplies D alone, which keeps its
# precision at low frequency (docs: reference/veitchii.md, "Dynamic pressure state").

# fluid chain layout: kept states (U, Phi, X, Psi of every S block), eliminated ones (V of every S block, W of every
# T block) and the algebraic rows (Y of every S block, T of every T block)
function inviscid_index(ch::Chain)
    lay = block_layout(:fluid, ch)
    kept = reduce(vcat, [o .+ [1, 3, 4, 6] for o in lay.offs])
    el = vcat([o + 2 for o in lay.offs], [o + 1 for o in lay.toffs])
    al = vcat([o + 5 for o in lay.offs], [o + 2 for o in lay.toffs])
    return kept, el, al
end

"""
    InviscidScratch(ch; cells=true)

Scratch of `inviscid_parts!` for the inviscid nodes of chain `ch`: the fluid chain matrix and its Coriolis part, the
blocks of the tangential rows, the node matrix A and the map E, and (`cells`) three node-size matrices for the stage
values of the cells. One per stage call, reused at every node.
"""
struct InviscidScratch
    F::Matrix{ComplexF64}
    Fc::Matrix{ComplexF64}
    Fae::Matrix{ComplexF64}
    Fak::Matrix{ComplexF64}
    Fke::Matrix{ComplexF64}
    A::Matrix{ComplexF64}
    E::Matrix{ComplexF64}
    P::Matrix{ComplexF64}
    Xa::Matrix{ComplexF64}
    Xm::Matrix{ComplexF64}
    Xb::Matrix{ComplexF64}
    el::Vector{Int}
    al::Vector{Int}
end
function InviscidScratch(ch::Chain; cells::Bool = true)
    Mf = block_layout(:fluid, ch).M; M4 = 4nblocks(ch)
    _, el, al = inviscid_index(ch)
    ne = length(el); nc = cells ? M4 : 0
    mk(m, n) = Matrix{ComplexF64}(undef, m, n)
    return InviscidScratch(mk(Mf, Mf), mk(Mf, Mf), mk(ne, ne), mk(ne, M4), mk(M4, ne), mk(M4, M4), mk(ne, M4),
                           mk(M4, M4), mk(nc, nc), mk(nc, nc), mk(nc, nc), el, al)
end

# scratch for the inviscid nodes of a chain on the grid of fs, or nothing (a single degree, or no inviscid node)
inviscid_scratch(fs, ch::Chain) = single(ch) || !any(==(:inviscid), fs.grid.types) ? nothing : InviscidScratch(ch)

# X := A \ X for a square A by the kernels of `\` (diagonal, triangular or LU solve), in place; A is overwritten
function ldiv_square!(A::Matrix{ComplexF64}, X::Matrix{ComplexF64})
    if istril(A)
        istriu(A) ? ldiv!(Diagonal(A), X) : ldiv!(LowerTriangular(A), X)
    elseif istriu(A)
        ldiv!(UpperTriangular(A), X)
    else
        ldiv!(lu!(A), X)
    end
    return X
end

"""
    inviscid_parts(mt, r, ωs, ch, sc; inertial_terms) -> (A, E)
    inviscid_parts!(S, mt, r, ωs, ch, sc; inertial_terms) -> (A, E)

Non-dimensional motion matrix A (4K x 4K, K spheroidal degrees) of an inviscid node in the cell variables
(U, Phi, D, Psi~) per spheroidal degree, at zero density slope (a cell adds its slope, `add_density_slope!`), and the
map E from the node state (U, Phi, D, Psi) to the tangential motion (V of every spheroidal degree, then W of every
toroidal degree). The U, Phi, D and Psi~ rows are written out, so that the cancellations of the terms of order
1 / (σ(σ + i σ_R)) are exact; the tangential rows, with their Coriolis terms, come from the fluid chain matrix at μ = 0.
`inviscid_parts!` writes them into the scratch `S` (`InviscidScratch`), valid until its next use.
"""
inviscid_parts(mt::MaterialAt, r::Real, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool) =
    inviscid_parts!(InviscidScratch(ch; cells = false), mt, r, ωs, ch, sc; inertial_terms = inertial_terms)
function inviscid_parts!(S::InviscidScratch, mt::MaterialAt, r::Real, ωs::Real, ch::Chain, sc::Scales;
                         inertial_terms::Bool)
    (inertial_terms || mt.σR > 0) ||
        throw(ArgumentError("inviscid node at r = $r without inertia or drag: its tangential motion is undetermined"))
    lay = block_layout(:fluid, ch)
    el, al = S.el, S.al
    F = fill!(S.F, 0)
    for (b, l) in enumerate(ch.degrees)
        o = lay.offs[b]
        F[o+1:o+6, o+1:o+6] .= node_matrix(mt, r, :fluid, ωs, l, sc; inertial_terms = inertial_terms)
    end
    for (t, l) in enumerate(ch.tdeg)
        o = lay.toffs[t]
        F[o+1:o+2, o+1:o+2] .= toroidal_matrix(mt, r, l, ωs, sc)
    end
    # the Coriolis terms alone (Fc), added to the tangential rows of F
    Fc = fill!(S.Fc, 0)
    coriolis_at(ch, :inviscid) && mt.cor && coriolis!(Fc, mt, :fluid, ωs, ch, sc, lay)
    Fae = S.Fae
    Fae .= view(F, al, el) .+ view(Fc, al, el)
    rs = r / sc.R0; ρ = mt.ρ / sc.ρ0; g = mt.g / sc.g0; Ks = mt.Ks / sc.μ0
    a = ρ * g; G4 = 4π * (G / sc.G0); c = G4 * ρ             # Psi~ = Psi + c U
    Q0 = a * ρ / Ks                                         # Q at zero density slope
    rad = ρ * ((inertial_terms ? ωs^2 : 0.0) - 1im * ωs * mt.σRr / sc.ω0)    # radial inertia and drag
    A = fill!(S.A, 0); Fke = fill!(S.Fke, 0); Fak = fill!(S.Fak, 0)
    for (b, n) in enumerate(ch.degrees)
        o = 4(b - 1); of = lay.offs[b]
        u, p, d, s = o + 1, o + 2, o + 3, o + 4
        A[u, u] = -2 / rs + a / Ks; A[u, p] = -ρ / Ks; A[u, d] = -1 / Ks
        A[p, p] = -(n + 1) / rs; A[p, s] = 1
        A[d, u] = g * Q0 + rad; A[d, p] = -Q0; A[d, d] = -a / Ks
        A[s, u] = G4 * Q0; A[s, p] = -c * ρ / Ks; A[s, d] = -c / Ks; A[s, s] = (n - 1) / rs
        # V enters the U row (continuity); the D row takes minus the radial Coriolis force on the tangential motion
        Fke[u, findfirst(==(of + 2), el)] = n * (n + 1) / rs
        Fke[d, :] .= .-view(Fc, of + 4, el)
        # tangential rows: D / r, and the tangential Coriolis force of the radial motion
        Fak[findfirst(==(of + 5), al), d] = 1 / rs
        Fak[:, u] .+= view(Fc, al, of + 1)
    end
    E = ldiv_square!(Fae, copyto!(S.E, Fak))
    E .= .-E
    A .+= mul!(S.P, Fke, E)
    return (A = A, E = E)
end

# the motion matrix written into X (leading block), as `node_matrix!`; with a scratch, without allocating
function inviscid_matrix!(X::AbstractMatrix, mt::MaterialAt, r::Real, ωs::Real, ch::Chain, sc::Scales;
                          inertial_terms::Bool, scratch = nothing)
    A = (scratch === nothing ? inviscid_parts(mt, r, ωs, ch, sc; inertial_terms = inertial_terms) :
         inviscid_parts!(scratch, mt, r, ωs, ch, sc; inertial_terms = inertial_terms)).A
    M = size(A, 1)
    X[1:M, 1:M] .= A
    return X
end

# non-dimensional density ρ, ρ g and 4πGρ of node material mt (the coefficients of the node and cell transforms)
function inviscid_coeffs(mt::MaterialAt, sc::Scales)
    ρ = mt.ρ / sc.ρ0
    return ρ, ρ * (mt.g / sc.g0), 4π * (G / sc.G0) * ρ
end

# add the density slope ρp (d ρ / d x, x = r / R0, non-dimensional) to the cell matrix A at a point of material mt:
# Q = ρp + ρ² g / K enters the D row as Q (g U - Phi) and the Psi~ row as 4πG Q U
function add_density_slope!(A::AbstractMatrix, ρp::Real, mt::MaterialAt, ch::Chain, sc::Scales)
    g = mt.g / sc.g0; G4 = 4π * (G / sc.G0)
    for b in 1:nblocks(ch)
        o = 4(b - 1)
        A[o+3, o+1] += g * ρp; A[o+3, o+2] -= ρp; A[o+4, o+1] += G4 * ρp
    end
    return A
end

# rows R acting on (U, Phi, X, Psi) of every spheroidal block, rewritten in place to act on the stored state
# (U, Phi, D, Psi): R T with X = a U - ρ Phi - D
function node_rows!(R::AbstractMatrix, mt::MaterialAt, ch::Chain, sc::Scales; offset::Int = 0)
    ρ, a, _ = inviscid_coeffs(mt, sc)
    for b in 1:nblocks(ch)
        o = offset + 4(b - 1)
        @views R[:, o+1] .+= a .* R[:, o+3]
        @views R[:, o+2] .-= ρ .* R[:, o+3]
        @views R[:, o+3] .*= -1
    end
    return R
end

# rows R acting on the cell variables (U, Phi, D, Psi~), rewritten in place to act on the stored state: R S with
# Psi~ = Psi + c U
function cell_rows!(R::AbstractMatrix, mt::MaterialAt, ch::Chain, sc::Scales)
    _, _, c = inviscid_coeffs(mt, sc)
    for b in 1:nblocks(ch)
        o = 4(b - 1)
        @views R[:, o+1] .+= c .* R[:, o+4]
    end
    return R
end

# (U, Phi, X, Psi) of every spheroidal block from the stored state z of an inviscid node of material mt
function inviscid_physical(z::AbstractVector, mt::MaterialAt, ch::Chain, sc::Scales)
    ρ, a, _ = inviscid_coeffs(mt, sc)
    y = copy(z)
    for b in 1:nblocks(ch)
        o = 4(b - 1)
        y[o+3] = a * z[o+1] - ρ * z[o+2] - z[o+3]
    end
    return y
end

# non-dimensional tangential motion (V per spheroidal, then W per toroidal degree) at inviscid node i of state z
function inviscid_tangential(fs, i::Int, z::AbstractVector, ch::Chain; scratch = nothing)
    args = (fs.mat[i], fs.grid.r[i], fs.σ / fs.scales.ω0, ch, fs.scales)
    pr = scratch === nothing ? inviscid_parts(args...; inertial_terms = fs.inertial_terms) :
         inviscid_parts!(scratch, args...; inertial_terms = fs.inertial_terms)
    return pr.E * z
end

# tangential motion of every inviscid node of the states z (nothing at the other nodes), with one scratch
function inviscid_tangentials(fs, z, ch::Chain)
    out = Vector{Union{Nothing,Vector{ComplexF64}}}(nothing, length(z))
    any(==(:inviscid), fs.grid.types) || return out
    S = single(ch) ? nothing : InviscidScratch(ch; cells = false)
    for i in eachindex(z)
        fs.grid.types[i] === :inviscid && (out[i] = inviscid_tangential(fs, i, z[i], ch; scratch = S))
    end
    return out
end

# energy flux into the sphere through node i (W per |U_T|^2, the units of the cell integrals of `face_heating`):
# (σ/2) r^2 Σ Im[X conj(U) + conj(Φ) Ψ / (4πG)] over the spheroidal degrees (Y = 0: V carries no work), with
# Im[X conj(U)] = -Im[(ρ Φ + D) conj(U)] (ρ g |U|^2 is real)
inviscid_flux(fs, sol, i::Int, ch::Chain) = inviscid_flux(fs, i, sol.z[i], ch)
function inviscid_flux(fs, i::Int, z::AbstractVector, ch::Chain)
    Sd = fs.scales.Sd; ρ = fs.mat[i].ρ; F = 0.0
    for b in 1:nblocks(ch)
        o = 4(b - 1)
        U, Φ, D, Ψ = Sd[1] * z[o+1], Sd[5] * z[o+2], Sd[3] * z[o+3], Sd[6] * z[o+4]
        F += imag(conj(Φ) * Ψ / (4π * G)) - imag((ρ * Φ + D) * conj(U))
    end
    return 0.5 * fs.σ * fs.grid.r[i]^2 * F
end

"""
    inviscid_cell_heating(fs, sol, i, n, ω) -> 4-vector

Heating channels of a cell of an inviscid piece. The total is the energy flux through its faces (`inviscid_flux`),
which needs only the node states: Simpson's rule on the rebuilt tangential motion fails at low frequency, where that
rebuild multiplies the solve error by about 1/(σ σ_R). Nothing flows into the seed below the first node (the inertial
liquid is lossless and no class counts a solid seed's dissipation; at high degree the flux there carries the solve
error of the seed rows). The Coriolis force does no work. The bulk channel is the trapezoidal rule on the volume change
X / K; the drag channel is the rest.
"""
function inviscid_cell_heating(fs, sol, i::Int, n, ω::Real)
    ch = as_chain(n); K = nblocks(ch); Sd = fs.scales.Sd
    ra, rb = fs.grid.r[i], fs.grid.r[i+1]
    Fa = i == 1 ? 0.0 : inviscid_flux(fs, sol, i, ch)
    total = inviscid_flux(fs, sol, i + 1, ch) - Fa
    bulk = 0.0
    for (j, mt, r) in ((i, fs.mat[i], ra), (i + 1, fs.mat[i+1], rb))
        y = inviscid_physical(sol.z[j], mt, ch, fs.scales)
        for b in 1:K
            ev = Sd[3] * y[4(b-1)+3] / mt.Ks
            bulk += 0.5 * (rb - ra) * r^2 * 0.5 * ω * imag(mt.Ks) * abs2(ev)
        end
    end
    return [0.0, bulk, 0.0, total - bulk]
end

# cell matrices of inviscid cell i at its two nodes and midpoint (from the node matrices A[i], A[i+1] and the midpoint
# matrix Am at zero slope, overwritten), with the density slope of the quadratic through the three densities
function inviscid_cell_mats!(Aa, Am, Ab, fs, A::Vector, i::Int, mtm::MaterialAt, ch::Chain)
    sc = fs.scales
    h = (fs.grid.r[i+1] - fs.grid.r[i]) / sc.R0
    mta, mtb = fs.mat[i], fs.mat[i+1]
    dρ = cell_derivs(mta.ρ / sc.ρ0, mtm.ρ / sc.ρ0, mtb.ρ / sc.ρ0, h)
    Aa .= A[i]; Ab .= A[i+1]
    for (X, mt, ρp) in ((Aa, mta, dρ[1]), (Am, mtm, dρ[2]), (Ab, mtb, dρ[3]))
        add_density_slope!(X, ρp, mt, ch, sc)
    end
    return h
end

"""
    inviscid_cell_rows(fs, A, i, Am, ch, P1, P2; mtm, work=nothing) -> (Cu, Du, Cl, Dl)

Hermite-Simpson rows of the inviscid cell i -> i+1 on the stored node states (U, Phi, D, Psi): the cell matrices in
(U, Phi, D, Psi~) at the two nodes and the midpoint (material `mtm`; Am, its matrix at zero slope, is overwritten), with
the density slope of the cell's quadratic, condensed by `simpson_rows` and mapped to the node states.
"""
function inviscid_cell_rows(fs, A::Vector, i::Int, Am::AbstractMatrix, ch::Chain, P1::AbstractMatrix,
                            P2::AbstractMatrix; mtm::MaterialAt, work = nothing)
    M = size(Am, 1)
    Aa = wmat(work, M, M); Ab = wmat(work, M, M)
    h = inviscid_cell_mats!(Aa, Am, Ab, fs, A, i, mtm, ch)
    Cu, Du, Cl, Dl = simpson_rows(Aa, Am, Ab, h, block_layout(:inviscid, ch).upper, P1, P2; work = work)
    cell_rows!(Cu, fs.mat[i], ch, fs.scales); cell_rows!(Cl, fs.mat[i], ch, fs.scales)
    cell_rows!(Du, fs.mat[i+1], ch, fs.scales); cell_rows!(Dl, fs.mat[i+1], ch, fs.scales)
    return Cu, Du, Cl, Dl
end

# trapezoidal rows of the inviscid cell i (the density slope of the chord), as `inviscid_cell_rows`
function inviscid_trapezoid_rows(fs, A::Vector, i::Int, ch::Chain; work = nothing)
    sc = fs.scales; M = size(A[i], 1)
    h = (fs.grid.r[i+1] - fs.grid.r[i]) / sc.R0
    mta, mtb = fs.mat[i], fs.mat[i+1]
    ρp = (mtb.ρ - mta.ρ) / sc.ρ0 / h
    Aa = wmat(work, M, M); Ab = wmat(work, M, M)
    Aa .= A[i]; Ab .= A[i+1]
    add_density_slope!(Aa, ρp, mta, ch, sc); add_density_slope!(Ab, ρp, mtb, ch, sc)
    Cu, Du, Cl, Dl = trapezoid_rows(Aa, Ab, h, block_layout(:inviscid, ch).upper; work = work)
    cell_rows!(Cu, mta, ch, sc); cell_rows!(Cl, mta, ch, sc)
    cell_rows!(Du, mtb, ch, sc); cell_rows!(Dl, mtb, ch, sc)
    return Cu, Du, Cl, Dl
end

# Hermite-Simpson stage value of the inviscid cell i (stored state at the midpoint), formed in the cell variables
# (Psi = Psi~ - c U at the midpoint); with a scratch (`InviscidScratch`) the cell matrices are formed in it
function inviscid_stage(fs, sol, i::Int, ch::Chain; scratch = nothing)
    fg = fs.grid; sc = fs.scales
    P = fs.pieces[fg.piece[i+1]]
    rm = 0.5 * (fg.r[i] + fg.r[i+1])
    mtm = material_at(fs.material, rm, P)
    ωs = fs.σ / sc.ω0; kw = (inertial_terms = fs.inertial_terms,)
    if scratch === nothing
        Aa = similar(sol.A[i]); Ab = similar(sol.A[i]); Am = node_matrix(mtm, rm, :inviscid, ωs, ch, sc; kw...)
    else
        Aa = scratch.Xa; Ab = scratch.Xb; Am = node_matrix!(scratch.Xm, mtm, rm, :inviscid, ωs, ch, sc; kw..., scratch)
    end
    h = inviscid_cell_mats!(Aa, Am, Ab, fs, sol.A, i, mtm, ch)
    za = copy(sol.z[i]); zb = copy(sol.z[i+1])
    for (z, mt) in ((za, fs.mat[i]), (zb, fs.mat[i+1]))
        c = inviscid_coeffs(mt, sc)[3]
        foreach(b -> z[4(b-1)+4] += c * z[4(b-1)+1], 1:nblocks(ch))
    end
    zm = 0.5 .* (za .+ zb) .+ (h / 8) .* (Aa * za .- Ab * zb)
    cm = inviscid_coeffs(mtm, sc)[3]
    foreach(b -> zm[4(b-1)+4] -= cm * zm[4(b-1)+1], 1:nblocks(ch))
    return zm
end
