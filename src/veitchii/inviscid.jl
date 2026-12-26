# Inviscid fluid nodes (included in module Veitchii).
#
# A fluid without shear stress (μ = 0): Y = 0 in every spheroidal block and T = 0 in every toroidal block, so the
# tangential momentum rows are algebraic. They give V of every spheroidal and W of every toroidal degree from
# (U, Phi, X, Psi) of the node, through inertia, drag and, in a rotating chain, the Coriolis force; the node keeps
# four states per spheroidal degree and none per toroidal degree. Faces with other classes are free slip.
# The viscous shear layers of the fluid class (thickness about (η / ρ σ)^1/2, 0.3 m at 1e-2 Pa s and 1e-5 rad/s) are
# absent.
# The tangential rows need inertia or drag: without either a static fluid's V is not set by the momentum balance.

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
    inviscid_parts(mt, r, ωs, ch, sc; inertial_terms) -> (A, E)

Non-dimensional motion matrix A (4K x 4K, K spheroidal degrees) of an inviscid node, and the map E from its state to
the tangential motion (V of every spheroidal degree, then W of every toroidal degree): the Schur complement of the
fluid chain matrix at μ = 0 on its algebraic rows. The V and W rows of that matrix hold 1/μ and are not used.
"""
function inviscid_parts(mt::MaterialAt, r::Real, ωs::Real, ch::Chain, sc::Scales; inertial_terms::Bool)
    (inertial_terms || mt.σR > 0) ||
        throw(ArgumentError("inviscid node at r = $r without inertia or drag: its tangential motion is undetermined"))
    lay = block_layout(:fluid, ch)
    F = zeros(ComplexF64, lay.M, lay.M)
    for (b, l) in enumerate(ch.degrees)
        o = lay.offs[b]
        F[o+1:o+6, o+1:o+6] .= node_matrix(mt, r, :fluid, ωs, l, sc; inertial_terms = inertial_terms)
    end
    for (t, l) in enumerate(ch.tdeg)
        o = lay.toffs[t]
        F[o+1:o+2, o+1:o+2] .= toroidal_matrix(mt, r, l, ωs, sc)
    end
    coriolis_at(ch, :inviscid) && mt.cor && coriolis!(F, mt, :fluid, ωs, ch, sc, lay)
    kept, el, al = inviscid_index(ch)
    # 0 = F[al, kept] y + F[al, el] e  =>  e = E y
    E = -(F[al, el] \ F[al, kept])
    A = F[kept, kept] .+ F[kept, el] * E
    return (A = A, E = E)
end

# the motion matrix written into X (leading block), as `node_matrix!`
function inviscid_matrix!(X::AbstractMatrix, mt::MaterialAt, r::Real, ωs::Real, ch::Chain, sc::Scales;
                          inertial_terms::Bool)
    A = inviscid_parts(mt, r, ωs, ch, sc; inertial_terms = inertial_terms).A
    M = size(A, 1)
    X[1:M, 1:M] .= A
    return X
end

# non-dimensional tangential motion (V per spheroidal, then W per toroidal degree) at inviscid node i of state z
inviscid_tangential(fs, i::Int, z::AbstractVector, ch::Chain) =
    inviscid_parts(fs.mat[i], fs.grid.r[i], fs.σ / fs.scales.ω0, ch, fs.scales;
                   inertial_terms = fs.inertial_terms).E * z

# energy flux into the sphere through node i (W per |U_T|^2, the units of the cell integrals of `face_heating`):
# (σ/2) r^2 Σ Im[X conj(U) + conj(Φ) Ψ / (4πG)] over the spheroidal degrees (Y = 0: V carries no work)
function inviscid_flux(fs, sol, i::Int, ch::Chain)
    Sd = fs.scales.Sd; z = sol.z[i]; F = 0.0
    for b in 1:nblocks(ch)
        o = 4(b - 1)
        U, Φ, X, Ψ = Sd[1] * z[o+1], Sd[5] * z[o+2], Sd[3] * z[o+3], Sd[6] * z[o+4]
        F += imag(X * conj(U) + conj(Φ) * Ψ / (4π * G))
    end
    return 0.5 * fs.σ * fs.grid.r[i]^2 * F
end

"""
    inviscid_cell_heating(fs, sol, i, n, ω) -> 4-vector

Heating channels of a cell of an inviscid piece. The total is the energy flux through its faces (`inviscid_flux`),
which needs only (U, Phi, X, Psi): Simpson's rule on the rebuilt tangential motion fails at low frequency, where that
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
    for (j, mt, r) in ((i, fs.mat[i], ra), (i + 1, fs.mat[i+1], rb)), b in 1:K
        ev = Sd[3] * sol.z[j][4(b-1)+3] / mt.Ks
        bulk += 0.5 * (rb - ra) * r^2 * 0.5 * ω * imag(mt.Ks) * abs2(ev)
    end
    return [0.0, bulk, 0.0, total - bulk]
end

# ---- buoyancy frame of the inviscid cells
#
# At low frequency the eliminated V is of order 1 / (σ (σ + i σ_R)) and enters the U, X and Psi rows with the
# coefficients n(n+1)/r (1, ρg, -4πGρ) (non-dimensional). The node matrix then has a large, nearly nilpotent rank-one
# part whose pointwise eigenvalues (|λ| R0 ~ 1e4 in a liquid core at 3.5e-7 rad/s) are not a scale of the solution:
# the density gradient that nearly cancels them enters only through the variation of the coefficients, so plain
# Hermite-Simpson cells must resolve them. The cells are written in the frame
#     X~ = X - a U,   Psi~ = Psi - c U,   a = ρ g,   c = -4πGρ   (y = T z, z = (U, Phi, X~, Psi~) per degree)
# where A_t = T^-1 A T - T' holds the large part in the U row alone and products of node matrices in a cell stay
# bounded. This is an exact change of variables for any density profile; the density gradient enters through T', and
# the fast pair of A_t is the drag-limited buoyancy wave, |λ| = R0 k_h |N| / (σ |σ + i σ_R|)^1/2 with
# k_h = sqrt(n(n+1)) / r. Node states stay (U, Phi, X, Psi); only the cell rows and their stage values use the frame.

# frame coefficients (a, c) at radius r of piece P (non-dimensional)
function frame_values(m, P, r::Real, sc::Scales)
    ρ = material_at(m, r, P).ρ; g = gravity_at_r(m.p, r)
    return ρ * g / (sc.ρ0 * sc.g0), -4π * (G / sc.G0) * ρ / sc.ρ0
end

# frame (a, c, a', c') at the nodes and the midpoint of the cell ra -> rb: profile values, and the derivatives (in
# x = r / R0) of the quadratic through them. T is then smooth inside the cell, also where the profile has a knot there.
function cell_frames(m, P, ra::Real, rb::Real, sc::Scales)
    h = (rb - ra) / sc.R0
    va, vm, vb = frame_values(m, P, ra, sc), frame_values(m, P, 0.5 * (ra + rb), sc), frame_values(m, P, rb, sc)
    da = cell_derivs(va[1], vm[1], vb[1], h); dc = cell_derivs(va[2], vm[2], vb[2], h)
    return (va..., da[1], dc[1]), (vm..., da[2], dc[2]), (vb..., da[3], dc[3])
end

# slot indices (U, X, Psi) of every block of an inviscid node of chain ch
frame_slots(ch::Chain) = [(o + 1, o + 3, o + 4) for o in block_layout(:inviscid, ch).offs]

# A_t = T^-1 A T - T' in place (A: inviscid node matrix at the point of the frame f = (a, c, a', c'))
function frame_matrix!(A::AbstractMatrix, f, ch::Chain)
    a, c, ap, cp = f
    for (u, x, p) in frame_slots(ch)
        @views A[:, u] .+= a .* A[:, x] .+ c .* A[:, p]          # A T
    end
    for (u, x, p) in frame_slots(ch)
        @views A[x, :] .-= a .* A[u, :]                         # T^-1 (A T)
        @views A[p, :] .-= c .* A[u, :]
        A[x, u] -= ap; A[p, u] -= cp                            # - T' (T^-1 T' = T')
    end
    return A
end

# rows R acting on frame states z = T^-1 y, rewritten to act on node states y: R T^-1 in place
function frame_rows!(R::AbstractMatrix, f, ch::Chain)
    a, c = f[1], f[2]
    for (u, x, p) in frame_slots(ch)
        @views R[:, u] .-= a .* R[:, x] .+ c .* R[:, p]
    end
    return R
end

# node state y from the frame state z (y = T z), and back (z = T^-1 y)
function frame_to_node(z::AbstractVector, f, ch::Chain)
    y = copy(z)
    for (u, x, p) in frame_slots(ch)
        y[x] += f[1] * z[u]; y[p] += f[2] * z[u]
    end
    return y
end
function node_to_frame(y::AbstractVector, f, ch::Chain)
    z = copy(y)
    for (u, x, p) in frame_slots(ch)
        z[x] -= f[1] * y[u]; z[p] -= f[2] * y[u]
    end
    return z
end

"""
    inviscid_cell_rows(fs, A, i, Am, ch, P1, P2) -> (Cu, Du, Cl, Dl)

Hermite-Simpson rows of the inviscid cell i -> i+1 on the node states, condensed in the buoyancy frame: the node
matrices A[i], A[i+1] and the midpoint matrix Am are taken to the cell's frame (`cell_frames`), and the rows are mapped
back with T^-1 of each node. Am is overwritten.
"""
function inviscid_cell_rows(fs, A::Vector, i::Int, Am::AbstractMatrix, ch::Chain, P1::AbstractMatrix,
                            P2::AbstractMatrix)
    fg = fs.grid; sc = fs.scales
    P = fs.pieces[fg.piece[i+1]]
    ra, rb = fg.r[i], fg.r[i+1]; h = (rb - ra) / sc.R0
    fa, fm, fb = cell_frames(fs.material, P, ra, rb, sc)
    Aa = frame_matrix!(Matrix(A[i]), fa, ch); Ab = frame_matrix!(Matrix(A[i+1]), fb, ch)
    frame_matrix!(Am, fm, ch)
    Cu, Du, Cl, Dl = simpson_rows(Aa, Am, Ab, h, block_layout(:inviscid, ch).upper, P1, P2)
    frame_rows!(Cu, fa, ch); frame_rows!(Cl, fa, ch); frame_rows!(Du, fb, ch); frame_rows!(Dl, fb, ch)
    return Cu, Du, Cl, Dl
end

# Hermite-Simpson stage value of the inviscid cell i, formed in the buoyancy frame, as a node state (non-dimensional)
function inviscid_frame_stage(fs, sol, i::Int, ch::Chain)
    fg = fs.grid; sc = fs.scales
    P = fs.pieces[fg.piece[i+1]]
    ωs = fs.σ / sc.ω0; kw = (inertial_terms = fs.inertial_terms,)
    ra, rb = fg.r[i], fg.r[i+1]; h = (rb - ra) / sc.R0
    fa, fm, fb = cell_frames(fs.material, P, ra, rb, sc)
    Aa = frame_matrix!(node_matrix(fs.mat[i], ra, :inviscid, ωs, ch, sc; kw...), fa, ch)
    Ab = frame_matrix!(node_matrix(fs.mat[i+1], rb, :inviscid, ωs, ch, sc; kw...), fb, ch)
    za = node_to_frame(sol.z[i], fa, ch); zb = node_to_frame(sol.z[i+1], fb, ch)
    return frame_to_node(0.5 .* (za .+ zb) .+ (h / 8) .* (Aa * za .- Ab * zb), fm, ch)
end
