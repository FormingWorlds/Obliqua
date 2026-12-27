# Fitted group cells: Hermite-Simpson cells with the fast modes split off and propagated exactly, the reference rule of
# the tests (included into module Veitchii by test_veitchii.jl). The slaved rule (`slaved_gap_rows`) uses them with a
# finite `tau` for mush cells between two full nodes, where the mush has thin pore-pressure layers that a rational
# cell rule cannot carry.
#
# In a cell [a, b] of one piece the motion matrix A(r) may have eigenvalues with |lambda| h >> 1 (thin boundary
# layers). Hermite-Simpson multiplies them by ~ +1 per cell instead of exp(lambda h) ~ 0, and its rounding grows as
# (h |lambda|)^2, so they are split off:
#
#   y = s + f,  s = Pi y (slow part),  f = (I - Pi) y = R c (fast part, amplitudes c = L y),
#
# with Pi the spectral projector of A on the slow eigenvalues. Writing s = V_s sigma with the smooth basis
# V_s = Pi E0 (E0 = unit vectors of the kept slots, the slots in which the fast eigenvectors are small) and
# sigma = L_s y, L_s = (E0' Pi E0)^-1 E0' Pi, the exact system becomes
#
#   sigma' = B sigma + L_s' (f - f_sl),     B = L_s (A Pi - Pi') E0 + L_s' F Pi' Pi E0,
#   c_hat' = Lambda_f c_hat + O(delta / L),  c_hat = L (y - f_sl),
#
# where f_sl = F Pi' s, F = R Lambda_f^-1 L, is the fast part slaved to the slow one (O(delta / L)) and c_hat the
# boundary-layer amplitudes. A group cell (`fitted_rows_group`) writes
#   - Hermite-Simpson on sigma (B at a, midpoint, b; fourth order, entries bounded independently of delta), plus the
#     layer of each group coupled into the slow rows in closed form at the node it sits at;
#   - the exact fast rows reduced to zero layer amplitude at the far node: every fast mode decays by at least
#     exp(-max(tau/2, GROUP_DECAY)) across the cell, so exp(int lambda) is zero to rounding. Only the invariant
#     subspaces of the upward and downward decaying groups enter, never single eigenpairs, so clustered modes (the
#     pressure layers of all degrees of a chain share one thickness) are handled as well as isolated ones.
# A fast set is fitted when every mode decays by exp(-tau) or more across the cell (|Re lambda| h > tau, 200 by
# default), the fast eigenvalues are at least `gap` times the slow ones and |lambda| exceeds `sep` times the relative
# rate of change of the projector (the corrections are expansions in delta / L). Otherwise the cell is plain
# Hermite-Simpson. Pi' comes from dA/dr (second-order differences in r) and two Sylvester equations, so it does not
# depend on how the eigenvectors are normalised. All algebra is done in a balanced frame (`cell_frame`).
#
# Layout of this file:
#   FastSplit, groups, FitWork ......... the fast/slow split of one matrix and scratch storage
#   fast_candidates, dropped_slots ..... which modes are fast, which slots carry the slow coordinates
#   Schur route ........................ schur_point, split_point (ordered Schur form, Sylvester for Pi')
#   continued route .................... refine/predict pairs or groups, projector derivatives, power bounds
#   point_fit, fitted_rows_group ....... slow-coordinate data at a point and the rows of one cell
#   fitted_piece_rows! ................. driver over the cells of one piece
#   heating and midpoint stage ......... fitted_cell_heating, group_layer_heating, fitted_stage
#   simpson_cell ....................... dense Hermite-Simpson cell, the reference of `simpson_rows`

"""
    FastSplit

Fast/slow split of a motion matrix: fast eigenvalues `λ` (nf), right eigenvectors `R` (M x nf, columns), left
eigenvectors `L` (nf x M, rows, L R = I), slow projector `Π = I - R L`, `F = R Λ^-1 L`.
"""
struct FastSplit
    λ::Vector{ComplexF64}
    R::Matrix{ComplexF64}
    L::Matrix{ComplexF64}
    Π::Matrix{ComplexF64}
    F::Matrix{ComplexF64}
    G::NamedTuple
end
FastSplit(λ, R, L, Π, F) = FastSplit(λ, R, L, Π, F, pair_groups(λ, R, L))

"""
    pair_groups(λ, R, L) / fast_groups(T11, Rf, Lf) -> (nu, Ru, Lu, Λu, Rd, Ld, Λd)

The fast set split into the modes decaying upward (Re λ < 0, `u`) and downward (`d`): right and left bases of each
invariant subspace (L R = I within a group, zero across) and the matrix of A on it (A R_g = R_g Λ_g). From eigenpairs
the bases are the eigenvectors and Λ_g diagonal; from the fast block T11 of a Schur form (`fast_groups`, A Rf = Rf T11,
Lf A = T11 Lf) they come from a second ordered Schur form of T11 and one Sylvester equation, so modes with nearly equal
eigenvalues (the pressure layers of all degrees of a chain share one thickness) need no eigenvectors: their individual
eigenvectors are ill-conditioned, the subspaces of the two groups (separated by about 2|λ|) are not.
"""
function pair_groups(λ::AbstractVector, R::AbstractMatrix, L::AbstractMatrix)
    up = findall(x -> real(x) < 0, λ); dn = findall(x -> real(x) >= 0, λ)
    return (nu = length(up), Ru = R[:, up], Lu = L[up, :], Λu = Matrix{ComplexF64}(Diagonal(λ[up])),
            Rd = R[:, dn], Ld = L[dn, :], Λd = Matrix{ComplexF64}(Diagonal(λ[dn])))
end
function fast_groups(T11::AbstractMatrix, Rf::AbstractMatrix, Lf::AbstractMatrix)
    nf = size(T11, 1)
    sel = real.(diag(T11)) .< 0
    nu = count(sel)
    Sch = Schur(Matrix{ComplexF64}(T11), Matrix{ComplexF64}(I, nf, nf), ComplexF64.(diag(T11)))
    ordschur!(Sch, sel)
    T = Sch.T; Z = Sch.Z
    Tu = T[1:nu, 1:nu]; Td = T[nu+1:end, nu+1:end]
    Xg = (nu == 0 || nu == nf) ? zeros(ComplexF64, nu, nf - nu) : sylvester_triu(Tu, -Td, -T[1:nu, nu+1:end])
    Lz = Z' * Lf
    return (nu = nu, Ru = Rf * Z[:, 1:nu], Lu = Lz[1:nu, :] .- Xg * Lz[nu+1:end, :], Λu = Tu,
            Rd = Rf * (Z[:, 1:nu] * Xg .+ Z[:, nu+1:end]), Ld = Lz[nu+1:end, :], Λd = Td)
end

"""
    FitWork(M)

Scratch matrices of the fitted path (eight M x M blocks and a pivot vector), reused from point to point and cell to
cell; functions take the leading r x c block of a buffer as a view (`blk`), which BLAS multiplies in place. Results
that are stored (the point data of a cell, its rows) are still allocated.
"""
struct FitWork
    M::Int
    B::Vector{Matrix{ComplexF64}}
    piv::Vector{Int}
end
FitWork(M::Int) = FitWork(M, [zeros(ComplexF64, M, M) for _ in 1:8], zeros(Int, M))
blk(X::Matrix{ComplexF64}, r::Int, c::Int) = view(X, 1:r, 1:c)
work_for(ws, M) = (ws === nothing || ws.M < M) ? FitWork(M) : ws

"""
    fast_candidates(vals, h; tau, gap, M) -> Vector{Tuple{Int,Int}}

Candidate fast sets among `vals` (sorted by decreasing magnitude) for a cell of non-dimensional size h, largest first:
every n with |Re λ_j| h > tau for all j <= n (each fast mode decays by at least exp(-tau) across the cell) and
|λ_n| >= gap |λ_{n+1}|, at most M/2
of them decaying upward (Re λ < 0) and at most M/2 decaying downward, as (n, number decaying upward).
"""
function fast_candidates(vals::AbstractVector, h::Real; tau::Real, gap::Real, M::Int)
    out = Tuple{Int,Int}[]
    # running minimum of |Re lambda| and count of upward-decaying modes over the first n eigenvalues
    nv = length(vals)
    minre = Vector{Float64}(undef, nv); nups = Vector{Int}(undef, nv)
    mr = Inf; nu = 0
    @inbounds for j in 1:nv
        mr = min(mr, abs(real(vals[j]))); nu += real(vals[j]) < 0
        minre[j] = mr; nups[j] = nu
    end
    for n in nv-1:-1:1
        a, b = abs(vals[n]), abs(vals[n+1])
        # every fast mode must decay by exp(-tau) or more across the cell (an oscillating mode with little damping
        # would carry a phase of |Im lambda| h that the cell cannot integrate), and the set must be separated from
        # the next mode by the factor `gap`
        (minre[n] * h > tau && a >= gap * b) || continue
        nup = nups[n]
        (nup <= M ÷ 2 && n - nup <= M ÷ 2) || continue
        push!(out, (n, nup))
    end
    return out
end

# all k-subsets of v (small sets only)
function subsets(v::AbstractVector, k::Int)
    k == 0 && return [Int[]]
    out = Vector{Vector{Int}}()
    for (i, x) in enumerate(v)
        for rest in subsets(v[i+1:end], k - 1)
            push!(out, vcat(x, rest))
        end
    end
    return out
end

"""
    dropped_slots(R, L, nup, ndn, M; upper=1:M÷2, maxcomb=5000) -> Vector{Int}

Slots left out of the slow coordinates: `ndn` slots of the upper set and `nup` of the lower one (so that each block row
of the recursion stays square; for a chain of degrees the upper set holds the first half of every block), chosen to
make G = E0' Π E0 best conditioned. det G = det(L[:, D]) det(R[D, :]) = det(P_f[D, D]) for the dropped set D
(P_f = R L, L R = I), so the choice maximises that product; it does not depend on how the eigenvectors are
normalised. Every admissible set is tried when there are at most `maxcomb` of them; otherwise D is built greedily by
diagonal pivoting on P_f (the largest remaining diagonal of the Schur complement within the remaining quotas), the
usual greedy rule for a principal submatrix of large determinant.
"""
function dropped_slots(R::AbstractMatrix, L::AbstractMatrix, nup::Int, ndn::Int, M::Int;
                       upper::AbstractVector{Int} = 1:M÷2, maxcomb::Int = 5000)
    up = collect(upper); lo = setdiff(1:M, up)
    # count in BigInt: the product of the two binomials overflows Int64 for chains (M ~ 100) and can wrap below
    # maxcomb, which sent the search into materialising ~1e20 subsets
    if binomial(big(length(up)), ndn) * binomial(big(length(lo)), nup) <= maxcomb
        best = -1.0; bestD = Int[]
        for Du in subsets(up, ndn), Dl in subsets(lo, nup)
            D = vcat(Du, Dl)
            d = abs(det(R[D, :]) * det(L[:, D]))
            d > best && (best = d; bestD = D)
        end
        return bestD
    end
    S = Matrix{ComplexF64}(R * L)
    D = Int[]; qu = ndn; ql = nup
    for _ in 1:(nup + ndn)
        best = -1.0; s = 0
        for c in up
            (qu > 0 && !(c in D) && abs(S[c, c]) > best) && (best = abs(S[c, c]); s = c)
        end
        for c in lo
            (ql > 0 && !(c in D) && abs(S[c, c]) > best) && (best = abs(S[c, c]); s = c)
        end
        (s == 0 || best == 0) && break
        push!(D, s)
        s in up ? (qu -= 1) : (ql -= 1)
        piv = S[s, s]
        BLAS.geru!(-1 / piv, S[:, s], S[s, :], S)                # Schur complement, in place
    end
    return sort(D)
end

"""
    sylvester_triu(A, B, C) -> X

Solution of A X + X B = C for upper-triangular A (p x p) and B (q x q), column by column by back-substitution
(Bartels-Stewart with the Schur forms already given): (A + B[j,j] I) x_j = c_j - sum_{k<j} B[k,j] x_k.
"""
function sylvester_triu(A::AbstractMatrix, B::AbstractMatrix, C::AbstractMatrix)
    p, q = size(C)
    X = Matrix{ComplexF64}(C)
    @inbounds for j in 1:q
        for k in 1:j-1
            bkj = B[k, j]
            iszero(bkj) && continue
            for i in 1:p
                X[i, j] -= bkj * X[i, k]
            end
        end
        bjj = B[j, j]
        for i in p:-1:1
            acc = X[i, j]
            for l in i+1:p
                acc -= A[i, l] * X[l, j]
            end
            X[i, j] = acc / (A[i, i] + bjj)
        end
    end
    return X
end

"""
    eigvecs_triu(T) -> V

Right eigenvectors of an upper-triangular T with distinct diagonal (columns, V[j,j] = 1, V upper triangular).
"""
function eigvecs_triu(T::AbstractMatrix)
    n = size(T, 1)
    V = zeros(ComplexF64, n, n)
    @inbounds for j in 1:n
        V[j, j] = 1
        λ = T[j, j]
        for i in j-1:-1:1
            acc = zero(ComplexF64)
            for k in i+1:j
                acc += T[i, k] * V[k, j]
            end
            V[i, j] = -acc / (T[i, i] - λ)
        end
    end
    return V
end

"""
    SchurPoint

Balanced Schur form of the motion matrix at one point: balancing `d2` (the Schur form is of D2^-1 A D2), factors `T`,
`Q`, and the eigenvalues sorted by decreasing magnitude (`vals`). Computed once per point; classification, split and
projector derivative all use it.
"""
struct SchurPoint
    d2::Vector{Float64}
    T::Matrix{ComplexF64}
    Q::Matrix{ComplexF64}
    vals::Vector{ComplexF64}
end

function schur_point(A::AbstractMatrix)
    Ac = Matrix{ComplexF64}(A)
    _, _, d2 = LAPACK.gebal!('S', Ac)
    Sch = schur(Ac)
    v = Sch.values
    return SchurPoint(d2, Sch.T, Sch.Z, v[sortperm(abs.(v); rev = true)])
end

"""
    split_point(sp, Ap, nf) -> (FastSplit, Π')

Split on the nf fastest modes and the derivative of the slow projector, both from the one Schur form `sp` (the
fast projector Q [I -X; 0 0] Q' with T11 X - X T22 = -T12, and the Sylvester form of dΠ/dr); `Ap` is dA/dr in the same coordinates as the matrix of
`sp` (before its balancing).
"""
function split_point(sp::SchurPoint, Ap::AbstractMatrix, nf::Int)
    M = size(sp.T, 1)
    thr = sqrt(abs(sp.vals[nf]) * abs(sp.vals[nf+1]))
    Sch = Schur(copy(sp.T), copy(sp.Q), diag(sp.T))
    ordschur!(Sch, abs.(diag(sp.T)) .> thr)
    T = Sch.T; Q = Sch.Z
    T11 = T[1:nf, 1:nf]; T12 = T[1:nf, nf+1:end]; T22 = T[nf+1:end, nf+1:end]
    X = sylvester_triu(T11, -T22, -T12)                      # T11 X - X T22 = -T12
    Q1 = Q[:, 1:nf]
    Y = hcat(Matrix{ComplexF64}(I, nf, nf), -X) * Q'          # rows span the fast left subspace
    V11 = eigvecs_triu(T11)
    Dv = sp.d2; Di = 1 ./ sp.d2
    R = Dv .* (Q1 * V11)
    L = (UpperTriangular(V11) \ Y) .* transpose(Di)
    Π = Matrix{ComplexF64}(I, M, M) - (Dv .* Q1) * (Y .* transpose(Di))
    F = (Dv .* Q1) * ((T11 \ Y) .* transpose(Di))
    # derivative of the projector in the block-diagonalising basis W = Q [I X; 0 I]
    W = Q * [Matrix{ComplexF64}(I, nf, nf) X; zeros(ComplexF64, M - nf, nf) Matrix{ComplexF64}(I, M - nf, M - nf)]
    Wi = [Matrix{ComplexF64}(I, nf, nf) -X; zeros(ComplexF64, M - nf, nf) Matrix{ComplexF64}(I, M - nf, M - nf)] * Q'
    B = Wi * ((Di .* Matrix{ComplexF64}(Ap)) .* transpose(Dv)) * W
    P12 = sylvester_triu(T11, -T22, B[1:nf, nf+1:end])      # T11 P12 - P12 T22 = B12
    P21 = sylvester_triu(T22, -T11, -B[nf+1:end, 1:nf])     # T22 P21 - P21 T11 = -B21
    Z = zeros(ComplexF64, M, M); Z[1:nf, nf+1:end] .= P12; Z[nf+1:end, 1:nf] .= P21
    Πp = -((Dv .* (W * Z * Wi)) .* transpose(Di))
    G = fast_groups(T11, Dv .* Q1, Y .* transpose(Di))
    return FastSplit(diag(T11), R, L, Π, F, G), Πp
end

const SMALL_BLOCK = 8

# LU with partial pivoting of the leading M x M block of W in place (P W = L U, unit lower L below the diagonal, whole
# rows swapped as in LAPACK), swaps in piv. Returns false on a zero or non-finite pivot. Up to 8 x 8 (`SMALL_BLOCK`)
# hand-written loops that keep the reciprocal pivots on the diagonal; above, LAPACK getrf with its own factors. Use the
# factors only through lu_solve! and lu_solve_t!, which follow the same switch.
function lu_small!(W::AbstractMatrix{ComplexF64}, piv::Vector{Int}, M::Int)
    if M > SMALL_BLOCK
        Wv = view(W, 1:M, 1:M)
        _, _, info = LAPACK.getrf!(Wv, view(piv, 1:M); check = false)
        info == 0 || return false
        @inbounds for c in 1:M
            isfinite(Wv[c, c]) || return false
        end
        return true
    end
    @inbounds for c in 1:M
        # pivot search in column c
        p = c; best = abs2(W[c, c])
        for a in c+1:M
            v = abs2(W[a, c])
            if v > best
                best = v; p = a
            end
        end
        (best > 0 && isfinite(best)) || return false
        piv[c] = p
        if p != c
            for b in 1:M
                W[c, b], W[p, b] = W[p, b], W[c, b]
            end
        end
        # reciprocal pivot on the diagonal, multipliers below it
        ip = inv(W[c, c])
        W[c, c] = ip
        for a in c+1:M
            f = W[a, c] * ip
            W[a, c] = f
            for b in c+1:M
                W[a, b] -= f * W[c, b]
            end
        end
    end
    return true
end

# x <- W^-1 x from the factors of lu_small! (x a vector or a matrix of right-hand sides)
function lu_solve!(x::AbstractVecOrMat{ComplexF64}, W::AbstractMatrix{ComplexF64}, piv::Vector{Int}, M::Int)
    M > SMALL_BLOCK && return LAPACK.getrs!('N', view(W, 1:M, 1:M), view(piv, 1:M), x)
    x isa AbstractMatrix && (foreach(j -> lu_solve!(view(x, :, j), W, piv, M), axes(x, 2)); return x)
    # row swaps, forward substitution (unit L), back substitution (U with reciprocal pivots)
    @inbounds begin
        for c in 1:M
            p = piv[c]
            p != c && ((x[c], x[p]) = (x[p], x[c]))
        end
        for c in 1:M, a in c+1:M
            x[a] -= W[a, c] * x[c]
        end
        for a in M:-1:1
            acc = x[a]
            for c in a+1:M
                acc -= W[a, c] * x[c]
            end
            x[a] = acc * W[a, a]
        end
    end
    return x
end

# x <- W^-T x (transpose, no conjugation) from the factors of lu_small!: W' = U' L' P
function lu_solve_t!(x::AbstractVecOrMat{ComplexF64}, W::AbstractMatrix{ComplexF64}, piv::Vector{Int}, M::Int)
    M > SMALL_BLOCK && return LAPACK.getrs!('T', view(W, 1:M, 1:M), view(piv, 1:M), x)
    x isa AbstractMatrix && (foreach(j -> lu_solve_t!(view(x, :, j), W, piv, M), axes(x, 2)); return x)
    # U' (reciprocal pivots), then L', then the swaps in reverse order
    @inbounds begin
        for a in 1:M
            acc = x[a]
            for c in 1:a-1
                acc -= W[c, a] * x[c]
            end
            x[a] = acc * W[a, a]
        end
        for a in M:-1:1
            acc = x[a]
            for c in a+1:M
                acc -= W[c, a] * x[c]
            end
            x[a] = acc
        end
        for c in M:-1:1
            p = piv[c]
            p != c && ((x[c], x[p]) = (x[p], x[c]))
        end
    end
    return x
end

"""
    refine_pairs(A, λ0, R0, L0; maxit=4, tol=1e-13) -> (λ, R, L) or nothing

Fast eigenpairs of A continued from nearby ones (a neighbouring node, or a prediction from two of them,
`predict_pairs`): two-sided Rayleigh-quotient iteration per mode from the right and left vectors R0[:, j], L0[j, :],
one LU of A - μ I per step for both sides (cubic convergence: one step from a prediction good to about 1e-5, two
from a neighbour a few per cent away). Converged when the right and left residuals are below tol ||A||_inf. Returns L
normalised so that L R = I, or nothing when a mode does not converge, moves by more than half its eigenvalue, or two
modes land on the same eigenvalue; the caller then uses the Schur form.
"""
function refine_pairs(A::AbstractMatrix, λ0::AbstractVector, R0::AbstractMatrix, L0::AbstractMatrix;
                      maxit::Int = 4, tol::Real = 1e-13)
    M = size(A, 1); nf = length(λ0)
    nA = opnorm(A, Inf)
    λ = Vector{ComplexF64}(undef, nf)
    R = Matrix{ComplexF64}(undef, M, nf); L = Matrix{ComplexF64}(undef, nf, M)
    W = Matrix{ComplexF64}(undef, M, M); piv = Vector{Int}(undef, M)
    r = Vector{ComplexF64}(undef, M); l = similar(r); Ar = similar(r); lA = similar(r)
    for j in 1:nf
        sr = norm(view(R0, :, j), Inf); sl = norm(view(L0, j, :), Inf)
        @inbounds for a in 1:M
            r[a] = R0[a, j] / sr; l[a] = L0[j, a] / sl      # the row l' kept as a column: transpose(A) l = μ l
        end
        μ = ComplexF64(λ0[j])
        conv = false
        for it in 0:maxit
            # Rayleigh quotient μ = l A r / l r and the right and left residuals
            lr = zero(ComplexF64); lAr = zero(ComplexF64)
            @inbounds for a in 1:M
                s1 = zero(ComplexF64); s2 = zero(ComplexF64)
                for b in 1:M
                    s1 += A[a, b] * r[b]; s2 += A[b, a] * l[b]
                end
                Ar[a] = s1; lA[a] = s2
            end
            @inbounds for a in 1:M
                lr += l[a] * r[a]; lAr += l[a] * Ar[a]
            end
            abs(lr) > 0 || return nothing
            μ = lAr / lr
            rr = 0.0; rl = 0.0; nr = 0.0; nl = 0.0
            @inbounds for a in 1:M
                rr = max(rr, abs(Ar[a] - μ * r[a])); rl = max(rl, abs(lA[a] - μ * l[a]))
                nr = max(nr, abs(r[a])); nl = max(nl, abs(l[a]))
            end
            if max(rr / nr, rl / nl) <= tol * nA
                conv = true
                break
            end
            it == maxit && break
            # inverse iteration with the shift μ on both sides, one factorisation
            @inbounds for b in 1:M, a in 1:M
                W[a, b] = A[a, b]
            end
            @inbounds for a in 1:M
                W[a, a] -= μ
            end
            lu_small!(W, piv, M) || return nothing
            lu_solve!(r, W, piv, M); lu_solve_t!(l, W, piv, M)
            nr = 0.0; nl = 0.0
            @inbounds for a in 1:M
                nr = max(nr, abs(r[a])); nl = max(nl, abs(l[a]))
            end
            (isfinite(nr) && isfinite(nl) && nr > 0 && nl > 0) || return nothing
            @inbounds for a in 1:M
                r[a] /= nr; l[a] /= nl
            end
        end
        (conv && abs(μ - λ0[j]) <= 0.5 * abs(λ0[j])) || return nothing
        λ[j] = μ
        # normalise so that l r = 1
        lr = zero(ComplexF64)
        @inbounds for a in 1:M
            lr += l[a] * r[a]
        end
        @inbounds for a in 1:M
            R[a, j] = r[a]; L[j, a] = l[a] / lr
        end
    end
    # distinct modes, biorthogonal to rounding (l_j r_k = 0 for j != k)
    for j in 1:nf, k in 1:nf
        j == k && continue
        abs(λ[j] - λ[k]) > 1e-6 * abs(λ[j]) || return nothing
        lr = zero(ComplexF64)
        @inbounds for a in 1:M
            lr += L[j, a] * R[a, k]
        end
        abs(lr) <= 1e-8 * norm(view(L, j, :), Inf) * norm(view(R, :, k), Inf) || return nothing
    end
    return λ, R, L
end

"""
    predict_pairs(Sa, So, θ) -> (λ, R, L)

Linear prediction X = X_a + θ (X_a - X_o) of the fast pairs from those of a point a and another point o (θ = -1/2:
midpoint of a and o; θ = h_a / h_o with o the previous node: extrapolation to the next node). Modes are matched by
eigenvalue and the vectors of o rescaled to agree with those of a in their largest slot. Error O(h^2), about 1e-5 for
the changes between neighbouring nodes, so `refine_pairs` needs one step. Returns the pairs of a unchanged when the
modes cannot be matched.
"""
function predict_pairs(Sa::FastSplit, So::FastSplit, θ::Real)
    nf = length(Sa.λ); M = size(Sa.R, 1)
    λ = copy(Sa.λ); R = copy(Sa.R); L = copy(Sa.L)
    perm = [argmin(abs.(So.λ .- Sa.λ[j])) for j in 1:nf]       # mode of o nearest to each mode of a
    allunique(perm) || return Sa.λ, Sa.R, Sa.L
    for j in 1:nf
        k = perm[j]
        # rescale the vectors of o to those of a in their largest slot
        s = argmax(abs.(view(Sa.R, :, j))); t = argmax(abs.(view(Sa.L, j, :)))
        αr = Sa.R[s, j] / So.R[s, k]; αl = Sa.L[j, t] / So.L[k, t]
        (isfinite(αr) && isfinite(αl)) || return Sa.λ, Sa.R, Sa.L
        λ[j] = Sa.λ[j] + θ * (Sa.λ[j] - So.λ[k])
        @inbounds for a in 1:M
            R[a, j] = Sa.R[a, j] + θ * (Sa.R[a, j] - αr * So.R[a, k])
            L[j, a] = Sa.L[j, a] + θ * (Sa.L[j, a] - αl * So.L[k, a])
        end
    end
    return λ, R, L
end

# split from biorthonormal fast pairs (L R = I): Π = I - R L, F = R Λ^-1 L
function pairs_split(λ::AbstractVector, R::AbstractMatrix, L::AbstractMatrix)
    M = size(R, 1); nf = length(λ)
    Π = Matrix{ComplexF64}(undef, M, M); F = Matrix{ComplexF64}(undef, M, M)
    @inbounds for b in 1:M, a in 1:M
        p = zero(ComplexF64); f = zero(ComplexF64)
        for k in 1:nf
            t = R[a, k] * L[k, b]
            p += t; f += t / λ[k]
        end
        Π[a, b] = (a == b ? 1 : 0) - p; F[a, b] = f
    end
    return FastSplit(Vector{ComplexF64}(λ), Matrix{ComplexF64}(R), Matrix{ComplexF64}(L), Π, F)
end

"""
    projector_derivative_pairs(A, Ap, S) -> dΠ/dr

Derivative of the slow projector from the fast pairs of S alone (no Schur form): with P_k = r_k l_k,

    Π' = -sum_k [ r_k (l_k A' Π) (λ_k - A)^-1 + (λ_k - A)^-1 (Π A' r_k) l_k ],

where (λ_k - A)^-1 acts on the slow subspace only. It is applied as the inverse of the deflated matrix
λ_k I - A + λ_k r_k l_k, which equals λ_k - A on the slow subspace and is regular (the eigenvalue λ_k is moved to
λ_k). Same result as the Sylvester form of `split_point`; `Ap` is dA/dr in the coordinates of A.
"""
function projector_derivative_pairs(A::AbstractMatrix, Ap::AbstractMatrix, S::FastSplit)
    M = size(A, 1); nf = length(S.λ)
    Π = S.Π
    Πp = zeros(ComplexF64, M, M)
    W = Matrix{ComplexF64}(undef, M, M); piv = Vector{Int}(undef, M)
    t = Vector{ComplexF64}(undef, M); u = similar(t); v = similar(t)
    for k in 1:nf
        λk = S.λ[k]
        r = view(S.R, :, k); l = view(S.L, k, :)
        # u = Π A' r and v = Π' A'^T l (the row l A' Π as a column), then u <- K^-1 u, v <- K^-T v with
        # K = λ I - A + λ r l'
        @inbounds for a in 1:M
            s1 = zero(ComplexF64); s2 = zero(ComplexF64)
            for b in 1:M
                s1 += Ap[a, b] * r[b]; s2 += Ap[b, a] * l[b]
            end
            t[a] = s1; v[a] = s2
        end
        @inbounds for a in 1:M
            s1 = zero(ComplexF64)
            for b in 1:M
                s1 += Π[a, b] * t[b]
            end
            u[a] = s1
        end
        @inbounds for a in 1:M
            s2 = zero(ComplexF64)
            for b in 1:M
                s2 += Π[b, a] * v[b]
            end
            t[a] = s2
        end
        @inbounds for b in 1:M, a in 1:M
            W[a, b] = -A[a, b] + λk * r[a] * l[b]
        end
        @inbounds for a in 1:M
            W[a, a] += λk
        end
        lu_small!(W, piv, M) || throw(LinearAlgebra.SingularException(k))
        lu_solve!(u, W, piv, M); lu_solve_t!(t, W, piv, M)
        @inbounds for b in 1:M, a in 1:M
            Πp[a, b] -= r[a] * t[b] + u[a] * l[b]
        end
    end
    return Πp
end

# Rigorous bound on the spectral radius tightened step by step: ρ(A) <= ||A^(2^s)||^(1/2^s) for every s, non-increasing
# in s. X = A^(2^s) / c with log c in `logc`, so each step costs one product.
mutable struct PowerBound
    X::Matrix{ComplexF64}
    logc::Float64
    s::Int
    b::Float64
end
PowerBound(A::AbstractMatrix) = power_bound!(Matrix{ComplexF64}(A))
# the bound of X, normalising X in place (X is then owned by the bound)
function power_bound!(X::Matrix{ComplexF64})
    n0 = opnorm(X, Inf)
    n0 > 0 || return PowerBound(X, -Inf, 0, 0.0)
    X ./= n0
    return PowerBound(X, log(n0), 0, n0)
end
function tighten!(p::PowerBound, Y::AbstractMatrix{ComplexF64})
    p.b > 0 || return p
    mul!(Y, p.X, p.X)                                       # one squaring, renormalised
    t = opnorm(Y, Inf)
    t > 0 || (p.b = 0.0; return p)
    p.X .= Y ./ t
    p.logc = 2 * p.logc + log(t); p.s += 1
    p.b = exp(p.logc / 2^p.s)
    return p
end

# the same bound kept open: the power bound of A on the slow subspace before any squaring, to be tightened only as far
# as a test needs (`bound_below!`)
# (`dest`: an M x M matrix that receives the bound's work matrix, for a bound used only once; a fresh one otherwise)
function slow_power(A::AbstractMatrix, S::FastSplit;
                    dest::Union{Nothing,Matrix{ComplexF64}} = nothing)
    M = size(A, 1)
    G = S.G
    X = dest === nothing ? Matrix{ComplexF64}(undef, M, M) : dest
    copyto!(X, A)
    size(G.Λu, 1) > 0 && mul!(X, G.Ru, G.Λu * G.Lu, -1, 1)
    size(G.Λd, 1) > 0 && mul!(X, G.Rd, G.Λd * G.Ld, -1, 1)
    return power_bound!(X)
end
# true when the bound p is at or below `target`, tightened (up to `squarings` in all) only while it is
# not; the bound never grows with squarings, so the outcome is that of the full bound
function bound_below!(p::PowerBound, target::Real, Y::AbstractMatrix{ComplexF64}; squarings::Int = 3)
    while p.b > target && p.s < squarings
        tighten!(p, Y)
    end
    return p.b <= target
end

# ------------------------------------------------------------------------------------------- continued groups
#
# For fast modes that come in clusters (the pressure layers of all degrees of a chain), the continuation follows the
# invariant subspace of each group (upward and downward decaying) instead of single eigenpairs.

# true when two fast modes of one group lie within `rtol` of each other (the pairs would then be ill-conditioned)
function clustered(S::FastSplit; rtol::Real = 1e-3)
    λ = S.λ
    @inbounds for j in eachindex(λ), k in j+1:lastindex(λ)
        (real(λ[j]) < 0) == (real(λ[k]) < 0) || continue
        abs(λ[j] - λ[k]) <= rtol * max(abs(λ[j]), abs(λ[k])) && return true
    end
    return false
end

# thin orthonormal basis of the columns of X (classical Gram-Schmidt twice per column, as stable as the modified form
# and done by BLAS: the groups have a few columns, the bases up to ~140 rows)
function thin_q(X::AbstractMatrix)
    Q = Matrix{ComplexF64}(X)
    M, n = size(Q)
    c = Vector{ComplexF64}(undef, n)
    for j in 1:n
        qj = view(Q, :, j)
        if j > 1
            Qp = view(Q, :, 1:j-1); cj = view(c, 1:j-1)
            for _ in 1:2
                mul!(cj, Qp', qj)
                mul!(qj, Qp, cj, -1, 1)
            end
        end
        qj ./= norm(qj)
    end
    return Q
end

"""
    refine_group(A, R0, L0; maxit=4, tol=1e-13) -> (R, L, Λ) or nothing

Invariant subspace of A near the one spanned by R0 (right) and L0 (left, rows), by block two-sided Rayleigh-quotient
iteration: Λ = L A R with L R = I, shift μ = tr(Λ)/n, R <- (A - μ I)^-1 R and L <- L (A - μ I)^-1 (one LU), bases
re-orthonormalised and made biorthonormal. The subspace converges at the ratio of the spread of the group around μ
to its distance from the other eigenvalues, so a tight cluster converges like a single mode. Converged when
||A R - R Λ|| and ||L A - Λ L|| are below tol ||A|| (orthonormal bases); nothing when not converged or not finite.
"""
function refine_group(A::AbstractMatrix, R0::AbstractMatrix, L0::AbstractMatrix; maxit::Int = 4, tol::Real = 1e-13,
                      W::AbstractMatrix{ComplexF64} = Matrix{ComplexF64}(undef, size(A)...),
                      piv::Vector{Int} = Vector{Int}(undef, size(A, 1)))
    M = size(A, 1); n = size(R0, 2)
    n == 0 && return (Matrix{ComplexF64}(undef, M, 0), Matrix{ComplexF64}(undef, 0, M), Matrix{ComplexF64}(undef, 0, 0))
    nA = opnorm(A, Inf)
    R = thin_q(R0); Lt = thin_q(transpose(L0))
    for it in 0:maxit
        L = (transpose(Lt) * R) \ transpose(Lt)                  # rows span the left subspace, L R = I
        AR = A * R; LA = L * A
        Λ = L * AR
        res = max(opnorm(AR .- R * Λ, Inf), opnorm(LA .- Λ * L, Inf) / max(opnorm(L, Inf), 1e-300))
        all(isfinite, Λ) || return nothing
        res <= tol * nA && return (R, L, Λ)
        it == maxit && return nothing
        # inverse iteration on both sides with the shift at the group mean, one LU
        μ = tr(Λ) / n
        W .= A
        for k in 1:M
            W[k, k] -= μ
        end
        lu_small!(W, piv, M) || return nothing
        Rn = lu_solve!(Matrix{ComplexF64}(R), W, piv, M); Ln = lu_solve_t!(Matrix{ComplexF64}(Lt), W, piv, M)
        (all(isfinite, Rn) && all(isfinite, Ln)) || return nothing
        R = thin_q(Rn); Lt = thin_q(Ln)
    end
    return nothing
end

"""
    refine_groups(A, G0; kwargs...) -> FastSplit or nothing

Both groups of the fast set of A continued from G0 (`refine_group`), checked to keep the decay direction of every mode
and the mean of each group within half of its previous value; the split (Π, F, eigenvalues and eigenvectors of the
small group matrices for the per-mode uses) follows from the bases.
"""
function refine_groups(A::AbstractMatrix, G0::NamedTuple; kwargs...)
    W = Matrix{ComplexF64}(undef, size(A)...); piv = Vector{Int}(undef, size(A, 1))     # shared by both groups
    gu = refine_group(A, G0.Ru, G0.Lu; W = W, piv = piv, kwargs...); gu === nothing && return nothing
    gd = refine_group(A, G0.Rd, G0.Ld; W = W, piv = piv, kwargs...); gd === nothing && return nothing
    # same decay direction and a mean within half of the previous one
    for (Λ, Λ0, up) in ((gu[3], G0.Λu, true), (gd[3], G0.Λd, false))
        size(Λ, 1) == 0 && continue
        ev = eigvals(Λ)
        all(x -> (real(x) < 0) == up, ev) || return nothing
        m0 = tr(Λ0) / size(Λ0, 1)
        abs(tr(Λ) / size(Λ, 1) - m0) <= 0.5 * abs(m0) || return nothing
    end
    G = (nu = size(gu[3], 1), Ru = gu[1], Lu = gu[2], Λu = gu[3], Rd = gd[1], Ld = gd[2], Λd = gd[3])
    return group_split(G)
end

# FastSplit from group bases: Π = I - Σ R_g L_g, F = Σ R_g Λ_g^-1 L_g, λ the eigenvalues of the small group matrices.
# R and L are the group bases, not eigenvectors (the modes of a cluster have none that are well conditioned).
# F is not formed (0 x 0): it is only ever applied to vectors (`fast_apply`), from the groups.
function group_split(G::NamedTuple)
    M = size(G.Ru, 1)
    Π = Matrix{ComplexF64}(I, M, M)
    λ = ComplexF64[]
    for (Rg, Lg, Λg) in ((G.Ru, G.Lu, G.Λu), (G.Rd, G.Ld, G.Λd))
        size(Λg, 1) == 0 && continue
        mul!(Π, Rg, Lg, -1, 1)
        λ = vcat(λ, eigvals(Λg))
    end
    return FastSplit(λ, hcat(G.Ru, G.Rd), vcat(G.Lu, G.Ld), Π, zeros(ComplexF64, 0, 0), G)
end

"""F v for the fast operator F = Σ_g R_g Λ_g^-1 L_g of the split (S.F when it is formed, else from the groups)."""
function fast_apply(S::FastSplit, v::AbstractVecOrMat)
    isempty(S.F) || return S.F * v
    G = S.G
    out = zeros(ComplexF64, size(G.Ru, 1), size(v, 2))
    for (Rg, Lg, Λg) in ((G.Ru, G.Lu, G.Λu), (G.Rd, G.Ld, G.Λd))
        size(Λg, 1) == 0 && continue
        mul!(out, Rg, Λg \ (Lg * v), 1, 1)
    end
    return v isa AbstractVector ? vec(out) : out
end

"""
    predict_groups(Ga, Go, θ) -> group bases

Linear prediction X = X_a + θ (X_a - X_o) of the group bases, with the bases of o first brought to those of a
(R_o C and C^-1 L_o with C = L_o R_a, the change of basis within the subspace); θ as in `predict_pairs`.
"""
function predict_groups(Ga::NamedTuple, Go::NamedTuple, θ::Real)
    (Ga.nu == Go.nu && size(Ga.Λd, 1) == size(Go.Λd, 1)) || return Ga
    out = Dict{Symbol,Any}()
    for (kR, kL, kΛ) in ((:Ru, :Lu, :Λu), (:Rd, :Ld, :Λd))
        Ra = Ga[kR]; La = Ga[kL]; Ro = Go[kR]; Lo = Go[kL]
        if size(Ra, 2) == 0
            out[kR] = Ra; out[kL] = La; out[kΛ] = Ga[kΛ]
            continue
        end
        C = Lo * Ra                                          # basis of o expressed in that of a
        out[kR] = Ra .+ θ .* (Ra .- Ro * C)
        out[kL] = La .+ θ .* (La .- C \ Lo)
        out[kΛ] = Ga[kΛ]
    end
    return (nu = Ga.nu, Ru = out[:Ru], Lu = out[:Lu], Λu = out[:Λu], Rd = out[:Rd], Ld = out[:Ld], Λd = out[:Λd])
end

"""
    projector_derivative_groups(A, Ap, G) -> dΠ/dr

Derivative of the slow projector from the group bases (the block form of `projector_derivative_pairs`). For a group
with A R = R Λ, L A = Λ L, P = R L: P' = R Y + Z L with

    Λ Y - Y A = L A' (I - P),    Z Λ - A Z = (I - P) A' R,

solved after a Schur form Λ = U T U' by one deflated solve per mode, K_k = t_kk I - A + t_kk P (equal to
t_kk I - A on the complement of the group, regular); Π' = -Σ_g P_g'.

The modes of a group are clustered (the pressure layers of the degrees of a chain agree to about 1e-6), so the group
is factorised once, K = μ (I + P) - A at the mean μ of its eigenvalues, and each K_k = K + (t_kk - μ)(I + P) is solved
by refinement on those factors (`shifted_solve`); a mode where the refinement does not contract gets its own
factorisation. One factorisation per group instead of one per mode (20 per node for a chain to degree 20).
"""
function projector_derivative_groups(A::AbstractMatrix, Ap::AbstractMatrix, G::NamedTuple)
    M = size(A, 1)
    Πp = zeros(ComplexF64, M, M)
    piv = Vector{Int}(undef, M)
    K = Matrix{ComplexF64}(undef, M, M)
    for (R, L, Λ) in ((G.Ru, G.Lu, G.Λu), (G.Rd, G.Ld, G.Λd))
        n = size(Λ, 1)
        n == 0 && continue
        Sch = schur(Matrix{ComplexF64}(Λ)); T = Sch.T; U = Sch.Z
        RU = R * U; UL = U' * L
        ApRU = Ap * RU; ULAp = UL * Ap
        rhsZ = ApRU .- R * (L * ApRU)                              # (I - P) A' R U
        rhsY = ULAp .- (ULAp * R) * L                              # U' L A' (I - P)
        # K = μ (I + P) - A, factorised once per group
        μ = tr(T) / n
        mul!(K, R, L, μ, false)
        K .-= A
        for a in 1:M
            K[a, a] += μ
        end
        lu_small!(K, piv, M) || throw(LinearAlgebra.SingularException(0))
        # all modes at once: with E = T - μ I, Z T - A Z = C is K Z + Z E = C on the complement of the group, solved by
        # Z <- K^-1 (C - Z E) (exact after n steps for the strictly upper part of E, contracting at |t_kk - μ| ||K^-1||
        # for its diagonal); per mode (`shifted_solve`) when that does not settle
        E = T - μ * I
        Z = block_shifted(K, piv, rhsZ, E, false, n)
        Yt = block_shifted(K, piv, transpose(rhsY), transpose(E), true, n)
        if Z === nothing || Yt === nothing
            Z = zeros(ComplexF64, M, n); Y = zeros(ComplexF64, n, M)
            for k in 1:n
                z = rhsZ[:, k]
                for j in 1:k-1
                    z .-= T[j, k] .* view(Z, :, j)
                end
                Z[:, k] .= shifted_solve(A, R, L, T[k, k], z, K, piv, false)
            end
            for k in n:-1:1
                y = rhsY[k, :]
                for j in k+1:n
                    y .-= T[k, j] .* view(Y, j, :)
                end
                Y[k, :] .= shifted_solve(A, R, L, T[k, k], y, K, piv, true)
            end
        else
            Y = transpose(Yt)
        end
        mul!(Πp, RU, Y, -1, 1); mul!(Πp, Z, UL, -1, 1)        # Π' -= R U Y + Z U' L
    end
    return Πp
end

# Z with K Z + Z E = C (trans = false; K^T Z + Z E = C for trans = true) by Z <- K^-1 (C - Z E) on the factors (Kf,
# piv) of K; nothing unless the change falls below 1e-11 of Z (after n steps it must contract; it stops at rounding).
function block_shifted(Kf::AbstractMatrix, piv::Vector{Int}, C::AbstractMatrix, E::AbstractMatrix, trans::Bool,
                       n::Int)
    M = size(Kf, 1)
    solve!(X) = trans ? lu_solve_t!(X, Kf, piv, M) : lu_solve!(X, Kf, piv, M)
    Cm = Matrix{ComplexF64}(C)
    Z = solve!(copy(Cm))
    W = similar(Z)
    prev = Inf
    for it in 1:n+8
        copyto!(W, Cm); mul!(W, Z, E, -1, 1)
        solve!(W)
        d = 0.0; nz = 0.0
        @inbounds for j in eachindex(W)
            d = max(d, abs(W[j] - Z[j])); nz = max(nz, abs(W[j]))
        end
        Z, W = W, Z
        d <= 4 * eps() * nz && return Z                    # converged to rounding
        if it > n
            d > 0.5 * prev && return d <= 1e-11 * nz ? Z : nothing
            prev = d
        end
    end
    return nothing
end

# x with K_t x = b (trans = false) or transpose(K_t) x = b (trans = true), K_t = t (I + R L) - A, by refinement on
# the factors (Kf, piv) of K_μ for a nearby shift μ. Stops when the correction falls to rounding or stops contracting;
# accepted when the last correction is below 1e-11 of x, otherwise K_t is factorised and solved directly.
function shifted_solve(A::AbstractMatrix, R::AbstractMatrix, L::AbstractMatrix, t::Number, b::AbstractVector,
                       Kf::AbstractMatrix, piv::Vector{Int}, trans::Bool)
    M = size(A, 1)
    solve!(v) = trans ? lu_solve_t!(v, Kf, piv, M) : lu_solve!(v, Kf, piv, M)
    apply(v) = trans ? t .* (v .+ transpose(L) * (transpose(R) * v)) .- transpose(A) * v :
                       t .* (v .+ R * (L * v)) .- A * v
    x = solve!(Vector{ComplexF64}(b))
    prev = Inf; last = Inf
    for _ in 1:8
        d = solve!(b .- apply(x))
        x .+= d
        last = norm(d)
        (last <= 4 * eps() * norm(x) || last > 0.5 * prev) && break
        prev = last
    end
    last <= 1e-11 * norm(x) && return x
    W = t .* (R * L) .- A
    for a in 1:M
        W[a, a] += t
    end
    pw = Vector{Int}(undef, M)
    lu_small!(W, pw, M) || throw(LinearAlgebra.SingularException(0))
    return trans ? lu_solve_t!(Vector{ComplexF64}(b), W, pw, M) : lu_solve!(Vector{ComplexF64}(b), W, pw, M)
end

# derivative at the midpoint of the cubic Hermite interpolant of Π from the values and derivatives at the nodes
# (h: cell size in the units of the derivatives); exact for quartics, so its error is O(h^4) like the cell's
hermite_mid_derivative(Πa, Πpa, Πb, Πpb, h::Real) = (1.5 / h) .* (Πb .- Πa) .- 0.25 .* (Πpa .+ Πpb)

# second-order differences of the matrix along r (A0: the matrix at x itself, already known)
const D2_CENTRAL = ((-1, -0.5), (1, 0.5))
const D2_FORWARD = ((0, -1.5), (1, 2.0), (2, -0.5))
const D2_BACKWARD = ((0, 1.5), (-1, -2.0), (-2, 0.5))
function matrix_derivative(Afr, x::Real, ε::Real, stencil, A0::AbstractMatrix)
    D = zeros(ComplexF64, size(A0))
    for (k, w) in stencil
        if k == 0
            D .+= w .* A0
        else
            X = Afr(x + k * ε)
            @inbounds for j in eachindex(D)
                D[j] += w * X[j]
            end
        end
    end
    D ./= ε
    return D
end

"""
    PointFit

Quantities of the fast/slow split at one point of a cell: split, Π' (non-dimensional), the slow-coordinate map
L_s = G^-1 E0' Π (k x M), the slow matrix B (k x k), the deviation operator Dev = I - F Π' Π and the map
Kmap = G^-1 E0' Π' (k x M): Kmap r_j couples the boundary-layer amplitude of mode j into the slow equations. At a
cell midpoint only B is formed (`point_fit(...; full = false)`; L_s, Dev and Kmap are then empty).
"""
struct PointFit
    S::FastSplit
    Πp::Matrix{ComplexF64}
    Ls::Matrix{ComplexF64}
    B::Matrix{ComplexF64}
    Dev::Matrix{ComplexF64}
    Kmap::Matrix{ComplexF64}
end

const EMPTY_CM = Matrix{ComplexF64}(undef, 0, 0)

"""
    FittedCell

Fitted group cell (`fitted_piece_rows!`): `nf` fast modes, the cell frame `d`, the kept slow slots `kept`, the
slow-coordinate data at a, m and b (`PointFit`), the fast eigenvalues at the midpoint `λ`, the size `h` and the route of
the split (:tracked or :schur).
"""
struct FittedCell <: GapCell
    nf::Int
    d
    kept
    Pa
    Pm
    Pb
    λ
    h
    route::Symbol
end
cell_heating(c::FittedCell, fs, sol, i::Int, ch, ω::Real; layer_tol::Real = 1e-12, T = nothing) =
    c.nf > 0 ? fitted_cell_heating(fs, sol, i, c, ch, ω; layer_tol = layer_tol) :
    simpson_cell_heating(fs, sol, i, ch, ω; T = T)
cell_stage(c::FittedCell, fs, sol, i::Int, ch) = fitted_stage(fs, sol, i, c)
cell_cost(c::FittedCell, fitted_cost::Real) = c.nf > 0 ? Float64(fitted_cost) : 1.0

# F Π' = Rg LΠp with F = Σ_g R_g Λ_g^-1 L_g over the upward and downward decaying groups of the split (`S.G`), so
# rank nf. The group bases are used, not the eigenvectors S.R, S.L: for clustered fast modes (the pressure layers of
# the degrees of a chain) the eigenvectors of a Schur split come from a back-substitution that divides by differences
# of nearly equal eigenvalues, are ill-conditioned and at isolated frequencies Inf or NaN (the cell then failed and fell
# back to plain rows); and for a split built from groups (`group_split`) S.R, S.L are group bases whose Λ_g is not
# diagonal, so L ./ λ is not Λ^-1 L. For pairs (Λ_g diagonal) this is R Λ^-1 L Π' as before.
function fast_factors(S::FastSplit, Πp::AbstractMatrix)
    G = S.G; nu = G.nu::Int
    # one mode per group (a single degree): no cluster, Λ_g is 1 x 1, and the per-mode form is exact and cheaper
    (nu <= 1 && size(G.Λd, 1) <= 1) && return S.R, (S.L ./ S.λ) * Πp
    Rg = hcat(G.Ru, G.Rd)::Matrix{ComplexF64}
    X = (vcat(G.Lu, G.Ld) * Πp)::Matrix{ComplexF64}
    nu > 0 && (X[1:nu, :] = G.Λu \ X[1:nu, :])
    size(G.Λd, 1) > 0 && (X[nu+1:end, :] = G.Λd \ X[nu+1:end, :])
    return Rg, X
end

# The slow projector has rank-nf complement, Π = I - R L with the group bases (R = [R_u R_d], L = [L_u; L_d], nf fast
# modes), so every quantity is formed from rank-nf corrections, O(M^2 nf) instead of O(M^3): G = I - R_k L_k with
# G^-1 = I + R_k C^-1 L_k, C = I - L_k R_k (Woodbury; R_k, L_k the kept rows and columns), Π A Π E0 from A R, and so on.
function point_fit(A::AbstractMatrix, S::FastSplit, Πp::AbstractMatrix, kept::Vector{Int}; maxcond::Real = Inf,
                   full::Bool = true)
    M = size(A, 1); k = length(kept)
    G = S.G
    # S.G is a NamedTuple field of abstract type: assert the types so that the loops below are compiled
    R = hcat(G.Ru, G.Rd)::Matrix{ComplexF64}; L = vcat(G.Lu, G.Ld)::Matrix{ComplexF64}
    nf = size(R, 2)
    Rk = R[kept, :]; Lk = L[:, kept]
    C = Matrix{ComplexF64}(I, nf, nf); mul!(C, Lk, Rk, -1, 1)
    Cf = lu!(C; check = false)
    issuccess(Cf) || return nothing
    CiLk = Cf \ Lk                                                # nf x k
    applyGi(X) = mul!(X, Rk, CiLk * X, 1, 1)                      # X <- G^-1 X (k rows)
    if isfinite(maxcond)
        # condition number in the 1-norm (within a factor k of the 2-norm one): no SVD
        Gm = Rk * Lk; Gim = Rk * CiLk
        @inbounds for b in 1:k, a in 1:k
            Gm[a, b] = (a == b ? 1 : 0) - Gm[a, b]; Gim[a, b] = (a == b ? 1 : 0) + Gim[a, b]
        end
        opnorm(Gm, 1) * opnorm(Gim, 1) < maxcond || return nothing
    end
    AR = A * R
    T = A[:, kept]; mul!(T, AR, Lk, -1, 1)                       # A Π E0 (M x k)
    inner = T[kept, :]; mul!(inner, Rk, L * T, -1, 1)            # Π A Π E0, kept rows
    ΠpE0 = Πp[:, kept]
    mul!(inner, Rk, L * ΠpE0, 1, 1)                              # - Π Π' E0 = -Π'_kk + R_k (L Π' E0)
    @inbounds for (jj, j) in enumerate(kept), (ii, i) in enumerate(kept)
        inner[ii, jj] -= Πp[i, j]
    end
    Rf, LΠp = fast_factors(S, Πp)                                # F Π' = Rf LΠp
    LΠpR = LΠp * R
    W = LΠp[:, kept]; mul!(W, LΠpR, Lk, -1, 1)                   # F Π' Π E0 = Rf W
    Πpk = Πp[kept, :]
    mul!(inner, Πpk * Rf, W, 1, 1)                               # + Π' F Π' Π E0
    Bm = applyGi(inner)
    # the midpoint of a cell needs B only (`full = false`)
    full || return PointFit(S, Πp, EMPTY_CM, Bm, EMPTY_CM, EMPTY_CM)
    Πk = Rk * L                                                  # E0' Π = E0' - R_k L
    @inbounds for (ii, i) in enumerate(kept), b in 1:M
        Πk[ii, b] = (b == i ? 1 : 0) - Πk[ii, b]
    end
    Ls = applyGi(Πk)
    D = copy(LΠp); mul!(D, LΠpR, L, -1, 1)                       # LΠp Π
    Dev = Rf * D
    @inbounds for b in 1:M, a in 1:M
        Dev[a, b] = (a == b ? 1 : 0) - Dev[a, b]
    end
    Kmap = applyGi(Πpk)
    return PointFit(S, Πp, Ls, Bm, Dev, Kmap)
end

"""
    cell_frame(A) -> d

Diagonal scaling of the balanced form of A (LAPACK gebal, scaling only): A~ = D^-1 A D with D = Diagonal(d). The
fitted cell works in the frame of its midpoint matrix, where a fluid node no longer mixes an entry 1/mu ~ 1e16 with
entries of order one, so products such as Pi A Pi keep their digits.
"""
cell_frame(A::AbstractMatrix) = LAPACK.gebal!('S', Matrix{ComplexF64}(A))[3]

# similarity transform into the frame d: X~ = D^-1 X D
to_frame(X::AbstractMatrix, d::AbstractVector) = (1 ./ d) .* X .* transpose(d)

# decay across the cell (|Re λ| h at both nodes) above which every layer has died out to rounding (exp(-40) ~ 4e-18)
const GROUP_DECAY = 40.0

"""
    group_cell(Sa, Sm, Sb, h, tau) -> Bool

True when a cell can take the group rows (`fitted_rows_group`): the nodes and the midpoint split the fast set into the
same numbers of upward and downward decaying modes, and every fast mode decays by more than
exp(-max(tau/2, GROUP_DECAY)) across the cell at both nodes. Each layer has then died out to rounding at the far node,
so the exact fast rows reduce to zero layer amplitude there and need only the invariant subspaces of the two groups,
not single eigenpairs. With the default tau = 200 every cell that passes `fast_candidates` at its nodes also passes the
decay test; a cell that fails is a plain Hermite-Simpson cell.
"""
function group_cell(Sa::FastSplit, Sm::FastSplit, Sb::FastSplit, h::Real, tau::Real)
    Sa.G.nu == Sm.G.nu == Sb.G.nu || return false
    decay(S) = minimum(x -> abs(real(x)), S.λ) * h               # weakest decay over the cell, |Re λ| h
    return min(decay(Sa), decay(Sb)) > max(tau / 2, GROUP_DECAY)
end

"""
    fitted_rows_group(Pa, Pm, Pb, kept, h, M; upper=1:M÷2) -> (Cu, Du, Cl, Dl)

Rows of a fitted cell whose layers have all decayed across it (`group_cell`): Hermite-Simpson on the slow
coordinates, the layer of the upward-decaying group attached at node a and that of the downward-decaying group at node
b coupled into them in closed form (-K F_u(a) and +K F_d(b), with F_g = R_g Λ_g^-1 L_g of the node the layer sits
at), and the exact fast rows reduced to L_u(b) Dev_b y_b = 0 (block row of b) and L_d(a) Dev_a y_a = 0 (block row
of a). This is the exact per-mode cell (one row c_hat(b) = exp(∫λ) c_hat(a) per mode) with every exp(∫λ) = 0, the
coupling evaluated at the node the layer sits at.
"""
function fitted_rows_group(Pa::PointFit, Pm::PointFit, Pb::PointFit, kept::Vector{Int}, h::Real, M::Int;
                           upper::AbstractVector{Int} = 1:M÷2, ws::Union{Nothing,FitWork} = nothing,
                           colscale::Union{Nothing,AbstractVector} = nothing)
    H = M ÷ 2
    k = length(kept)
    w = work_for(ws, M)
    # Hermite-Simpson on the slow coordinates (as `simpson_cell`), then on the node states through L_s
    Cσ = blk(w.B[1], k, k); Dσ = blk(w.B[2], k, k)
    mul!(Cσ, Pm.B, Pa.B); mul!(Dσ, Pm.B, Pb.B)
    c1 = h / 6; c2 = h / 3; c3 = h^2 / 12
    @inbounds for b in 1:k, a in 1:k
        m = c2 * Pm.B[a, b]; δ = a == b ? 1 : 0
        Cσ[a, b] = δ + c1 * Pa.B[a, b] + m + c3 * Cσ[a, b]
        Dσ[a, b] = -δ + c1 * Pb.B[a, b] + m - c3 * Dσ[a, b]
    end
    Cs = blk(w.B[3], k, M); Ds = blk(w.B[4], k, M)
    mul!(Cs, Cσ, Pa.Ls); mul!(Ds, Dσ, Pb.Ls)
    # layer coupling into the slow rows: upward group at a, downward group at b
    Ga = Pa.S.G; Gb = Pb.S.G
    nua = Ga.nu; ndb = size(Gb.Λd, 1)
    if nua > 0
        T = blk(w.B[5], k, nua); mul!(T, Pa.Kmap, Ga.Ru)
        mul!(Cs, T, Ga.Λu \ (Ga.Lu * Pa.Dev), -1, 1)
    end
    if ndb > 0
        T = blk(w.B[5], k, ndb); mul!(T, Pb.Kmap, Gb.Rd)
        mul!(Ds, T, Gb.Λd \ (Gb.Ld * Pb.Dev), 1, 1)
    end
    Fa = Ga.Ld * Pa.Dev; Fb = Gb.Lu * Pb.Dev                      # fast rows: zero layer amplitude at the far node
    nd = size(Fa, 1); nu = size(Fb, 1)
    isup = falses(M); isup[upper] .= true
    Cu = zeros(ComplexF64, H, M); Du = zeros(ComplexF64, H, M); Cl = zeros(ComplexF64, H, M); Dl = zeros(ComplexF64, H, M)
    (count(i -> isup[i], kept) + nd == H && k - count(i -> isup[i], kept) + nu == H) ||
        error("fitted_rows_group: rows per half do not match the node size")
    # slow rows into the upper or lower half by slot, fast rows after them; columns scaled out of the frame
    @inbounds for b in 1:M
        sc = colscale === nothing ? 1.0 : colscale[b]
        iu = 0; il = 0
        for (r, slot) in enumerate(kept)
            if isup[slot]
                iu += 1; Cu[iu, b] = Cs[r, b] * sc; Du[iu, b] = Ds[r, b] * sc
            else
                il += 1; Cl[il, b] = Cs[r, b] * sc; Dl[il, b] = Ds[r, b] * sc
            end
        end
        for r in 1:nd
            Cu[iu+r, b] = Fa[r, b] * sc
        end
        for r in 1:nu
            Dl[il+r, b] = Fb[r, b] * sc
        end
    end
    return Cu, Du, Cl, Dl
end

# projector ratio |λ| / (|Π'| / |Π|) of `sep`
# (Frobenius norms: a threshold test, no need for the spectral norm and its SVD)
separation(S::FastSplit, Πp) = minimum(abs.(S.λ)) / (norm(Πp) / max(norm(S.Π), 1.0))

# node data of the piece path: split, Π', usable (separation >= sep), bound g >= |λ_{nf+1}|
struct NodeSplit
    S::FastSplit
    Πp::Matrix{ComplexF64}
    ok::Bool
    g::Float64                              # |λ_{nf+1}| from a Schur form, or NaN for a continued node (bound in pb)
    pb::Union{Nothing,PowerBound}           # power bound of the slow subspace of a continued node, tightened lazily
end
NodeSplit(S, Πp, ok, g) = NodeSplit(S, Πp, ok, g, nothing)
# |λ| of every slow mode of node e at most `target`: exact for a Schur node, the lazily tightened bound otherwise (up to
# six squarings: a bound that fails at three sends the cell to Schur forms, three of them, against at most three more
# products here; at 48 % melt 5 of 25 such cells then stay on the continued route)
slow_below!(e::NodeSplit, target::Real, Y) = e.pb === nothing ? e.g <= target :
                                              bound_below!(e.pb, target, Y; squarings = 6)

"""
    fitted_piece_rows!(rows, fs, A, n, gaps, P; tau=200, gap=4, sep=1e3, fit_track=true, scratch=nothing)

Rows of the consecutive cells `gaps` (gap indices) of one piece P with the fitted group rule, sharing the work between
cells: one frame for the piece (balancing of its middle node), and the split, projector derivative and slow-coordinate
data of each node computed once for the two cells that share it (cached per number of fast modes). `rows` =
(Cu, Du, Cl, Dl, nfast, cellinfo) is filled in place at the indices `gaps`; returns `nothing`.

A cell is fitted with the largest fast set that holds at both nodes (`fast_candidates`: decay over the cell, gap to
the slow modes, mode counts), is separated from the material scale at both nodes (`sep`, cond G < 1e8), keeps the gap
at the midpoint and passes `group_cell`; otherwise it is a plain Hermite-Simpson cell.

Two routes find the fast set of a node:
  - Schur route: ordered Schur form of the node (`schur_point`, `split_point`). The candidate test needs only
    eigenvalues, so the Schur vectors are formed only once both nodes have a candidate; a power bound on ρ(A) skips
    the eigenvalues of most cells that cannot have a fast set (`below_tau`).
  - continued route (`fit_track`, default): the next cell of a fitted run continues the fast set of its left node to
    its right node and its midpoint from a linear prediction (`predict_pairs` / `predict_groups`) and a few
    refinement steps (`refine_pairs` / `refine_groups`). Π' at the right node follows from the refined basis
    (`projector_derivative_pairs` / `_groups`), the slow eigenvalues enter through a lazily tightened power bound
    (`slow_power`, never below them). The route is taken only when no larger fast set can exist, so it picks the set
    the Schur route would pick. Any failed test sends the cell back to the Schur route.
Pairs (single eigenpairs) are continued while the fast modes are well apart; clustered modes (`clustered`: the
pressure layers of the degrees of a chain) are continued as the two group subspaces. The midpoint derivative Π'_m is
that of the cubic Hermite interpolant of Π between the nodes (`hermite_mid_derivative`, O(h^4) like the cell).

`scratch` = (ws, P1, P2) shares the work matrices (at least M x M) between the pieces of a solve.
"""
function fitted_piece_rows!(rows, fs, A::Vector, n, gaps::AbstractVector{Int}, P;
                            tau::Real = 200.0, gap::Real = 4.0, sep::Real = 1e3, fit_track::Bool = true,
                            scratch = nothing)
    Cu, Du, Cl, Dl, nfast, cellinfo = rows
    fg = fs.grid; sc = fs.scales; m = fs.material
    ωs = fs.σ / sc.ω0
    kw = (inertial_terms = fs.inertial_terms,)
    ch = as_chain(n)
    nodes = gaps[1]:gaps[end]+1
    M = size(A[nodes[1]], 1)
    upper = block_layout(P.cls, ch).upper
    if scratch === nothing
        ws = FitWork(M); P1 = zeros(ComplexF64, M, M); P2 = similar(P1)
    else
        ws = scratch.ws; P1 = view(scratch.P1, 1:M, 1:M); P2 = view(scratch.P2, 1:M, 1:M)
    end
    # one balanced frame for the whole piece (that of its middle node): states in the frame are y ./ d
    d = cell_frame(A[nodes[cld(length(nodes), 2)]])
    sdv = 1 ./ d
    # buffers reused cell to cell: Abuf/Afrbuf hold A(x) and its frame copy for the difference stencils (overwritten
    # by the next call), Ambuf/Ãmbuf the midpoint matrix, Xmid the work matrix of the midpoint's slow bound
    Abuf = Matrix{ComplexF64}(undef, M, M); Afrbuf = similar(Abuf)
    Ambuf = similar(Abuf); Ãmbuf = similar(Abuf); Xmid = similar(Abuf)
    function to_frame_mid(X)
        @inbounds for b in 1:M, a in 1:M
            Ãmbuf[a, b] = sdv[a] * X[a, b] * d[b]
        end
        return Ãmbuf
    end
    function Afr(x)                                   # A(x) in the frame of the piece
        node_matrix!(Abuf, material_at(m, x, P), x, P.cls, ωs, ch, sc; kw...)
        @inbounds for b in 1:M, a in 1:M
            Afrbuf[a, b] = sdv[a] * Abuf[a, b] * d[b]
        end
        return Afrbuf
    end
    Ãn = Dict(i => to_frame(A[i], d) for i in nodes)
    normn = Dict(i => opnorm(Ãn[i], Inf) for i in nodes)
    hcell(i) = fg.r[i+1] - fg.r[i]

    # ---- per-node data, computed on demand and cached for the neighbouring cell
    # Schur form (only where a fast set is possible: |λ| <= ||A||_inf, so cells with ||A|| h <= tau never need one)
    spn = Dict{Int,SchurPoint}()
    node_schur(i) = get!(() -> schur_point(Ãn[i]), spn, i)
    # true when ρ(Ã_i) <= lim follows from the power bound of node i, tightened (one product per step, at most 6)
    # while it still falls by 20 % per step; the bound is kept for the other cell of the node
    pbn = Dict{Int,PowerBound}()
    function below_tau(i, lim)
        p = get!(() -> PowerBound(Ãn[i]), pbn, i)
        while p.b > lim && p.s < 6
            b0 = p.b
            tighten!(p, P1)
            p.b > 0.8 * b0 && break
        end
        return p.b <= lim
    end
    # eigenvalues by decreasing magnitude: from the Schur form when it exists, else LAPACK without vectors
    # (about 2.5 times cheaper; most cells past the norm gate have no fast candidate and never need the vectors)
    valn = Dict{Int,Vector{ComplexF64}}()
    function node_vals(i)
        haskey(spn, i) && return spn[i].vals
        get!(valn, i) do
            v = eigvals!(Matrix{ComplexF64}(Ãn[i]))
            v[sortperm(abs.(v); rev = true)]
        end
    end
    # dA/dr in the frame (second-order differences: central inside the piece, one-sided at its ends)
    function node_derivative(i)
        if i == nodes[1]
            return matrix_derivative(Afr, fg.r[i], 1e-5 * hcell(i), D2_FORWARD, Ãn[i]) .* sc.R0
        elseif i == nodes[end]
            return matrix_derivative(Afr, fg.r[i], 1e-5 * hcell(i - 1), D2_BACKWARD, Ãn[i]) .* sc.R0
        end
        return matrix_derivative(Afr, fg.r[i], 1e-5 * min(hcell(i - 1), hcell(i)), D2_CENTRAL, Ãn[i]) .* sc.R0
    end
    Apn = Dict{Int,Matrix{ComplexF64}}()
    # split per (node, fast-set size): split, Π', separation test, slow bound (exact |λ_{nf+1}| on the Schur route)
    split_cache = Dict{Tuple{Int,Int},NodeSplit}()
    function node_split(i, nf)
        get!(split_cache, (i, nf)) do
            Ap = get!(() -> node_derivative(i), Apn, i)
            sp = node_schur(i)
            S, Πp = split_point(sp, Ap, nf)
            NodeSplit(S, Πp, separation(S, Πp) >= sep, abs(sp.vals[nf+1]))
        end
    end
    # continued route: node i from predicted pairs or group bases (nothing when the refinement fails); the slow
    # eigenvalues are then known only through the power bound of A on the slow subspace
    function continued_node(i, nf, S, grp::Bool)
        S === nothing && return nothing
        Ap = get!(() -> node_derivative(i), Apn, i)
        Πp = grp ? projector_derivative_groups(Ãn[i], Ap, S.G) : projector_derivative_pairs(Ãn[i], Ap, S)
        return split_cache[(i, nf)] = NodeSplit(S, Πp, separation(S, Πp) >= sep, NaN, slow_power(Ãn[i], S))
    end
    function node_from_pairs(i, nf, λ0, R0, L0)
        pr = refine_pairs(Ãn[i], λ0, R0, L0)
        pr === nothing && return nothing
        return continued_node(i, nf, pairs_split(pr...), false)
    end
    node_from_groups(i, nf, G0) = continued_node(i, nf, refine_groups(Ãn[i], G0), true)
    # node i = j + 1 continued from node j, extrapolated linearly from j - 1 and j when both are known
    function node_track(i, j, nf)
        haskey(split_cache, (i, nf)) && return split_cache[(i, nf)]
        Sj = split_cache[(j, nf)].S
        k = j - 1
        known = k in nodes && haskey(split_cache, (k, nf))
        if clustered(Sj)
            pred = known ? predict_groups(Sj.G, split_cache[(k, nf)].S.G, hcell(j) / hcell(k)) : Sj.G
            return node_from_groups(i, nf, pred)
        end
        pred = known ? predict_pairs(Sj, split_cache[(k, nf)].S, hcell(j) / hcell(k)) : (Sj.λ, Sj.R, Sj.L)
        return node_from_pairs(i, nf, pred...)
    end
    small_blk = M <= SMALL_BLOCK
    # slow slots kept per (fast-set size, upward count), fixed for the piece from its middle node (so neighbouring
    # cells share them); nup is part of the key since dropped_slots depends on the up/down split
    kept_cache = Dict{Tuple{Int,Int},Vector{Int}}()
    function kept_slots(nf, nup)
        get!(kept_cache, (nf, nup)) do
            im = nodes[cld(length(nodes), 2)]
            S = node_split(im, nf).S
            setdiff(1:M, dropped_slots(hcat(S.G.Ru, S.G.Rd), vcat(S.G.Lu, S.G.Ld), nup, nf - nup, M; upper = upper))
        end
    end
    # slow-coordinate data of a node (nothing when cond G > 1e8)
    point_cache = Dict{Tuple{Int,Int},Union{Nothing,PointFit}}()
    function node_point(i, nf, kept)
        get!(point_cache, (i, nf)) do
            ns = split_cache[(i, nf)]
            point_fit(Ãn[i], ns.S, ns.Πp, kept; maxcond = 1e8)
        end
    end

    # ---- cells
    # group rows of cell i, scaled out of the frame; `route` (:tracked or :schur) is kept for diagnostics
    function emit!(i, nf, kept, Pa, Pm, Pb, Sm, h, route)
        Cu[i], Du[i], Cl[i], Dl[i] = fitted_rows_group(Pa, Pm, Pb, kept, h, M; upper = upper, ws = ws, colscale = sdv)
        cellinfo[i] = FittedCell(nf, d, kept, Pa, Pm, Pb, Sm.λ, h, route)
        nfast[i] = nf
        return true
    end
    # continued route for cell i = (a, b) with the fast set (nf, nup) of node a: true when the cell is fitted
    function tracked_cell!(i, a, b, h, Am, nf, nup, kept)
        ea = split_cache[(a, nf)]
        eb = node_track(b, a, nf)
        eb === nothing && return false
        # both nodes: decay over the cell, mode counts, separation, slow modes below |λ|/gap and tau/h
        for e in (ea, eb)
            λ = e.S.λ
            (minimum(x -> abs(real(x)), λ) * h > tau && count(x -> real(x) < 0, λ) == nup && e.ok &&
             slow_below!(e, min(minimum(abs, λ) / gap, tau / h), P2)) || return false
        end
        Pa = node_point(a, nf, kept); Pb = node_point(b, nf, kept)
        (Pa === nothing || Pb === nothing) && return false
        # midpoint: interpolated from the two nodes (θ = -1/2), refined, then its gap
        Ãm = to_frame_mid(Am)
        if clustered(ea.S)
            Sm = refine_groups(Ãm, predict_groups(ea.S.G, eb.S.G, -0.5))
            Sm === nothing && return false
        else
            pm = refine_pairs(Ãm, predict_pairs(ea.S, eb.S, -0.5)...)
            pm === nothing && return false
            Sm = pairs_split(pm...)
        end
        bound_below!(slow_power(Ãm, Sm; dest = Xmid), minimum(abs, Sm.λ) / gap, P2) || return false
        group_cell(Pa.S, Sm, Pb.S, h, tau) || return false
        Πpm = hermite_mid_derivative(ea.S.Π, ea.Πp, eb.S.Π, eb.Πp, h)
        Pm = point_fit(Ãm, Sm, Πpm, kept; full = false)
        Pm === nothing && return false
        return emit!(i, nf, kept, Pa, Pm, Pb, Sm, h, :tracked)
    end
    # Schur route for cell i: candidates that hold at both nodes, largest first; true when the cell is fitted
    function schur_cell!(i, a, b, h, rm, Am)
        # none can exist where ρ(A) h <= tau at a node, which the power bound shows for most cells past the norm
        # gate before any eigenvalue (blocks of SMALL_BLOCK states or fewer: the Schur form costs microseconds, no gate)
        nofast = !small_blk && (below_tau(a, tau / h) || below_tau(b, tau / h))
        nofast && return false
        # a node whose settled bound is still 10 tau / h or more almost always has a fast set (|λ| h ~ 1e5 in the
        # mush): its Schur form is needed anyway, so the eigenvalues are taken from it
        vals(j) = (small_blk || pbn[j].b * h >= 10 * tau) ? node_schur(j).vals : node_vals(j)
        ca = fast_candidates(vals(a), h; tau = tau, gap = gap, M = M)
        cb = isempty(ca) ? ca : fast_candidates(vals(b), h; tau = tau, gap = gap, M = M)
        for (nf, nup) in ca
            (nf, nup) in cb || continue
            (node_split(a, nf).ok && node_split(b, nf).ok) || continue
            kept = kept_slots(nf, nup)
            Pa = node_point(a, nf, kept); Pb = node_point(b, nf, kept)
            (Pa === nothing || Pb === nothing) && continue
            Ãm = to_frame_mid(Am)
            spm = schur_point(Ãm)
            abs(spm.vals[nf]) >= gap * abs(spm.vals[nf+1]) || continue
            Sm, Πpm = split_point(spm, matrix_derivative(Afr, rm, 1e-5 * hcell(i), D2_CENTRAL, Ãm) .* sc.R0, nf)
            group_cell(Pa.S, Sm, Pb.S, h, tau) || continue
            Pm = point_fit(Ãm, Sm, Πpm, kept; full = false)
            Pm === nothing && continue
            emit!(i, nf, kept, Pa, Pm, Pb, Sm, h, :schur)
            return (nf, nup, kept)
        end
        return false
    end

    prev = nothing                                    # (nf, nup, kept) of the previous cell when it was fitted
    for i in gaps
        a, b = i, i + 1
        h = hcell(i) / sc.R0
        rm = 0.5 * (fg.r[a] + fg.r[b])
        Am = node_matrix!(Ambuf, material_at(m, rm, P), rm, P.cls, ωs, ch, sc; kw...)
        done = false
        # |λ| <= ||A||_inf: no fast set is possible unless both nodes pass the norm gate
        if min(normn[a], normn[b]) * h > tau
            # 1. continue the fast set of the previous fitted cell
            fit_track && prev !== nothing && (done = tracked_cell!(i, a, b, h, Am, prev...))
            # 2. start of a fitted run: largest fast set of node a from its Schur form, continued to node b and the
            #    midpoint (one Schur form instead of three)
            if !done && fit_track && prev === nothing && !(!small_blk && below_tau(a, tau / h))
                ca = fast_candidates(node_schur(a).vals, h; tau = tau, gap = gap, M = M)
                if !isempty(ca)
                    nf, nup = ca[1]
                    if node_split(a, nf).ok
                        done = tracked_cell!(i, a, b, h, Am, nf, nup, kept_slots(nf, nup))
                        done && (prev = (nf, nup, kept_slots(nf, nup)))
                    end
                end
            end
            # 3. Schur forms at both nodes and the midpoint
            if !done
                res = schur_cell!(i, a, b, h, rm, Am)
                res === false || (prev = res; done = true)
            end
        end
        # 4. plain Hermite-Simpson
        if !done
            Cu[i], Du[i], Cl[i], Dl[i] = simpson_rows(A[a], Am, A[b], h, upper, P1, P2)
            cellinfo[i] = PlainCell()
            prev = nothing
        end
    end
    return nothing
end


# scratch storage of `fitted_piece_rows!` for the slaved rule (its stub is in slaved.jl)
fitted_scratch(M::Int, P1, P2) = (ws = FitWork(M), P1 = P1, P2 = P2)

# ---- heating and midpoint stage of a fitted cell

"""
    fitted_cell_heating(fs, sol, i, inf, n, ω; layer_tol=1e-12) -> 4-vector

Heating channels of the fitted group cell i -> i+1 (shell integrals, W per |U_T|^2 divided by 4 pi as in
`face_heating`), summed over the degree blocks of the chain `n` (the channels of different degrees are orthogonal
over the sphere): Simpson's rule on the slow part plus the layer of each group (`group_layer_heating`). A layer whose
amplitude at its node is below `layer_tol` times the node state (||c|| ||R_g|| <= layer_tol ||y||, in the cell
frame) is left out: inside a piece the layers of the previous cell have decayed by exp(-tau) and only rounding is
left, and the error made is at most of order layer_tol L / h of the cell's slow heating (L the scale of the
material, h the cell size); 0 keeps every layer.
"""
function fitted_cell_heating(fs, sol, i::Int, inf, n, ω::Real; layer_tol::Real = 1e-12)
    fg = fs.grid; m = fs.material; sc = fs.scales
    ch = as_chain(n); K = nblocks(ch); ls = ch.degrees
    P = fs.pieces[fg.piece[i+1]]
    porous = P.cls === :mush
    sl = node_slots(P.cls); M = block_layout(P.cls, ch).M        # spheroidal and toroidal slots
    d = inf.d; h = inf.h; hp = h * sc.R0
    ra, rb = fg.r[i], fg.r[i+1]; rm = 0.5 * (ra + rb)
    za = sol.z[i]; zb = sol.z[i+1]
    ỹa = za ./ d; ỹb = zb ./ d                              # node states in the cell frame
    Pa, Pm, Pb = inf.Pa, inf.Pm, inf.Pb
    kept = inf.kept
    # slow coordinates at the nodes, Hermite-Simpson stage value at the midpoint
    σa = Pa.Ls * ỹa; σb = Pb.Ls * ỹb
    σm = 0.5 .* (σa .+ σb) .+ (h / 8) .* (Pa.B * σa .- Pb.B * σb)
    mts = (fs.mat[i], material_at(m, rm, P), fs.mat[i+1])
    # states carry the toroidal W of a rotating chain next to the spheroidal blocks (`chain_state`)
    dens(mt, r, X, Xp) = chain_densities(mt, r, ch, ω, X, Xp, porous)
    form(mt, r, X, Xp, Y, Yp) = chain_form(mt, r, ch, ω, X, Xp, Y, Yp, porous)
    cstate(x, ϕ; scale = 1.0) = chain_state(x, P.cls, ch, sc.Sd, ϕ; scale = scale)
    # slow part (with the slaved fast part) and its derivative at a, m, b, physical, per degree block
    E0x(x) = (v = zeros(ComplexF64, M); v[kept] .= x; v)       # E0 x without the selection matrix
    function slow_state(Pt, σ, ϕ)
        Eσ = E0x(σ)
        s = Pt.S.Π * Eσ
        ỹ = s .+ fast_apply(Pt.S, Pt.Πp * s)
        ỹp = Pt.Πp * Eσ .+ Pt.S.Π * E0x(Pt.B * σ)
        return cstate(d .* ỹ, ϕ), cstate(d .* ỹp, ϕ; scale = sc.R0)
    end
    pts = ((Pa, σa, ra), (Pm, σm, rm), (Pb, σb, rb))
    out = zeros(4)
    us = Vector{Any}(undef, 3)
    for (q, (Pt, σ, r)) in enumerate(pts)
        u, up = slow_state(Pt, σ, mts[q].ϕ)
        us[q] = (u, up)
        out .+= (hp / 6) * (q == 2 ? 4 : 1) * r^2 .* dens(mts[q], r, u, up)
    end
    # layers of the two groups, in closed form
    return out .+ group_layer_heating(inf, ỹa, ỹb, us, mts, ra, rb, hp, d, cstate, form, layer_tol)
end

"""
    group_layer_heating(inf, ỹa, ỹb, us, mts, ra, rb, hp, d, cstate, form, layer_tol) -> 4-vector

Layer heating of a fitted cell written by groups (`fitted_rows_group`): the layer of the upward-decaying group sits at
node a, f(x) = R_u exp(Λ_u x) c (x in [0, hp] from a), that of the downward group at b (x in [-hp, 0] from b), with c
the group amplitudes L_g Dev y at that node. With the Hermitian form of the channels on the basis vectors,
W_jk = <v_j, v_k> (v_j: column j of R_g with its derivative R_g Λ_g), and the slow state u at the node,

    int D(u + f) - D(u) = 2 Re( w' I1 c ) + c' X c,   w_j = <u, v_j>,   I1 = int exp(Λ x) dx,
    Λ' X + X Λ = [exp(Λ' x) W exp(Λ x)] over the interval (a Sylvester equation of the group size),

which for a diagonal Λ is the sum over single modes, 2 Re(<u, v_j> c_j I1_j) + sum_jk conj(c_j) c_k W_jk I2_jk.
"""
function group_layer_heating(inf, ỹa, ỹb, us, mts, ra, rb, hp, d, cstate, form, layer_tol)
    out = zeros(4)
    Pa, Pb = inf.Pa, inf.Pb
    # the upward-decaying group lives at node a, the downward-decaying one at node b; each layer is integrated with
    # the material and slow state of its own node (it is thin, so they do not vary across it)
    for (side, Rg, Lg, Λg, Dev, ỹ, mt, r, (u, up)) in
        ((:a, Pa.S.G.Ru, Pa.S.G.Lu, Pa.S.G.Λu, Pa.Dev, ỹa, mts[1], ra, us[1]),
         (:b, Pb.S.G.Rd, Pb.S.G.Ld, Pb.S.G.Λd, Pb.Dev, ỹb, mts[3], rb, us[3]))
        ng = size(Λg, 1)
        ng == 0 && continue
        # skip a layer whose amplitude is rounding only (see `layer_tol` in fitted_cell_heating)
        c = Lg * (Dev * ỹ)                                   # group amplitudes at the node
        norm(c, Inf) * opnorm(Rg, Inf) > layer_tol * norm(ỹ, Inf) || continue
        R0 = hp / inf.h                                     # radius scale (hp = h R0)
        Λp = Λg ./ R0                                       # [1/m]
        RΛ = Rg * Λg
        # basis vectors v_j (columns of R_g) and their derivatives (columns of R_g Λ_g), physical, per degree block
        vs = [cstate(d .* Rg[:, j], mt.ϕ) for j in 1:ng]
        vps = [cstate(d .* RΛ[:, j], mt.ϕ; scale = R0) for j in 1:ng]
        Iₙ = Matrix{ComplexF64}(I, ng, ng)
        # propagator across the cell and I1 = int exp(Λ x) dx over [0, hp] (side a) or [-hp, 0] (side b)
        Eh = side === :a ? exp(Λp .* hp) : exp(-Λp .* hp)
        I1 = side === :a ? Λp \ (Eh - Iₙ) : Λp \ (Iₙ - Eh)
        Ic = I1 * c
        Wf = [form(mt, r, vs[j], vps[j], vs[k], vps[k]) for j in 1:ng, k in 1:ng]   # 4-vectors (one per channel)
        acc = zeros(ComplexF64, 4)
        # cross terms slow state x layer: 2 Re(w' I1 c)
        for j in 1:ng
            acc .+= 2 .* real.(form(mt, r, u, up, vs[j], vps[j]) .* Ic[j])
        end
        # layer x layer terms per channel: c' X c with X from a Sylvester equation of the group size
        for q in 1:4
            W = [Wf[j, k][q] for j in 1:ng, k in 1:ng]
            rhs = side === :a ? Eh' * W * Eh - W : W - Eh' * W * Eh
            X = sylvester(Matrix(Λp'), Λp, -rhs)              # Λ' X + X Λ = rhs
            acc[q] += dot(c, X * c)
        end
        out .+= r^2 .* real.(acc)
    end
    return out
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
    simpson_cell(Aa, Am, Ab, h) -> (C, D)

Hermite-Simpson (Lobatto IIIA) cell condensed to the two nodes; Am is the matrix at the midpoint. Dense
reference for `simpson_rows` (the solver uses that one).
"""
function simpson_cell(Aa::AbstractMatrix, Am::AbstractMatrix, Ab::AbstractMatrix, h::Real)
    M = size(Aa, 1)
    C = Am * Aa; D = Am * Ab
    c1 = h / 6; c2 = h / 3; c3 = h^2 / 12
    @inbounds for b in 1:M, a in 1:M
        m = c2 * Am[a, b]
        C[a, b] = c1 * Aa[a, b] + m + c3 * C[a, b]
        D[a, b] = c1 * Ab[a, b] + m - c3 * D[a, b]
    end
    @inbounds for a in 1:M
        C[a, a] += 1; D[a, a] -= 1
    end
    return C, D
end
