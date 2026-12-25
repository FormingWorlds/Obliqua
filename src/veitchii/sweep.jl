# Block recursion (Henyey) of the face-node column for any state size per node (included in module Veitchii).
#
# Block row i holds the lower-half rows of gap i-1 and the upper-half rows of gap i (a cell or a link), so it has
# exactly M_i rows for a node of M_i states. Row 1 is [B_1; C_1^u] with the core rows B_1 acting on node 1 (at the
# CMB), and the last block row is [C^l_{N-1} R_{N-1} + D^l_{N-1}; B_N] with the surface rows acting on node N (at R).
# The recursion y_i = R_i y_{i+1} has R_i of size M_i x M_{i+1}; the right-hand side may have several columns
# (several forcings with one factorisation).

"""
    HenyeyWork(N, Mmax=8)

Preallocated storage of `henyey_solve!` for up to N nodes of at most Mmax states: the recursion matrices (padded),
two block buffers and the carry of the lower-half rows.
"""
struct HenyeyWork
    R::Array{ComplexF64,3}
    X::Matrix{ComplexF64}
    Q::Matrix{ComplexF64}
    P::Matrix{ComplexF64}
end
HenyeyWork(N::Integer, Mmax::Integer = 8) =
    HenyeyWork(Array{ComplexF64,3}(undef, Mmax, Mmax, max(N - 1, 1)), Matrix{ComplexF64}(undef, Mmax, Mmax),
               Matrix{ComplexF64}(undef, Mmax, Mmax), Matrix{ComplexF64}(undef, Mmax, Mmax))

# Block rows of `henyey_solve!`: square (M_i rows for a node of M_i states) and at most Mmax states per node.
function henyey_check(Mmax::Int, B1, Cu, Du, Cl, Dl, Bt, bt)
    N = length(Cu) + 1
    bad(what) = throw(DimensionMismatch("henyey_solve!: " * what))
    M1 = size(Cu[1], 2)
    size(B1, 2) == M1 || bad("core rows act on $(size(B1, 2)) states, node 1 has $M1")
    size(B1, 1) + size(Cu[1], 1) == M1 || bad("block row 1 has $(size(B1, 1) + size(Cu[1], 1)) rows for $M1 states")
    for i in 1:N-1
        Mi = size(Cu[i], 2); Mn = size(Du[i], 2)
        max(Mi, Mn) <= Mmax || bad("node of $(max(Mi, Mn)) states above the workspace size $Mmax")
        (size(Cl[i], 2) == Mi && size(Dl[i], 2) == Mn && size(Du[i], 1) == size(Cu[i], 1) &&
         size(Dl[i], 1) == size(Cl[i], 1)) || bad("gap $i has inconsistent row blocks")
        i < N - 1 && (size(Cl[i], 1) + size(Cu[i+1], 1) == Mn ||
                      bad("block row $(i + 1) has $(size(Cl[i], 1) + size(Cu[i+1], 1)) rows for $Mn states"))
    end
    MN = size(Du[N-1], 2)
    size(Bt, 2) == MN || bad("surface rows act on $(size(Bt, 2)) states, node N has $MN")
    size(Cl[N-1], 1) + size(Bt, 1) == MN || bad("block row N has $(size(Cl[N-1], 1) + size(Bt, 1)) rows for $MN states")
    length(bt) == size(Bt, 1) || bad("surface right-hand side of length $(length(bt)) for $(size(Bt, 1)) rows")
    return nothing
end

"""
    henyey_solve!(ws, B1, Cu, Du, Cl, Dl, Bt, bt) -> Vector of node states

Block recursion (Henyey) for one right-hand side, without allocation inside the sweep: the blocks are
assembled in preallocated buffers and eliminated by the hand-written partial-pivoting solve of the original fast kernel
(`solve_block!`), which costs less than a LAPACK call for blocks of 6 or 8 states.
"""
function henyey_solve!(ws::HenyeyWork, B1::AbstractMatrix, Cu::Vector, Du::Vector, Cl::Vector, Dl::Vector,
                       Bt::AbstractMatrix, bt::AbstractVector)
    N = length(Cu) + 1
    size(ws.R, 3) >= N - 1 || error("henyey_solve!: workspace too small")
    X, Q, P, R = ws.X, ws.Q, ws.P, ws.R
    # every block row must be square and fit the buffers (the loops below run @inbounds)
    henyey_check(size(X, 1), B1, Cu, Du, Cl, Dl, Bt, bt)
    # block row 1: [B1; Cu1] R1 = -[0; Du1]
    M1 = size(Cu[1], 2); M2 = size(Du[1], 2); nb = size(B1, 1)
    @inbounds begin
        for b in 1:M1, a in 1:nb
            X[a, b] = B1[a, b]
        end
        for b in 1:M1, a in 1:size(Cu[1], 1)
            X[nb+a, b] = Cu[1][a, b]
        end
        for b in 1:M2
            for a in 1:nb
                Q[a, b] = 0
            end
            for a in 1:size(Du[1], 1)
                Q[nb+a, b] = Du[1][a, b]
            end
        end
    end
    solve_block!(X, Q, M1, M2)                            # Q := X^-1 Q
    @inbounds for b in 1:M2, a in 1:M1
        R[a, b, 1] = -Q[a, b]
    end
    # block rows 2..N-1: X = [Cl_{i-1} R_{i-1} + Dl_{i-1}; Cu_i], Q = [0; Du_i]
    for i in 2:N-1
        Mp = size(Cl[i-1], 2); Mi = size(Cu[i], 2); Mn = size(Du[i], 2); np = size(Cl[i-1], 1)
        @inbounds begin
            # lower rows of gap i-1 with z_{i-1} = R_{i-1} z_i substituted: BLAS for large blocks, loops for small
            if Mp > SMALL_BLOCK
                Xv = view(X, 1:np, 1:Mi)
                copyto!(Xv, Dl[i-1])
                mul!(Xv, Cl[i-1], view(R, 1:Mp, 1:Mi, i - 1), true, true)
            else
                for b in 1:Mi, a in 1:np
                    acc = Dl[i-1][a, b]
                    for c in 1:Mp
                        acc += Cl[i-1][a, c] * R[c, b, i-1]
                    end
                    X[a, b] = acc
                end
            end
            for b in 1:Mi, a in 1:size(Cu[i], 1)
                X[np+a, b] = Cu[i][a, b]
            end
            for b in 1:Mn
                for a in 1:np
                    Q[a, b] = 0
                end
                for a in 1:size(Du[i], 1)
                    Q[np+a, b] = Du[i][a, b]
                end
            end
        end
        solve_block!(X, Q, Mi, Mn)
        @inbounds for b in 1:Mn, a in 1:Mi
            R[a, b, i] = -Q[a, b]
        end
    end
    # last block row: [Cl_{N-1} R_{N-1} + Dl_{N-1}; Bt] z_N = [0; bt]
    Mp = size(Cl[N-1], 2); MN = size(Bt, 2); np = size(Cl[N-1], 1)
    @inbounds begin
        for b in 1:MN, a in 1:np
            acc = Dl[N-1][a, b]
            for c in 1:Mp
                acc += Cl[N-1][a, c] * R[c, b, N-1]
            end
            X[a, b] = acc
        end
        for b in 1:MN, a in 1:size(Bt, 1)
            X[np+a, b] = Bt[a, b]
        end
        for a in 1:np
            Q[a, 1] = 0
        end
        for a in 1:length(bt)
            Q[np+a, 1] = bt[a]
        end
    end
    solve_block!(X, Q, MN, 1)
    z = Vector{Vector{ComplexF64}}(undef, N)
    z[N] = Q[1:MN, 1]
    # back substitution z_i = R_i z_{i+1}
    for i in N-1:-1:1
        Mi = size(Cu[i], 2); Mn = length(z[i+1])
        zi = zeros(ComplexF64, Mi)
        @inbounds for b in 1:Mn, a in 1:Mi
            zi[a] += R[a, b, i] * z[i+1][b]
        end
        z[i] = zi
    end
    return z
end

"""
    PivotWork(Mmax)

Storage of `henyey_pivot!` for nodes of at most Mmax states: the stacked rows that involve the current node
(coefficients on the current and on the next node), the rows carried to the next node, the pivots, and the factors of
each node's pivot rows kept for the back substitution. The factors of node i, [U_i Y_i] (M_i x (M_i + M_{i+1}), U_i upper
triangular), are stored at their own size one after the other in `F` (node i at `offs[i]`, each start on 64 bytes);
`F` grows to the largest column solved with it and is reused by the later solves.
"""
mutable struct PivotWork
    T::Matrix{ComplexF64}
    W::Matrix{ComplexF64}
    P::Matrix{ComplexF64}
    F::Vector{ComplexF64}                                  # [U_i Y_i] of every node, packed
    offs::Vector{Int}                                      # start of node i in F (0-based)
    ipiv::Vector{LinearAlgebra.BlasInt}
end
PivotWork(Mmax::Integer) =
    PivotWork(Matrix{ComplexF64}(undef, 2Mmax, Mmax), Matrix{ComplexF64}(undef, 2Mmax, Mmax),
              Matrix{ComplexF64}(undef, Mmax, Mmax), ComplexF64[], Int[], Vector{LinearAlgebra.BlasInt}(undef, Mmax))
PivotWork(N::Integer, Mmax::Integer) = PivotWork(Mmax)

# entries of F for the factors of the gaps of Cu, Du (node starts rounded up to 4 entries, 64 bytes), and the starts
function pivot_layout!(offs::Vector{Int}, Cu::Vector, Du::Vector)
    resize!(offs, length(Cu))
    n = 0
    for i in eachindex(Cu)
        offs[i] = n
        n += 4cld(size(Cu[i], 2) * (size(Cu[i], 2) + size(Du[i], 2)), 4)
    end
    return n
end

# U_i and Y_i of node i in F
pivot_U(ws::PivotWork, i::Int, Mi::Int) = reshape(view(ws.F, ws.offs[i]+1:ws.offs[i]+Mi*Mi), Mi, Mi)
pivot_Y(ws::PivotWork, i::Int, Mi::Int, Mn::Int) =
    reshape(view(ws.F, ws.offs[i]+Mi*Mi+1:ws.offs[i]+Mi*(Mi+Mn)), Mi, Mn)

"""
    henyey_pivot!(ws, B1, Cu, Du, Cl, Dl, Bt, bt) -> Vector of node states

Same system and result as `henyey_solve!`, eliminated with partial pivoting over every row that involves the current
node: at node i the rows carried from node i-1 and the upper and lower rows of gap i (all of them act on z_i and
z_{i+1} only) are stacked and factorised in the columns of z_i (LAPACK getrf); the M_i pivot rows give
U_i z_i = -Y_i z_{i+1}, the other rows (as many as the lower rows of gap i) act on z_{i+1} alone and are carried on.
These are the candidate pivot rows of a band LU with partial pivoting of the whole system, so the sweep is as stable
as that, at about the cost of `henyey_solve!`. The back substitution solves with the stored U_i: forming
R_i = -U_i^-1 Y_i and z_i = R_i z_{i+1} instead loses digits as R_i grows towards low frequency (entries up to about
5e18 at 1e-9 rad/s), which broke the energy closure of rotating chains in the Paper I states from 1e-7 rad/s down for
m = 1 and below about 3e-9 rad/s for m = 2.
`henyey_solve!` pivots within block row i only, which loses digits when the blocks of a node are strongly coupled
(rotating chains with a large spin parameter 2Ω/σ, not in this version).
"""
function henyey_pivot!(ws::PivotWork, B1::AbstractMatrix, Cu::Vector, Du::Vector, Cl::Vector, Dl::Vector,
                       Bt::AbstractMatrix, bt::AbstractVector)
    N = length(Cu) + 1
    henyey_check(size(ws.P, 1), B1, Cu, Du, Cl, Dl, Bt, bt)
    nF = pivot_layout!(ws.offs, Cu, Du)
    length(ws.F) < nF && (ws.F = Vector{ComplexF64}(undef, nF))
    T, W, P, ipiv = ws.T, ws.W, ws.P, ws.ipiv
    c = size(B1, 1)                                        # rows carried to the current node (core rows at node 1)
    for i in 1:N-1
        Mi = size(Cu[i], 2); Mn = size(Du[i], 2); u = size(Cu[i], 1); l = size(Cl[i], 1); m = c + u + l
        # stack carried, upper and lower rows: coefficients on z_i in T, on z_{i+1} in W
        @inbounds begin
            for b in 1:Mi, a in 1:c
                T[a, b] = i == 1 ? B1[a, b] : P[a, b]
            end
            for b in 1:Mn, a in 1:c
                W[a, b] = 0
            end
            for b in 1:Mi, a in 1:u
                T[c+a, b] = Cu[i][a, b]
            end
            for b in 1:Mn, a in 1:u
                W[c+a, b] = Du[i][a, b]
            end
            for b in 1:Mi, a in 1:l
                T[c+u+a, b] = Cl[i][a, b]
            end
            for b in 1:Mn, a in 1:l
                W[c+u+a, b] = Dl[i][a, b]
            end
        end
        Tv = view(T, 1:m, 1:Mi); pv = view(ipiv, 1:Mi)
        LAPACK.getrf!(Tv, pv; check = false)
        # the same row interchanges on the columns of z_{i+1}
        @inbounds for k in 1:Mi
            p = pv[k]
            p == k && continue
            for b in 1:Mn
                W[k, b], W[p, b] = W[p, b], W[k, b]
            end
        end
        # pivot rows: W_top := L11^-1 W_top; other rows: W_bot -= L21 W_top (they now act on z_{i+1} alone)
        Y1 = view(W, 1:Mi, 1:Mn); L11 = view(T, 1:Mi, 1:Mi)
        BLAS.trsm!('L', 'L', 'N', 'U', one(ComplexF64), L11, Y1)
        if m > Mi
            BLAS.gemm!('N', 'N', -one(ComplexF64), view(T, Mi+1:m, 1:Mi), Y1, one(ComplexF64), view(W, Mi+1:m, 1:Mn))
        end
        Yi = pivot_Y(ws, i, Mi, Mn); Ui = pivot_U(ws, i, Mi)
        @inbounds for b in 1:Mn, a in 1:Mi
            Yi[a, b] = Y1[a, b]
        end
        @inbounds for b in 1:Mi, a in 1:b
            Ui[a, b] = L11[a, b]
        end
        # carry the non-pivot rows to node i+1
        @inbounds for b in 1:Mn, a in 1:m-Mi
            P[a, b] = W[Mi+a, b]
        end
        c = m - Mi
    end
    # last node: carried rows and the surface rows
    MN = size(Bt, 2); nb = size(Bt, 1)
    X = view(T, 1:MN, 1:MN); rhs = zeros(ComplexF64, MN)
    @inbounds begin
        for b in 1:MN, a in 1:c
            X[a, b] = N == 1 ? B1[a, b] : P[a, b]
        end
        for b in 1:MN, a in 1:nb
            X[c+a, b] = Bt[a, b]
        end
        for a in 1:nb
            rhs[c+a] = bt[a]
        end
    end
    pv = view(ipiv, 1:MN)
    LAPACK.getrf!(X, pv; check = false)
    LAPACK.getrs!('N', X, pv, rhs)
    z = Vector{Vector{ComplexF64}}(undef, N)
    z[N] = rhs
    # back substitution U_i z_i = -Y_i z_{i+1}
    for i in N-1:-1:1
        Mi = size(Cu[i], 2); Mn = length(z[i+1])
        zi = zeros(ComplexF64, Mi)
        BLAS.gemv!('N', -one(ComplexF64), pivot_Y(ws, i, Mi, Mn), z[i+1], one(ComplexF64), zi)
        BLAS.trsv!('U', 'N', 'N', pivot_U(ws, i, Mi), zi)
        z[i] = zi
    end
    return z
end
