# Block recursion (Henyey) of the face-node column for any state size per node (included in module Veitchii).
#
# Block row i holds the lower-half rows of gap i-1 and the upper-half rows of gap i (a cell or a link), so it has
# exactly M_i rows for a node of M_i states. Row 1 is [B_1; C_1^u] with the core rows B_1 acting on node 1 (at the
# CMB), and the last block row is [C^l_{N-1} R_{N-1} + D^l_{N-1}; B_N] with the surface rows acting on node N (at R).
# The recursion y_i = R_i y_{i+1} has R_i of size M_i x M_{i+1}. The surface rows carry a right-hand side, and the rows
# of every gap may carry one too (`su`, `sl`: a source inside the column, such as heating in a gas); the recursion is
# then affine, y_i = R_i y_{i+1} + q_i.

"""
    HenyeyWork(N, Mmax=8)

Preallocated storage of `henyey_solve!` for up to N nodes of at most Mmax states: the recursion matrices (padded),
two block buffers (Q with one more column, for a gap right-hand side) and the carry of the lower-half rows.
"""
struct HenyeyWork
    R::Array{ComplexF64,3}
    X::Matrix{ComplexF64}
    Q::Matrix{ComplexF64}
    P::Matrix{ComplexF64}
end
HenyeyWork(N::Integer, Mmax::Integer = 8) =
    HenyeyWork(Array{ComplexF64,3}(undef, Mmax, Mmax, max(N - 1, 1)), Matrix{ComplexF64}(undef, Mmax, Mmax),
               Matrix{ComplexF64}(undef, Mmax, Mmax + 1), Matrix{ComplexF64}(undef, Mmax, Mmax))

# Block rows of `henyey_solve!`: square (M_i rows for a node of M_i states) and at most Mmax states per node; gap
# right-hand sides (both or neither) of one entry per row.
function henyey_check(Mmax::Int, B1, Cu, Du, Cl, Dl, Bt, bt, su = nothing, sl = nothing)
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
    (su === nothing) == (sl === nothing) || bad("give the gap right-hand sides of both the upper and the lower rows")
    su === nothing && return nothing
    (length(su) == N - 1 && length(sl) == N - 1) || bad("gap right-hand sides for $(length(su)), $(length(sl)) gaps")
    for i in 1:N-1
        (length(su[i]) == size(Cu[i], 1) && length(sl[i]) == size(Cl[i], 1)) ||
            bad("gap $i has right-hand sides of $(length(su[i])), $(length(sl[i])) entries")
    end
    return nothing
end

"""
    henyey_solve!(ws, B1, Cu, Du, Cl, Dl, Bt, bt; su=nothing, sl=nothing) -> Vector of node states

Block recursion (Henyey) for one right-hand side, without allocation inside the sweep: the blocks are
assembled in preallocated buffers and eliminated by the hand-written partial-pivoting solve of the original fast kernel
(`solve_block!`), which costs less than a LAPACK call for blocks of 6 or 8 states. With `su`, `sl` (one vector per gap)
the rows of gap i read Cu_i z_i + Du_i z_{i+1} = su_i and Cl_i z_i + Dl_i z_{i+1} = sl_i; the right-hand side rides
as one more column of each block solve, so R_i is unchanged.
"""
function henyey_solve!(ws::HenyeyWork, B1::AbstractMatrix, Cu::Vector, Du::Vector, Cl::Vector, Dl::Vector,
                       Bt::AbstractMatrix, bt::AbstractVector; su = nothing, sl = nothing)
    N = length(Cu) + 1
    size(ws.R, 3) >= N - 1 || error("henyey_solve!: workspace too small")
    X, Q, P, R = ws.X, ws.Q, ws.P, ws.R
    # every block row must be square and fit the buffers (the loops below run @inbounds)
    henyey_check(size(X, 1), B1, Cu, Du, Cl, Dl, Bt, bt, su, sl)
    src = su !== nothing; ns = src ? 1 : 0
    q = src ? zeros(ComplexF64, size(X, 1), N - 1) : nothing    # affine part of the recursion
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
    if src
        @inbounds for a in 1:nb
            Q[a, M2+1] = 0
        end
        @inbounds for a in 1:size(Du[1], 1)
            Q[nb+a, M2+1] = su[1][a]
        end
    end
    solve_block!(X, Q, M1, M2 + ns)                       # Q := X^-1 Q
    @inbounds for b in 1:M2, a in 1:M1
        R[a, b, 1] = -Q[a, b]
    end
    src && copyto!(view(q, 1:M1, 1), view(Q, 1:M1, M2 + 1))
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
            # right-hand side: lower rows of gap i-1 less their action on q_{i-1}, upper rows of gap i
            if src
                for a in 1:np
                    acc = sl[i-1][a]
                    for c in 1:Mp
                        acc -= Cl[i-1][a, c] * q[c, i-1]
                    end
                    Q[a, Mn+1] = acc
                end
                for a in 1:size(Du[i], 1)
                    Q[np+a, Mn+1] = su[i][a]
                end
            end
        end
        solve_block!(X, Q, Mi, Mn + ns)
        @inbounds for b in 1:Mn, a in 1:Mi
            R[a, b, i] = -Q[a, b]
        end
        src && copyto!(view(q, 1:Mi, i), view(Q, 1:Mi, Mn + 1))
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
            acc = zero(ComplexF64)
            if src
                acc = sl[N-1][a]
                for c in 1:Mp
                    acc -= Cl[N-1][a, c] * q[c, N-1]
                end
            end
            Q[a, 1] = acc
        end
        for a in 1:length(bt)
            Q[np+a, 1] = bt[a]
        end
    end
    solve_block!(X, Q, MN, 1)
    z = Vector{Vector{ComplexF64}}(undef, N)
    z[N] = Q[1:MN, 1]
    # back substitution z_i = R_i z_{i+1} (+ q_i)
    for i in N-1:-1:1
        Mi = size(Cu[i], 2); Mn = length(z[i+1])
        zi = src ? q[1:Mi, i] : zeros(ComplexF64, Mi)
        @inbounds for b in 1:Mn, a in 1:Mi
            zi[a] += R[a, b, i] * z[i+1][b]
        end
        z[i] = zi
    end
    return z
end

"""
    PivotWork(N, Mmax)

Preallocated storage of `henyey_pivot!` for up to N nodes of at most Mmax states: the stacked rows that involve the
current node (coefficients on the current and on the next node), the rows carried to the next node, the recursion
matrices and the pivots.
"""
struct PivotWork
    T::Matrix{ComplexF64}
    W::Matrix{ComplexF64}
    P::Matrix{ComplexF64}
    R::Array{ComplexF64,3}
    ipiv::Vector{LinearAlgebra.BlasInt}
end
PivotWork(N::Integer, Mmax::Integer) =
    PivotWork(Matrix{ComplexF64}(undef, 2Mmax, Mmax), Matrix{ComplexF64}(undef, 2Mmax, Mmax),
              Matrix{ComplexF64}(undef, Mmax, Mmax), Array{ComplexF64,3}(undef, Mmax, Mmax, max(N - 1, 1)),
              Vector{LinearAlgebra.BlasInt}(undef, Mmax))

# rows 1:m of [T W] (columns 1:Mi of T, 1:Mn of W) and of rv (when given) scaled to a largest entry of one
function equilibrate_rows!(T, W, rv, m::Int, Mi::Int, Mn::Int)
    @inbounds for a in 1:m
        s = 0.0
        for b in 1:Mi; s = max(s, abs2(T[a, b])); end
        for b in 1:Mn; s = max(s, abs2(W[a, b])); end
        s > 0 || continue
        f = 1 / sqrt(s)
        for b in 1:Mi; T[a, b] *= f; end
        for b in 1:Mn; W[a, b] *= f; end
        rv === nothing || (rv[a] *= f)
    end
    return nothing
end

"""
    henyey_pivot!(ws, B1, Cu, Du, Cl, Dl, Bt, bt; su=nothing, sl=nothing) -> Vector of node states

Same system and result as `henyey_solve!`, eliminated with partial pivoting over every row that involves the current
node: at node i the rows carried from node i-1 and the upper and lower rows of gap i (all of them act on z_i and
z_{i+1} only) are stacked and factorised in the columns of z_i (LAPACK getrf); the M_i pivot rows give
z_i = R_i z_{i+1}, the other rows (as many as the lower rows of gap i) act on z_{i+1} alone and are carried on. These
are the candidate pivot rows of a band LU with partial pivoting of the whole system, so the sweep is as stable as
that, at about the cost of `henyey_solve!` (one tall factorisation, two triangular solves and one product per node).
Every stacked row is first scaled to a largest entry of one (`equilibrate_rows!`): the rows carry different units, and
without the scaling full-Coriolis gas chains had 1e5 times larger residuals and errors of order one in U.
`henyey_solve!` pivots within block row i only, which loses digits when the blocks of a node are strongly coupled
(rotating chains with a large spin parameter 2Ω/σ, not in this version). Gap right-hand sides `su`, `sl` as in
`henyey_solve!`: they are stacked and carried with the rows.
"""
function henyey_pivot!(ws::PivotWork, B1::AbstractMatrix, Cu::Vector, Du::Vector, Cl::Vector, Dl::Vector,
                       Bt::AbstractMatrix, bt::AbstractVector; su = nothing, sl = nothing)
    N = length(Cu) + 1
    size(ws.R, 3) >= N - 1 || error("henyey_pivot!: workspace too small")
    henyey_check(size(ws.P, 1), B1, Cu, Du, Cl, Dl, Bt, bt, su, sl)
    T, W, P, R, ipiv = ws.T, ws.W, ws.P, ws.R, ws.ipiv
    src = su !== nothing
    # stacked and carried right-hand sides, affine part of the recursion
    rv = src ? zeros(ComplexF64, size(T, 1)) : nothing; pc = src ? zeros(ComplexF64, size(T, 2)) : nothing
    q = src ? zeros(ComplexF64, size(T, 2), N - 1) : nothing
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
            if src
                for a in 1:c
                    rv[a] = i == 1 ? 0 : pc[a]
                end
                for a in 1:u
                    rv[c+a] = su[i][a]
                end
                for a in 1:l
                    rv[c+u+a] = sl[i][a]
                end
            end
        end
        equilibrate_rows!(T, W, rv, m, Mi, Mn)
        Tv = view(T, 1:m, 1:Mi); pv = view(ipiv, 1:Mi)
        LAPACK.getrf!(Tv, pv; check = false)
        # the same row interchanges on the columns of z_{i+1}
        @inbounds for k in 1:Mi
            p = pv[k]
            p == k && continue
            for b in 1:Mn
                W[k, b], W[p, b] = W[p, b], W[k, b]
            end
            src && ((rv[k], rv[p]) = (rv[p], rv[k]))
        end
        # pivot rows: W_top := L11^-1 W_top; other rows: W_bot -= L21 W_top (they now act on z_{i+1} alone)
        Y1 = view(W, 1:Mi, 1:Mn); L11 = view(T, 1:Mi, 1:Mi)
        BLAS.trsm!('L', 'L', 'N', 'U', one(ComplexF64), L11, Y1)
        if m > Mi
            BLAS.gemm!('N', 'N', -one(ComplexF64), view(T, Mi+1:m, 1:Mi), Y1, one(ComplexF64), view(W, Mi+1:m, 1:Mn))
        end
        BLAS.trsm!('L', 'U', 'N', 'N', -one(ComplexF64), L11, Y1)            # R_i = -U^-1 L11^-1 W_top
        @inbounds for b in 1:Mn, a in 1:Mi
            R[a, b, i] = Y1[a, b]
        end
        # carry the non-pivot rows to node i+1
        @inbounds for b in 1:Mn, a in 1:m-Mi
            P[a, b] = W[Mi+a, b]
        end
        if src
            # the same steps on the right-hand side: q_i = U^-1 L11^-1 r_top, carried r_bot - L21 L11^-1 r_top
            r1 = view(rv, 1:Mi)
            BLAS.trsv!('L', 'N', 'U', L11, r1)
            m > Mi && BLAS.gemv!('N', -one(ComplexF64), view(T, Mi+1:m, 1:Mi), r1, one(ComplexF64), view(rv, Mi+1:m))
            BLAS.trsv!('U', 'N', 'N', L11, r1)
            copyto!(view(q, 1:Mi, i), r1)
            copyto!(view(pc, 1:m-Mi), view(rv, Mi+1:m))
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
        if src && N > 1
            for a in 1:c
                rhs[a] = pc[a]
            end
        end
        for b in 1:MN, a in 1:nb
            X[c+a, b] = Bt[a, b]
        end
        for a in 1:nb
            rhs[c+a] = bt[a]
        end
    end
    equilibrate_rows!(X, X, rhs, MN, MN, 0)
    pv = view(ipiv, 1:MN)
    LAPACK.getrf!(X, pv; check = false)
    LAPACK.getrs!('N', X, pv, rhs)
    z = Vector{Vector{ComplexF64}}(undef, N)
    z[N] = rhs
    # back substitution z_i = R_i z_{i+1} (+ q_i)
    for i in N-1:-1:1
        Mi = size(Cu[i], 2); Mn = length(z[i+1])
        zi = src ? q[1:Mi, i] : zeros(ComplexF64, Mi)
        @inbounds for b in 1:Mn, a in 1:Mi
            zi[a] += R[a, b, i] * z[i+1][b]
        end
        z[i] = zi
    end
    return z
end
