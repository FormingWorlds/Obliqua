# Block elimination of the face-node column for any state size per node (included in module Veitchii).
#
# Block row i holds the lower-half rows of gap i-1 and the upper-half rows of gap i (a cell or a link), so it has
# exactly M_i rows for a node of M_i states. Row 1 is [B_1; C_1^u] with the core rows B_1 acting on node 1 (at the
# CMB), and the last block row holds the lower-half rows of gap N-1 and the surface rows B_N acting on node N (at R).
# The surface rows carry a right-hand side, and the rows of every gap may carry one too (`su`, `sl`: a source inside
# the column, such as heating in a gas). `henyey_pivot!` eliminates it node by node and solves back with the stored
# factors.

"""
    SingularPivot(node, state, r)

A zero pivot in `henyey_pivot!`: the rows that involve node `node` (at radius `r` [m], NaN where not known) leave its
state `state` undetermined, so the block system is singular there.
"""
struct SingularPivot <: Exception
    node::Int
    state::Int
    r::Float64
end
Base.showerror(io::IO, e::SingularPivot) =
    print(io, "singular block system: zero pivot at node $(e.node), state $(e.state)",
          isnan(e.r) ? "" : ", r = $(e.r) m")

# Block rows of the sweep: square (M_i rows for a node of M_i states) and at most Mmax states per node; gap
# right-hand sides (both or neither) of one entry per row.
function henyey_check(Mmax::Int, B1, Cu, Du, Cl, Dl, Bt, bt, su = nothing, sl = nothing)
    N = length(Cu) + 1
    bad(what) = throw(DimensionMismatch("henyey_pivot!: " * what))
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
    henyey_pivot!(ws, B1, Cu, Du, Cl, Dl, Bt, bt; su=nothing, sl=nothing) -> Vector of node states

Node states of the block system (header of this file), eliminated with partial pivoting over every row that involves
the current node (a zero pivot raises `SingularPivot`): at node i the rows carried from node i-1 and the upper and lower rows of gap i (all of them act on z_i and
z_{i+1} only) are stacked and factorised in the columns of z_i (LAPACK getrf); the M_i pivot rows give
U_i z_i = y_i - Y_i z_{i+1}, the other rows (as many as the lower rows of gap i) act on z_{i+1} alone and are carried
on.
These are the candidate pivot rows of a band LU with partial pivoting of the whole system, so the sweep is as stable
as that. The back substitution solves with the stored U_i: forming
R_i = -U_i^-1 Y_i and z_i = R_i z_{i+1} instead loses digits as R_i grows towards low frequency (entries up to about
5e18 at 1e-9 rad/s), which broke the energy closure of rotating chains in the van Dijk et al. (2026) states from
1e-7 rad/s down for m = 1 and below about 3e-9 rad/s for m = 2. Pivoting within each block row only (the recursion of the header) is
not stable in a stiff piece: in a buried viscous fluid at 1e-10 rad/s (η = 0.01 Pa s, drag 1e-5 s^-1) its node states
grew past 1e300 towards the centre and overflowed. With `su`, `sl` (one vector per gap) the rows of gap i read
Cu_i z_i + Du_i z_{i+1} = su_i and Cl_i z_i + Dl_i z_{i+1} = sl_i; the right-hand sides are stacked and carried with
the rows, and y_i is kept for the back substitution (zero without them).
"""
function henyey_pivot!(ws::PivotWork, B1::AbstractMatrix, Cu::Vector, Du::Vector, Cl::Vector, Dl::Vector,
                       Bt::AbstractMatrix, bt::AbstractVector; su = nothing, sl = nothing)
    N = length(Cu) + 1
    henyey_check(size(ws.P, 1), B1, Cu, Du, Cl, Dl, Bt, bt, su, sl)
    nF = pivot_layout!(ws.offs, Cu, Du)
    length(ws.F) < nF && (ws.F = Vector{ComplexF64}(undef, nF))
    T, W, P, ipiv = ws.T, ws.W, ws.P, ws.ipiv
    src = su !== nothing
    # stacked and carried right-hand sides, y_i of the pivot rows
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
        Tv = view(T, 1:m, 1:Mi); pv = view(ipiv, 1:Mi)
        info = LAPACK.getrf!(Tv, pv; check = false)[3]
        info > 0 && throw(SingularPivot(i, info, NaN))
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
        if src
            # the same steps on the right-hand side: y_i = L11^-1 r_top, carried r_bot - L21 y_i
            r1 = view(rv, 1:Mi)
            BLAS.trsv!('L', 'N', 'U', L11, r1)
            m > Mi && BLAS.gemv!('N', -one(ComplexF64), view(T, Mi+1:m, 1:Mi), r1, one(ComplexF64), view(rv, Mi+1:m))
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
    pv = view(ipiv, 1:MN)
    info = LAPACK.getrf!(X, pv; check = false)[3]
    info > 0 && throw(SingularPivot(N, info, NaN))
    LAPACK.getrs!('N', X, pv, rhs)
    z = Vector{Vector{ComplexF64}}(undef, N)
    z[N] = rhs
    # back substitution U_i z_i = y_i - Y_i z_{i+1}
    for i in N-1:-1:1
        Mi = size(Cu[i], 2); Mn = length(z[i+1])
        zi = src ? q[1:Mi, i] : zeros(ComplexF64, Mi)
        BLAS.gemv!('N', -one(ComplexF64), pivot_Y(ws, i, Mi, Mn), z[i+1], one(ComplexF64), zi)
        BLAS.trsv!('U', 'N', 'N', pivot_U(ws, i, Mi), zi)
        z[i] = zi
    end
    return z
end
