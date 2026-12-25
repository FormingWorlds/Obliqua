# Storage reused across the solves of a column (included in module Veitchii). The matrices a solve keeps until its
# heating is done (node matrices, slaving data, row blocks, embeddings) come from a `ColumnWork`: `wmat` hands out a
# matrix of the exact size, `reset!` returns all of them to free lists by size for the next solve. Consecutive solves
# of a column mostly share their sizes (one chain per order and parity), so they allocate almost nothing. Without a
# workspace (`nothing`) the same calls allocate, as for a single solve.

"""
    ColumnWork()

Workspace of the solves of one column: free and handed-out matrices by size, and the storage of the pivoted
elimination (`PivotWork`). Not shared between tasks: `forced_response` takes one from a pool per call.
"""
mutable struct ColumnWork
    free::Dict{NTuple{2,Int},Vector{Matrix{ComplexF64}}}
    used::Vector{Matrix{ComplexF64}}
    pivot::Union{Nothing,PivotWork}
end
ColumnWork() = ColumnWork(Dict{NTuple{2,Int},Vector{Matrix{ComplexF64}}}(), Matrix{ComplexF64}[], nothing)

"""
    wmat(w, m, n) -> Matrix{ComplexF64}

An m x n matrix (contents undefined) from the workspace `w`, kept until `reset!(w)`; a new one when `w` is `nothing`.
"""
wmat(::Nothing, m::Integer, n::Integer) = Matrix{ComplexF64}(undef, m, n)
function wmat(w::ColumnWork, m::Integer, n::Integer)
    fl = get(w.free, (m, n), nothing)
    X = (fl === nothing || isempty(fl)) ? Matrix{ComplexF64}(undef, m, n) : pop!(fl)
    push!(w.used, X)
    return X
end

# the same, zeroed
wzeros(w, m::Integer, n::Integer) = fill!(wmat(w, m, n), 0)

"""
    reset!(w) -> w

End of a solve: every matrix handed out becomes free for the next solve. Matrices of sizes this solve did not use are
dropped, so the workspace holds at most the matrices of one solve.
"""
function reset!(w::ColumnWork)
    empty!(w.free)
    for X in w.used
        push!(get!(() -> Matrix{ComplexF64}[], w.free, size(X)), X)
    end
    empty!(w.used)
    return w
end

"""
    pivot_work(w, N, Mmax) -> PivotWork

Storage of `henyey_pivot!` for nodes of at most Mmax states: the workspace's own while Mmax is unchanged (its factor
storage grows to the largest column, `henyey_pivot!`), else a new one that keeps the factor storage of the old.
"""
pivot_work(::Nothing, N::Integer, Mmax::Integer) = PivotWork(Mmax)
function pivot_work(w::ColumnWork, N::Integer, Mmax::Integer)
    pw = w.pivot
    if pw === nothing || size(pw.P, 1) != Mmax
        F = pw === nothing ? ComplexF64[] : pw.F
        pw = PivotWork(Mmax)
        pw.F = F
        w.pivot = pw
    end
    return pw
end

# pool of workspaces: one per concurrent call of `forced_response` (the driver threads over frequencies)
const WORKS = ColumnWork[]
const WORKS_LOCK = ReentrantLock()
take_work() = lock(() -> isempty(WORKS) ? ColumnWork() : pop!(WORKS), WORKS_LOCK)
give_work(w::ColumnWork) = (reset!(w); lock(() -> push!(WORKS, w), WORKS_LOCK); nothing)

"""
    free_work!()

Drop the pooled workspaces (after a table: they hold one solve's matrices each, about 0.1 to 0.3 GB at n_max 20).
"""
free_work!() = lock(() -> empty!(WORKS), WORKS_LOCK)


# largest storage of a solve and of an error estimate since `reset_storage!()` (bench/harness.jl reads it per case)
const STORAGE = (solve = Threads.Atomic{Int}(0), estimate = Threads.Atomic{Int}(0))

"""
    storage_peaks() -> (solve, estimate)

Bytes held by the largest solve and by the largest error estimate since `reset_storage!()`: the arrays of a solve at the
end of its elimination (node matrices, gap rows, elimination storage, node states, slaving data) and of an estimate
after its band factorisation (the coarse solution, the node matrices and rows of the halved grid, the band), from the
array sizes, so deterministic and independent of the GC. Concurrent calls (threads) are not added up.
"""
storage_peaks() = (solve = STORAGE.solve[], estimate = STORAGE.estimate[])
reset_storage!() = (STORAGE.solve[] = 0; STORAGE.estimate[] = 0; nothing)
note_storage!(kind::Symbol, bytes::Integer) = (Threads.atomic_max!(getfield(STORAGE, kind), Int(bytes)); nothing)

# bytes of the arrays in xs, of the elimination storage this solve uses (not the capacity of a pooled buffer), of the
# slaving data of a gap
arrays_bytes(xs) = sum(sizeof, xs; init = 0)
elim_bytes(w::PivotWork, Cu, Du) =
    sizeof(ComplexF64) * pivot_layout!(Int[], Cu, Du) + sizeof(w.T) + sizeof(w.W) + sizeof(w.P)
elim_bytes(w::HenyeyWork, Cu, Du) = sizeof(w.R) + sizeof(w.X) + sizeof(w.Q) + sizeof(w.P)
cell_bytes(::GapCell) = 0
cell_bytes(c::Union{SlavedCell,EndCell}) =
    sizeof(c.Ha) + sizeof(c.Hm) + sizeof(c.Hb) + sizeof(c.Ba) + sizeof(c.Bm) + sizeof(c.Bb)
rows_bytes(Cu, Du, Cl, Dl) = arrays_bytes(Cu) + arrays_bytes(Du) + arrays_bytes(Cl) + arrays_bytes(Dl)
