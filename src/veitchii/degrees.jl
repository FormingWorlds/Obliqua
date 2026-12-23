# Chain length of the rotating chains per forcing frequency (included in module Veitchii). Above the inertial band (fast)
# the chain stops at degree L_LOW. In the band and below it (slow, where drag sets the Coriolis coupling to 2Ω/σ_R) the
# length climbs the rungs RUNGS, per class, until the change from the rung below, weighted by the shares of the sums
# PROTEUS forms, is within the table tolerance. The driver stage is chain_length (../chainlength.jl).

"""Chain lengths of the adaptive classes (slow, band), shortest first; the first is also the length of the fast class."""
const RUNGS = (12, 20, 30, 40, 60)

"""Chain length of the fast class, and the first rung."""
const L_LOW = first(RUNGS)

"""Chain length the first rung is compared with."""
const L_BELOW_LOW = 8

"""Class edges: slow at |σ| ≤ SLOW_FACTOR × σ_R, fast at |σ| ≥ FAST_FACTOR × 2Ω."""
const SLOW_FACTOR = 0.1
const FAST_FACTOR = 1.2

"""Quiet calls in a row (estimate ≤ tol / 10) before a rung descends."""
const QUIET_CALLS = 2

"""Calls a rung is kept after it had to climb right after a descent."""
const HOLD_CALLS = 10


"""
    degree_class(σ, Ω, σR) -> Symbol

Class of a forcing frequency σ on a body spinning at Ω with drag rate σR [rad/s, s^-1]: `:slow` at |σ| ≤ SLOW_FACTOR σR,
`:fast` at |σ| ≥ FAST_FACTOR × 2|Ω|, `:band` (the inertial band) between. Slow wins where the edges cross; without
spin everything above the slow edge is fast. Slow and band frequencies get their chain length from the sums
(`choose_rung!`), each class its own; the fast class L_LOW.
"""
function degree_class(σ::Real, Ω::Real, σR::Real)
    a = abs(σ)
    a <= SLOW_FACTOR * σR && return :slow
    a >= FAST_FACTOR * 2 * abs(Ω) && return :fast
    return :band
end


"""
    rung_index(L) -> Int

Position of the chain length L in RUNGS (ArgumentError for any other length).
"""
function rung_index(L::Integer)
    i = findfirst(==(L), RUNGS)
    i === nothing && throw(ArgumentError("rung_index: chain length $L is not one of $RUNGS"))
    return i
end


"""
    rung_below(L), rung_above(L) -> Int

Neighbouring chain lengths of the rung L: below the first rung L_BELOW_LOW, above the last the last.
"""
rung_below(L::Integer) = (i = rung_index(L); i == 1 ? L_BELOW_LOW : RUNGS[i-1])
rung_above(L::Integer) = RUNGS[min(rung_index(L) + 1, length(RUNGS))]


"""
    band_probes(a, w; frac=0.9, nmax=3) -> Vector{Int}

Probe frequencies of one group: indices into the distinct |σ| `a`, with shares `w` (rows: frequencies, columns: sums).
The frequencies of largest share (their largest over the sums) until they hold `frac` of the band share of some sum or
number `nmax`, and the highest frequency (in the band the truncation error grows towards 2Ω; carries the plain mean
when it holds no power).
"""
function band_probes(a::AbstractVector, w::AbstractMatrix; frac::Real = 0.9, nmax::Integer = 3)
    isempty(a) && return Int[]
    wi = vec(maximum(w; dims = 2))
    target = frac * maximum(sum(w; dims = 1))
    probes, acc = Int[], 0.0
    for i in sortperm(wi; rev = true)
        push!(probes, i); acc += wi[i]
        (acc >= target || length(probes) >= nmax) && break
    end
    top = argmax(a)
    top in probes || push!(probes, top)
    return probes
end


"""
    band_estimate(e, w, Wb) -> Float64

Relative error one group adds to the sums: per sum q, the mean of the probe changes `e` weighted by the probe shares
`w[:, q]`, times the group share `Wb[q]`; the largest over the sums. Sums without probe share add nothing.
"""
function band_estimate(e::AbstractVector, w::AbstractMatrix, Wb::AbstractVector)
    est = 0.0
    for q in axes(w, 2)
        s = sum(@view w[:, q])
        s > 0 && (est = max(est, sum(e .* @view(w[:, q])) / s * Wb[q]))
    end
    return est
end


"""
    DegreeState

Rung of one group of one output folder across calls: the rung the next call starts from, the quiet calls in a row,
the calls left before it may descend, and whether the last call lowered it.
"""
mutable struct DegreeState
    L::Int
    quiet::Int
    hold::Int
    descended::Bool
end
DegreeState() = DegreeState(L_LOW, 0, 0, false)


"""
    choose_rung!(st, est_at, tol) -> (L, est)

Rung of this call: from `st.L`, climb while the estimate `est_at(L)` exceeds `tol`, up to the last rung. A rung
whose estimate is not finite (failed solve) ends the climb at the rung below it; a failed start falls back to L_LOW.
Updates `st` for the next call: after QUIET_CALLS calls in a row with the estimate ≤ tol / 10 the rung descends one,
unless it is held (HOLD_CALLS calls after a climb that directly followed a descent).
"""
function choose_rung!(st::DegreeState, est_at, tol::Real)
    L = st.L; e = est_at(L); climbed = false
    if !isfinite(e) && L != L_LOW
        L = L_LOW; e = est_at(L)
    end
    while isfinite(e) && e > tol && L < last(RUNGS)
        en = est_at(rung_above(L))
        isfinite(en) || break
        L, e, climbed = rung_above(L), en, true
    end
    if climbed
        st.hold = st.descended ? HOLD_CALLS : st.hold
        st.quiet = 0
    else
        st.quiet = e <= tol / 10 ? st.quiet + 1 : 0
        st.hold = max(st.hold - 1, 0)
    end
    st.descended = !climbed && st.quiet >= QUIET_CALLS && st.hold == 0 && L > L_LOW
    st.descended && (st.quiet = 0)
    st.L = st.descended ? rung_below(L) : L
    return L, e
end


"""
    DEGREES

Rung state per (output folder, degree, order, spin sign, class), across the calls of a session (as GRIDS for the grid).
"""
const DEGREES = Dict{Tuple{String,Int,Int,Int,Symbol},DegreeState}()
const DEGREES_LOCK = ReentrantLock()

"""Groups already warned that they reached the last rung, so the warning comes once."""
const CAP_WARNED = Set{Tuple{String,Int,Int,Int,Symbol}}()


"""
    degree_state(key) -> DegreeState

The rung state of `key` (output folder, n, m, g, class), created at L_LOW on first use.
"""
degree_state(key) = lock(() -> get!(DegreeState, DEGREES, key), DEGREES_LOCK)
