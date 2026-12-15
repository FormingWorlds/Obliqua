# Adaptive sampling of a tidal response over forcing frequency.
#
# The response of one column to a unit forcing of degree n is a function of the forcing frequency only: the Love
# number k(σ) and the radial distribution of the heating. An eccentric orbit asks for it at many frequencies
# σ = m Ω - s n_orb. Instead of one column solve per mode, `build_table` solves at a subset of the requested
# frequencies and predicts the rest: k from a rational fit in σ through all samples of a segment (AAA, `rational.jl`),
# which follows a damped resonance (a pole of k(σ) above the real axis for the time factor exp(+iσt)) from samples on
# its flanks; the heating fractions linearly in x = ln|σ|. Intervals are bisected until the prediction matches a new
# solve within the tolerances.
#
# Guarantees and limits:
#   - every sample point is one of the requested frequencies, so the modes that were solved are exact;
#   - no fit crosses a declared break (e.g. the core switch at omega_sw), and the targets beside a break are solved;
#   - a feature much narrower than the initial spacing `dx0`, lying between samples that a smooth fit matches, is
#     not detected: choose `dx0` below the narrowest expected resonance width in ln σ (e.g. sigma_R / σ);
#   - with `sums`, the tolerance applies to the sums the caller forms from Im k (heating, torques): each target gets
#     an absolute error floor equal to its share of each sum, which bounds the error of every sum by 2 rtol_k times
#     the sum of the absolute values of its terms.

module response

    using ..rational: RationalFit, aaa, poles_residues

    export ResponseTable, build_table, evaluate

    """
    Samples of a response on x = ln|σ|, sorted by x: Love number `k`, a matrix `q` (rows x layers; the caller stores
    heating fractions) and a scalar `c` per sample. `breaks` are abscissae that no fit or linear interpolation
    crosses; `fits` holds one rational fit of k(σ) per segment between breaks (`nothing` for a segment without
    samples).
    """
    struct ResponseTable
        x::Vector{Float64}
        k::Vector{ComplexF64}
        q::Vector{Matrix{Float64}}
        c::Vector{Float64}
        breaks::Vector{Float64}
        n_solves::Int
        n_targets::Int
        max_err::Float64          # largest accepted test error, in units of the tolerance
        n_failed::Int             # test points that missed the tolerance (and were refined around)
        fits::Vector{Union{Nothing,RationalFit}}
    end

    # segment index of x with respect to the sorted breaks (0 below the first break)
    seg(breaks, x) = searchsortedlast(breaks, x)

    # rational fits of k(σ) through the samples of each segment between breaks (nothing: no sample in the segment)
    function segment_fits(xn::Vector{Float64}, kn::Vector{ComplexF64}, breaks::Vector{Float64}, tol::Float64)
        sg = [seg(breaks, x) for x in xn]
        return Union{Nothing,RationalFit}[(idx = findall(==(j), sg); isempty(idx) ? nothing :
                                           aaa(exp.(xn[idx]), kn[idx]; tol = tol)) for j in 0:length(breaks)]
    end

    """
        table_value(xn, kn, qn, cn, breaks, fits, x) -> (k, q, c)

    Value at `x` from the sorted samples: the sample itself where `x` is one; else k from the fit of its segment and
    q, c linearly between the bracketing samples of the segment (the nearest one at a segment edge). In a segment
    without samples: the nearest sample overall.
    """
    function table_value(xn, kn, qn, cn, breaks, fits, x::Float64)
        n = length(xn)
        j = searchsortedlast(xn, x)                    # xn[j] <= x < xn[j+1]
        j >= 1 && xn[j] == x && return kn[j], qn[j], cn[j]
        sx = seg(breaks, x)
        ok(i) = 1 <= i <= n && seg(breaks, xn[i]) == sx
        lo, hi = ok(j) ? j : 0, ok(j + 1) ? j + 1 : 0
        if lo == 0 && hi == 0
            # no sample in this segment: nearest sample overall
            i = clamp(j >= 1 && (j == n || x - xn[j] <= xn[j+1] - x) ? j : j + 1, 1, n)
            return kn[i], qn[i], cn[i]
        end
        if lo > 0 && hi > 0
            w = (x - xn[lo]) / (xn[hi] - xn[lo])
            q = (1 - w) .* qn[lo] .+ w .* qn[hi]
            c = (1 - w) * cn[lo] + w * cn[hi]
        else
            i = lo > 0 ? lo : hi
            q = qn[i]; c = cn[i]
        end
        return fits[sx + 1](exp(x)), q, c
    end

    """Value of the table `T` at x = ln|σ| (`table_value`)."""
    evaluate(T::ResponseTable, x::Float64) = table_value(T.x, T.k, T.q, T.c, T.breaks, T.fits, x)

    """
        test_error(kp, qp, k, q; rtol_k, rtol_h, im_floor, floor=0, hscale=1, test_re=true)

    Error of a prediction (kp, qp) against a solve (k, q) in units of the tolerances: the largest of
    |ΔRe k| / (rtol_k max(|k|, floor)) (only with `test_re`), |ΔIm k| / (rtol_k max(|Im k|, im_floor |k|, floor))
    and sum|Δq[1, :]| / (rtol_h hscale) (the first row of q holds the layer fractions of the heating, which sum to
    one). `floor` (absolute, on k) and `hscale` loosen the test of a target with a small share of the sums.
    """
    function test_error(kp, qp, k, q; rtol_k, rtol_h, im_floor, floor = 0.0, hscale = 1.0, test_re::Bool = true)
        e_re = test_re ? abs(real(kp) - real(k)) / (rtol_k * max(abs(k), floor)) : 0.0
        e_im = abs(imag(kp) - imag(k)) / (rtol_k * max(abs(imag(k)), im_floor * abs(k), floor))
        e_h = sum(abs, @view(qp[1, :]) .- @view(q[1, :])) / (rtol_h * hscale)
        return max(e_re, e_im, e_h)
    end

    # Floors from the sums: with coefficients C (targets x sums, absolute values) and |Im k| at every target (solves
    # or estimates, each capped at `cap` so that a spurious peak of an estimate cannot loosen the floors),
    # B_j = sum_i C_ij |Im k_i| and the floor of target i is min_j B_j / (N C_ij).
    function sum_floors(C::Matrix{Float64}, imabs::Vector{Float64}, cap::Float64)
        a = min.(imabs, cap)
        B = vec(sum(C .* a, dims = 1))                 # weighted size of each sum
        N = size(C, 1)
        fl = [minimum((B[j] / (N * C[i, j]) for j in axes(C, 2) if C[i, j] > 0); init = Inf) for i in 1:N]
        return B, fl
    end

    # Targets to test next to poles of the fits below the real axis (a passive response with time factor exp(+iσt)
    # has its poles above it): the unsolved target nearest to such a pole, when the pole's term |residue| / |σ - pole|
    # there exceeds `factor` times the target's error allowance `tolabs` (absolute, on k).
    function pole_suspects(fits, T::Vector{Float64}, solved, tolabs::Vector{Float64}; factor::Float64 = 0.1)
        out = Int[]
        for fit in fits
            fit === nothing && continue
            ps, rs = poles_residues(fit)
            for (p, r) in zip(ps, rs)
                (imag(p) < 0 && real(p) > 0 && isfinite(r)) || continue    # non-passive poles at σ > 0 only
                x = log(real(p))
                (T[1] <= x <= T[end]) || continue                          # inside the target range
                i = nearest_unsolved(T, solved, x)
                (i > 0 && abs(r) / abs(exp(T[i]) - p) > factor * tolabs[i]) && push!(out, i)
            end
        end
        return unique(out)
    end

    # unsolved target nearest to x among the three around it (0: none)
    function nearest_unsolved(T, solved, x)
        j = clamp(searchsortedfirst(T, x), 1, length(T))
        best = 0; d = Inf
        for i in (j - 1, j, j + 1)
            (1 <= i <= length(T) && !haskey(solved, i) && abs(T[i] - x) < d) && (best = i; d = abs(T[i] - x))
        end
        return best
    end

    # Unsolved targets whose predicted Im k has the opposite sign of both neighbouring samples (which agree), or whose
    # |k| exceeds `ratio` times the largest sampled |k|: artefacts of a fit, tested before the table is accepted.
    function value_suspects(T, solved, pk, ratio::Float64)
        ids = sort(collect(keys(solved)))
        kmax = maximum(abs(solved[i][1]) for i in ids)
        out = Int[]
        for j in 1:length(ids)-1
            ia, ib = ids[j], ids[j+1]
            sa, sb = sign(imag(solved[ia][1])), sign(imag(solved[ib][1]))
            for i in ia+1:ib-1
                k = pk(T[i])
                ((sa == sb && sa != 0 && sign(imag(k)) == -sa) || abs(k) > ratio * kmax) && push!(out, i)
            end
        end
        return out
    end

    """
        build_table(f, targets; rtol_k=1e-3, rtol_h=1e-2, dx0=0.5, kwargs...) -> ResponseTable

    Solve `f(x) -> (k, q, c)` (x = ln|σ|) at a subset of the sorted, unique `targets` such that the table (`evaluate`)
    meets the tolerances of `test_error` at the others.

    The first samples are the targets nearest to a spacing `dx0`, beside `breaks`, nearest to `init` and, with a
    `prior` table, nearest to the support points of its fit at `prior_tol`. Each interval is then tested at its
    middle target and bisected while the test fails (`confirm`: both halves of a passed interval are tested once
    more). Guards add tests next to a fit pole below the real axis and at implausible predictions (`guard_rounds`).
    With a prior, a first-level interval where the new table agrees with the prior, in k and in the heating, is accepted
    untested.

    `sums` (targets x sums): tolerance on the sums the caller forms from Im k (`sum_floors`; `heat_col` is the
    heating column). Other keywords: `test_re`, `im_floor`, `n_direct` (intervals with at most this many targets are
    solved directly), `aaa_tol`, `pole_factor`, `max_solves`, `pmap` (map over the solves of one level, e.g.
    threaded). With fewer than 8 targets all are solved.
    """
    function build_table(f, targets::Vector{Float64}; rtol_k::Float64 = 1e-3, rtol_h::Float64 = 1e-2,
                         dx0::Float64 = 0.5, n_direct::Int = 0, breaks::Vector{Float64} = Float64[],
                         confirm::Bool = true, im_floor::Float64 = 1e-9, max_solves::Int = typemax(Int), pmap = map,
                         sums::Union{Nothing,AbstractMatrix{<:Real}} = nothing, heat_col::Int = 1,
                         test_re::Bool = true, aaa_tol::Float64 = 1e-13, guard_rounds::Int = 5,
                         init::Vector{Float64} = Float64[], prior = nothing, prior_tol::Float64 = 1e-4,
                         pole_factor::Float64 = 0.1)
        seeds = prior === nothing ? init : vcat(init, prior_seeds(prior, prior_tol))
        T = sort(unique(targets))
        nT = length(T)
        br = sort(breaks)
        Cs = sum_matrix(sums, targets, T, heat_col)
        solved = Dict{Int,Any}()                                   # target index -> (k, q, c)
        # solve the new targets of one level (pmap may run them in parallel)
        function solve!(ids)
            new = [i for i in unique(ids) if !haskey(solved, i)]
            for (i, v) in zip(new, pmap(f, T[new]))
                solved[i] = v
            end
        end
        # samples sorted by x: indices, x, k, q, c
        function arrays()
            ids = sort(collect(keys(solved)))
            return ids, T[ids], ComplexF64[solved[i][1] for i in ids], Matrix{Float64}[solved[i][2] for i in ids],
                   Float64[solved[i][3] for i in ids]
        end
        function finish(maxerr, nfail)
            _, xn, kn, qn, cn = arrays()
            return ResponseTable(xn, kn, qn, cn, br, length(solved), nT, maxerr, nfail,
                                 segment_fits(xn, kn, br, aaa_tol))
        end

        if nT < 8
            solve!(1:nT)
            return finish(0.0, 0)
        end
        solve!(initial_samples(T, br, dx0, seeds))

        # intervals between neighbouring samples: (ia, ib, confirmed)
        ids = sort(collect(keys(solved)))
        work = [(ids[j], ids[j+1], false) for j in 1:length(ids)-1]
        maxerr = 0.0; nfail = 0; rounds = 0; level = 0
        while length(solved) < max_solves
            level += 1
            # predictions of this level use the samples of the previous levels only (order-independent result)
            _, xn, kn, qn, cn = arrays()
            fits = segment_fits(xn, kn, br, aaa_tol)
            pk = x -> table_value(xn, kn, qn, cn, br, fits, x)
            tests, direct = interval_tests(work, T, n_direct)
            # k at every target (solved or predicted), for the floors and the guards
            khat = [haskey(solved, i) ? solved[i][1] : pk(T[i])[1] for i in 1:nT]
            est = abs.(imag.(khat))
            B = fl = nothing
            if Cs !== nothing
                B, fl = sum_floors(Cs, est, 2 * maximum(abs(imag(v[1])) for v in values(solved)))
            end
            # absolute error allowance on k per target
            tolabs = rtol_k .* max.(est, im_floor .* abs.(khat), fl === nothing ? 0.0 : fl)
            # looser heating tolerance for a target with a small share of the heating sum
            function heat_scale(i, k)
                fl === nothing && return 1.0
                ch = Cs[i, heat_col]
                return ch > 0 ? max(1.0, B[heat_col] / (nT * ch * max(abs(imag(k)), floatmin()))) : Inf
            end
            if prior !== nothing && level == 1
                # intervals where the table through the seeds agrees with the prior at every target, in k and in the
                # heating shares (the tolerance of the tests below): accepted untested
                function agree(i)
                    k0, q0, _ = evaluate(prior, T[i])
                    abs(imag(khat[i]) - imag(k0)) <= tolabs[i] || return false
                    (!test_re || abs(real(khat[i]) - real(k0)) <= tolabs[i]) || return false
                    q = pk(T[i])[2]
                    size(q) == size(q0) || return false            # the layers changed
                    return sum(abs, @view(q[1, :]) .- @view(q0[1, :])) <= rtol_h * heat_scale(i, khat[i])
                end
                filter!(t -> !all(agree, t[1]+1:t[3]-1), tests)
            end
            if rounds < guard_rounds
                extra = pole_suspects(fits, T, solved, tolabs; factor = pole_factor)
                # value guards once no interval is left open
                isempty(work) && append!(extra, value_suspects(T, solved, x -> pk(x)[1], 3.0))
                isempty(extra) || (rounds += 1)
                add_guard_tests!(tests, extra, solved)
            end
            (isempty(tests) && isempty(direct)) && break
            solve!(vcat(direct, [t[2] for t in tests]))
            # compare each test solve with its prediction; split the failed intervals
            work = Tuple{Int,Int,Bool}[]
            for (ia, ic, ib, conf) in tests
                kp, qp, _ = pk(T[ic])
                k, q, _ = solved[ic]
                # looser test for a target with a small share of the sums
                floor_i = fl === nothing ? 0.0 : fl[ic]
                err = test_error(kp, qp, k, q; rtol_k = rtol_k, rtol_h = rtol_h, im_floor = im_floor,
                                 floor = floor_i, hscale = heat_scale(ic, k), test_re = test_re)
                if err <= 1
                    maxerr = max(maxerr, err)
                    # accepted, or (with confirm) one more level of tests in both halves
                    (confirm && !conf) && (push!(work, (ia, ic, true)); push!(work, (ic, ib, true)))
                else
                    nfail += 1
                    push!(work, (ia, ic, false)); push!(work, (ic, ib, false))
                end
            end
        end
        return finish(maxerr, nfail)
    end

    # abscissae of the support points of rational fits (per segment) of a table's samples at relative accuracy tol
    function prior_seeds(P::ResponseTable, tol::Float64)
        out = Float64[]
        sg = [seg(P.breaks, x) for x in P.x]
        for j in 0:length(P.breaks)
            idx = findall(==(j), sg)
            isempty(idx) && continue
            r = aaa(exp.(P.x[idx]), P.k[idx]; tol = tol)
            append!(out, log.(r.z .* r.scale))
        end
        return out
    end

    # coefficients of the sums per distinct target (absolute values, summed over duplicate targets)
    function sum_matrix(sums, targets, T, heat_col)
        sums === nothing && return nothing
        size(sums, 1) == length(targets) ||
            throw(DimensionMismatch("sums has $(size(sums, 1)) rows for $(length(targets)) targets"))
        1 <= heat_col <= size(sums, 2) ||
            throw(ArgumentError("heat_col = $(heat_col) outside the $(size(sums, 2)) columns of sums"))
        all(isfinite, sums) || throw(ArgumentError("sums must be finite"))
        C = zeros(length(T), size(sums, 2))
        for (r, x) in enumerate(targets)
            C[searchsortedfirst(T, x), :] .+= abs.(sums[r, :])
        end
        return C
    end

    # index of the target nearest to xq (T sorted)
    function nearest_target(T, xq)
        nT = length(T)
        i = searchsortedfirst(T, xq)
        return i > nT ? nT : (i > 1 && xq - T[i-1] < T[i] - xq ? i - 1 : i)
    end

    # targets nearest to a uniform spacing dx0 over the range (at least five), the two ends, both sides of breaks, and
    # the targets nearest to the abscissae `extra` that lie within the range
    function initial_samples(T, br, dx0, extra = Float64[])
        nT = length(T)
        n0 = clamp(ceil(Int, (T[end] - T[1]) / dx0) + 1, 5, nT)
        init = Int[1, nT]
        for xq in range(T[1], T[end]; length = n0)
            push!(init, nearest_target(T, xq))
        end
        for b in br
            i = searchsortedfirst(T, b)                            # first target >= b
            i <= nT && push!(init, i)
            i > 1 && push!(init, i - 1)
        end
        for xq in extra
            (T[1] <= xq <= T[end]) && push!(init, nearest_target(T, xq))
        end
        return unique(init)
    end

    # midpoint tests (ia, ic, ib, confirmed) of the open intervals, and the targets of short intervals to solve directly
    function interval_tests(work, T, nd)
        tests = Tuple{Int,Int,Int,Bool}[]
        direct = Int[]
        for (ia, ib, conf) in work
            nin = ib - ia - 1                                      # targets inside the interval
            nin <= 0 && continue
            if nin <= nd
                append!(direct, ia+1:ib-1)
                continue
            end
            xm = 0.5 * (T[ia] + T[ib])
            ic = clamp(searchsortedfirst(T, xm), ia + 1, ib - 1)
            (ic > ia + 1 && xm - T[ic-1] < T[ic] - xm) && (ic -= 1)  # target nearest to the midpoint
            push!(tests, (ia, ic, ib, conf))
        end
        return tests, direct
    end

    # guard targets as tests of their interval between samples (a pass accepts it, a failure splits it)
    function add_guard_tests!(tests, extra, solved)
        isempty(extra) && return tests
        ids = sort(collect(keys(solved)))
        have = Set(t[2] for t in tests)
        for ic in unique(extra)
            (ic in have || haskey(solved, ic)) && continue
            j = searchsortedlast(ids, ic)
            (1 <= j < length(ids)) || continue
            push!(tests, (ids[j], ic, ids[j+1], true)); push!(have, ic)
        end
        return tests
    end

end
