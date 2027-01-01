# Spectrum driver (included in module Obliqua): which modes of a segment are solved, and on how many threads. A mode
# (n, m, σ) that occurs more than once is solved once and copied. The distinct modes run on the Julia threads
# (`julia -t N`), one frequency per task.

# ---- per-mode solves (models solved one frequency at a time, solve_mode!) -------------------------------------------

"""
    distinct_modes(nmk, σ_range) -> (solve, rep)

Indices of the distinct modes (n, m, σ) to solve, and for every mode the index of the mode whose solution it takes.
"""
function distinct_modes(nmk, σ_range)
    # keyed on (n, m, σ), not |σ|: these models may return m-dependent maps, and -σ is solved on its own
    first_of = Dict{Tuple{Int,Int,Float64},Int}()
    rep = zeros(Int, length(nmk))
    for i in eachindex(nmk)
        n, m, _ = nmk[i]
        rep[i] = get!(first_of, (n, m, σ_range[i]), i)
    end
    return findall(i -> rep[i] == i, eachindex(rep)), rep
end


"""
    copy_mode!(out, s, dst, src)

Copy the solution of mode `src` to mode `dst` for the layers and Love numbers of segment `s`.
"""
function copy_mode!(out, s, dst, src)
    i0, i1 = s.i_start, s.i_end
    out.kT[dst, s.iseg], out.kL[dst, s.iseg] = out.kT[src, s.iseg], out.kL[src, s.iseg]
    out.prf[dst, i0:i1] .= @view out.prf[src, i0:i1]
    for M in (out.mμ, out.mκ, out.ml, out.mf, out.md)
        M[dst, :, :, i0:i1] .= @view M[src, :, :, i0:i1]
    end
end


"""
    foreach_mode(f, idx; threaded=true)

Call `f(i)` for every index in `idx`, on all Julia threads when there is more than one and `threaded`.
"""
function foreach_mode(f, idx; threaded::Bool=true)
    nb = BLAS.get_num_threads()
    # BLAS on one thread: the solvers use small matrices, the two levels of threading would compete, and multithreaded
    # BLAS makes the results depend on the number of CPUs at the 1e-11 level
    BLAS.set_num_threads(1)
    try
        # threaded or not, if there is only one thread or one mode, just call `f` in order
        if !threaded || Threads.nthreads() == 1 || length(idx) <= 1
            foreach(f, idx)
        # otherwise, call `f` on the Julia threads, one mode per task
        else
            Threads.@threads for j in eachindex(idx)
                f(idx[j])
            end
        end
    # restore the BLAS threads
    finally
        BLAS.set_num_threads(nb)
    end
end


# ---- spectrum-level solves (models that see the whole spectrum of a segment) ------------------------------------------

"""
    PRIORS

Frequency table of the latest call per (output folder, model, degree, order, spin sign, frequency class), the prior of
the next call's table with `table_prior` (order -1, sign 1 and class `:all` without rotation; off by default: the result
then depends on the earlier calls).
"""
const PRIORS = Dict{Tuple{String,String,Int,Int,Int,Symbol},Any}()
const PRIORS_LOCK = ReentrantLock()


"""
    threaded_collect(f, xs) -> Vector

`[f(x) for x in xs]` on the Julia threads (BLAS on one thread), in the order of `xs`.
"""
function threaded_collect(f, xs)
    out = Vector{Any}(undef, length(xs))
    foreach_mode(j -> (out[j] = f(xs[j])), collect(eachindex(xs)))
    return out
end


"""
    tidal_pref(n, σ, R)

Tidal work per unit -Im k of a unit degree-n forcing at frequency σ on a body of radius R: (2n+1) R σ / (8πG).
"""
tidal_pref(n, σ, R) = (2n + 1) * R * σ / (8π * G)


"""
    report_checks(res, σs, model; closure_tol=1e-2)

One summary warning per failed acceptance check (non-finite solution, not passive, energy closure off by more than
`closure_tol`) over the responses `res` at frequencies `σs`.
"""
function report_checks(res, σs, model; closure_tol=1e-2)
    # the static point has no heating and no closure: only the forced frequencies are checked
    live = [i for i in eachindex(res) if abs(σs[i]) >= STATIC_SIGMA]
    isempty(live) && return
    # non-finite check
    nf = count(i -> !res[i].finite, live)
    nf > 0 && @warn "$model: non-finite solution at $nf of $(length(live)) frequencies"
    # non-passive check: -sign(σ) Im k < 0
    np = count(i -> !res[i].passive, live)
    np > 0 && @warn "$model: $np of $(length(live)) frequencies not passive (-sign(σ) Im k < 0)"
    # energy closure check: the heating of a mode should equal its tidal work, so closure = 1
    dev = [abs(res[i].closure - 1) for i in live]
    nc = count(>(closure_tol), dev)
    if nc > 0
        j = live[argmax(dev)]
        @warn @sprintf("%s: energy closure off by more than %.0e at %d of %d frequencies (worst %.5f at σ = %.3e rad/s)",
                       model, closure_tol, nc, length(live), res[j].closure, σs[j])
    end
end


# the interior's part of the tidal work of a response: the rest goes into the gas piece and out of its top
interior_share(r) = hasproperty(r, :share) ? r.share : 1.0


"""
    report_rescale(ratio, what; closure_tol=1e-2)

Warn once when `enforce_ec` scaled the heating of a frequency by a factor `ratio` (the tidal work of its Love number
over the heating solved) that differs from 1 by more than `closure_tol`, the bound of the energy closure in
`report_checks`: the rescaling then hides a heating that does not match the Love number.
"""
function report_rescale(ratio, what; closure_tol=1e-2)
    dev = abs.(ratio .- 1)
    nc = count(>(closure_tol), dev)
    nc == 0 && return nothing
    @warn @sprintf("%s: enforce_ec scaled the heating by a factor off 1 by more than %.0e at %d of %d frequencies",
                   what, closure_tol, nc, length(ratio)) * @sprintf(" (worst %.5f)", ratio[argmax(dev)])
    return nothing
end


"""
    spectrum_groups(nmk, σ_range, rot; classify=nothing) -> Vector{Tuple{Tuple{Int,Int,Int,Symbol},Vector{Int}}}

Modes that share one set of solves, keyed (n, m, g, class). Without rotation the response depends on n and |σ| only:
one group per degree (m = -1, g = 1), using k(-σ) = conj k(σ). With rotation it also depends on m and on the sign of σ:
by the mirror symmetry k(σ; Ω) = conj k(-σ; -Ω) a mode at σ < 0 is solved at |σ| with the spin reversed (g = -1);
for m = 0 the response is even in Ω, so both signs share g = 1. With `classify` (σ -> class) the groups are split
further by the class of each frequency, else the class is `:all`.
"""
function spectrum_groups(nmk, σ_range, rot::Bool; classify = nothing)
    keys_ = Tuple{Int,Int,Int,Symbol}[]
    groups = Dict{Tuple{Int,Int,Int,Symbol},Vector{Int}}()
    for i in eachindex(nmk)
        n, m, _ = nmk[i]
        cls = classify === nothing ? :all : classify(σ_range[i])
        key = rot ? (n, m, m == 0 || σ_range[i] >= 0 ? 1 : -1, cls) : (n, -1, 1, cls)
        haskey(groups, key) || (push!(keys_, key); groups[key] = Int[])
        push!(groups[key], i)
    end
    return [(key, groups[key]) for key in keys_]
end


"""
    memo_response(resp, n, m, g) -> rg(σ, L)

The rotating response `resp(n, σ; m, g, L)` of one group with chain length L, each (σ, L) solved once (thread-safe;
σ rounded to 12 digits, so that a table point exp(ln σ) finds the probe solve at σ).
"""
function memo_response(resp, n, m, g)
    memo = Dict{Tuple{Float64,Int},Any}(); lk = ReentrantLock()
    function rg(σ, L)
        key = (round(σ; sigdigits = 12), L)
        r = lock(() -> get(memo, key, nothing), lk)
        r === nothing || return r
        r = resp(n, σ; m = m, g = g, L = L)
        lock(() -> (memo[key] = r), lk)
        return r
    end
    return rg
end


"""
    solve_spectrum!(k_mode, prf_mode, ch_mode, resp, nmk, σ_range, X_hansen, ecc, dv, R, o)

Love numbers `k_mode`, heating profiles `prf_mode` (modes x layers) and channel profiles `ch_mode` (modes x 4 x layers)
per unit forcing of every mode, from `resp(n, σ)`, the response to a unit degree-n forcing at σ >= 0 (fields k, prf,
ch, closure, passive, finite). Uses k(-σ) = conj k(σ): one set of solves per group of `spectrum_groups` over the
distinct |σ|, a zero frequency solved on its own (Re k only). With `o.rot` (a rotating body) the response is
`resp(n, σ; m, g)`, that of order m with the spin times g.
- `o.tables`: the response is solved at a subset of the frequencies and the rest predicted by rational fits
  (`response.build_table`), with the tolerance (`o.rtol_k`, `o.rtol_h`) set on the sums PROTEUS forms
  (`sum_coefficients`) and, with `o.prior`, the table of the previous call of the same output folder (`o.key`) as
  prior;
- otherwise one solve per distinct |σ|.
- `o.classify` (rotating Veitchii with `n_max = "auto"`, σ -> `:slow`, `:band` or `:fast`): the response takes the chain
  length, `resp(n, σ; m, g, L)`. Every group is first solved at `Veitchii.L_LOW`, final for the fast class; the slow and
  band groups then get the length of `chain_length` (tolerance `o.rtol_k` on the sums) and are solved again when it is
  longer. A solve that fails at the longer length falls back one rung.
With `o.cap_LN` the Love numbers are capped (`cap_lovenumber`), and with `o.enforce_ec` the heating of every mode is
scaled to the tidal work of its (capped) Love number. Model `o.model` names the warnings.
"""
function solve_spectrum!(k_mode, prf_mode, ch_mode, resp, nmk, σ_range, X_hansen, ecc, dv, R, o)
    rot = get(o, :rot, false)
    classify = get(o, :classify, nothing)
    groups = spectrum_groups(nmk, σ_range, rot; classify = classify)
    sign_str(m, g) = rot ? @sprintf(", m = %d, spin sign %+d", m, g) : ""

    # fixed chain: one solve of every group
    if classify === nothing
        for ((n, m, g, cls), modes) in groups
            rg(σ) = rot ? resp(n, σ; m = m, g = g) : resp(n, σ)
            solve_group!(k_mode, prf_mode, ch_mode, rg, resp, n, modes, (String(o.key), String(o.model), n, m, g, cls),
                         sign_str(m, g), nmk, σ_range, X_hansen, ecc, dv, R, o)
        end
        return
    end

    # chain length per class: every group at the first rung, final for the fast class
    L0 = Veitchii.L_LOW
    memos = Dict(key => memo_response(resp, key[1], key[2], key[3]) for (key, _) in groups)
    label(m, g, cls, L) = sign_str(m, g) * ", $cls, L $L"
    for (key, modes) in groups
        n, m, g, cls = key
        solve_group!(k_mode, prf_mode, ch_mode, σ -> memos[key](σ, L0), resp, n, modes,
                     (String(o.key), String(o.model), key...), label(m, g, cls, L0), nmk, σ_range, X_hansen, ecc,
                     dv, R, o)
    end

    # slow and band groups: the chain length from the shares of all modes, solved again when longer
    for (key, modes) in groups
        n, m, g, cls = key
        cls === :fast && continue
        forced = [i for i in modes if abs(σ_range[i]) >= STATIC_SIGMA]
        isempty(forced) && continue
        solve_imk(σs, L) = [imag(r.k) for r in threaded_collect(σ -> memos[key](σ, L), σs)]
        L, est, np = chain_length((String(o.key), n, m, g, cls), forced, k_mode, σ_range, nmk, X_hansen, ecc,
                                  solve_imk, o.rtol_k)
        @info @sprintf("%s (n = %d%s, %s): chain length %d (estimate %.1e from %d probes)", o.model, n, sign_str(m, g),
                       cls, L, est, np)
        while L > L0
            try
                solve_group!(k_mode, prf_mode, ch_mode, σ -> memos[key](σ, L), resp, n, modes,
                             (String(o.key), String(o.model), key...), label(m, g, cls, L), nmk, σ_range, X_hansen,
                             ecc, dv, R, o)
                break
            catch err
                err isa InterruptException && rethrow()
                Lb = Veitchii.RUNGS[Veitchii.rung_index(L)-1]
                @warn "$(o.model) (n = $n$(sign_str(m, g)), $cls): failed at chain length $L, using $Lb: $(sprint(showerror, err))"
                L = Lb
                Veitchii.degree_state((String(o.key), n, m, g, cls)).L = L   # the next call starts below the failure
            end
        end
    end
end


"""
    solve_group!(k_mode, prf_mode, ch_mode, rg, resp, n, modes, pkey, label, nmk, σ_range, X_hansen, ecc, dv, R, o)

The modes `modes` of one group of `solve_spectrum!` from its response `rg(σ)` at σ >= 0 (static modes from
`resp(n, 0.0)`): direct solves per distinct |σ|, or a frequency table (`o.tables`) stored in PRIORS under `pkey`.
`label` completes the info line after the degree.
"""
function solve_group!(k_mode, prf_mode, ch_mode, rg, resp, n, modes, pkey, label, nmk, σ_range, X_hansen, ecc, dv, R, o)
    tally = zeros(2)
    capped(k, n) = o.cap_LN ? cap_tallied!(tally, k, n) : k
    what = @sprintf("%s (n = %d%s)", o.model, n, label)

    # static modes (σ = 0: m = 0, s = 0, or m Ω = s n at synchronous rotation); the Coriolis force vanishes there
    for i in modes
        abs(σ_range[i]) < STATIC_SIGMA && (k_mode[i] = resp(n, 0.0).k)
    end
    live = [i for i in modes if abs(σ_range[i]) >= STATIC_SIGMA]   # the forced modes
    isempty(live) && return

    # direct solve, no tables
    if !o.tables
        # one solve per distinct |σ| (symmetry)
        σu = unique(abs.(σ_range[live]))
        # threaded_collect on the distinct frequencies
        res = threaded_collect(rg, σu)
        # report the checks on the raw responses
        report_checks(res, σu, o.model)
        # associate each frequency with its index in the results
        at = Dict(σ => j for (j, σ) in enumerate(σu))
        for i in live
            r = res[at[abs(σ_range[i])]]
            k = capped(r.k, n)
            k_mode[i] = σ_range[i] > 0 ? k : conj(k)
            # scale the heating so that its volume integral equals the interior's share of the tidal work of this mode
            ratio = 1.0
            if o.enforce_ec
                ssum = sum(r.prf .* dv)
                ssum > 0 && (ratio = -tidal_pref(n, abs(σ_range[i]), R) * imag(k) * interior_share(r) / ssum)
            end
            prf_mode[i, :] .= r.prf .* ratio
            ch_mode[i, :, :] .= r.ch .* ratio
        end
        report_cap(tally, length(live), what)
        return
    end

    # Tables over x = ln|σ|. The table interpolates three things per frequency:
    #   k  the Love number;
    #   q  the shape of the heating, as shares of the total (row 1: the profile, rows 2-5: the channels shear,
    #      bulk, Darcy, drag);
    #   c  the closure factor, heating over tidal work (with enforce_ec the interior's share of it, 1 without gas).
    # The heating of a mode is then c times its tidal work, distributed by q.
    diag = Dict{Float64,Any}()          # the raw responses at the solved frequencies, for the checks
    lk = ReentrantLock()
    Nl = length(dv)
    # the function to evaluate at each frequency, returning the three things above
    function fx(x)
        σ = exp(x)
        r = rg(σ)
        lock(() -> (diag[σ] = r), lk)
        total = sum(r.prf .* dv)        # heating power per unit forcing [W]
        q = zeros(Float64, 5, Nl)
        if total > 0
            q[1, :] .= r.prf .* dv ./ total
            q[2:5, :] .= r.ch .* dv' ./ total
        end
        work = -tidal_pref(n, σ, R) * imag(r.k)
        c = o.enforce_ec ? interior_share(r) : (work != 0 ? total / work : 0.0)
        return (r.k, q, c)
    end

    # the previous call's table of the same output folder, model and group starts this one (`o.prior`)
    prior = o.prior ? lock(() -> get(PRIORS, pkey, nothing), PRIORS_LOCK) : nothing

    # the tolerance is set on the sums PROTEUS forms from the Love numbers
    table = response.build_table(fx, log.(abs.(σ_range[live])); rtol_k=o.rtol_k, rtol_h=o.rtol_h, dx0=o.dx0,
                                 pmap=(f, v) -> threaded_collect(f, v),
                                 sums=sum_coefficients(live, σ_range, nmk, X_hansen, ecc), test_re=false,
                                 confirm=false, prior=prior)

    # store the table for the next call of the same output folder, model and group
    lock(() -> (PRIORS[pkey] = table), PRIORS_LOCK)

    # report the checks on the raw responses at the solved frequencies
    σd = collect(keys(diag))
    report_checks([diag[s] for s in σd], σd, o.model)
    @info @sprintf("%s (n = %d%s): %d solves for %d modes (%d distinct |σ|)", o.model, n, label, table.n_solves,
                   length(live), table.n_targets)

    # every forced mode from the table: k, then the heating as c x work x shares
    for i in live
        # exact mode frequencies
        σ = σ_range[i]

        # get exact values from the table
        kh, q, c = response.evaluate(table, log(abs(σ)))

        # Love number and conjugate (symmetry)
        k = capped(kh, n)
        k_mode[i] = σ > 0 ? k : conj(k)
        # combined heating: the work of the capped Love number with enforce_ec, else the heating as solved
        total = c * (-tidal_pref(n, abs(σ), R) * imag(o.enforce_ec ? k : kh))
        # channel heating profiles
        prf_mode[i, :] .= q[1, :] .* total ./ dv
        for j in 1:4
            ch_mode[i, j, :] .= q[j+1, :] .* total ./ dv
        end
    end
    report_cap(tally, length(live), what)
end
