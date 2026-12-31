# Chain length of one group of modes of an adaptive frequency class (slow or band; included in module Obliqua; the
# rungs, classes and their state per output folder are in veitchii/degrees.jl).

"""
    chain_length(key, band, k_mode, σ_range, nmk, X_hansen, ecc, solve_imk, tol) -> (L, est, n_probes)

Chain length of the modes `band` of one group of an adaptive class, `key` = (output folder, n, m, g, class):
- shares of every forced mode in the sums PROTEUS forms (`sum_coefficients`), from the Love numbers `k_mode` solved so
  far (the adaptive classes at the first rung), summed per distinct |σ| of the group;
- probes among those frequencies (`Veitchii.band_probes`);
- the change of Im k from the rung below at the probes, from `solve_imk(σs, L)` (Im k at |σ| = σs with chain length L),
  weighted into an estimate of the error of the sums (`Veitchii.band_estimate`);
- the climb from the rung of the previous call (`Veitchii.choose_rung!`) until the estimate is within `tol`.
A failed probe solve gives a non-finite estimate (the climb stops below it).
"""
function chain_length(key, band, k_mode, σ_range, nmk, X_hansen, ecc, solve_imk, tol)
    # shares of every forced mode, normalised per sum
    live = [i for i in eachindex(σ_range) if abs(σ_range[i]) >= STATIC_SIGMA]
    W = abs.(sum_coefficients(live, σ_range, nmk, X_hansen, ecc) .* imag.(k_mode[live]))
    tot = sum(W; dims = 1)
    W ./= ifelse.(tot .> 0, tot, 1.0)
    row = Dict(i => j for (j, i) in enumerate(live))

    # shares per distinct |σ| of the group (mirror modes of m = 0 share one solve)
    a = unique(abs.(σ_range[band]))
    at = Dict(x => j for (j, x) in enumerate(a))
    w = zeros(length(a), size(W, 2))
    for i in band
        w[at[abs(σ_range[i])], :] .+= @view W[row[i], :]
    end
    Wb = vec(sum(w; dims = 1))

    # probes and the estimate at a rung: change of Im k from the rung below, weighted by the probe shares
    pr = Veitchii.band_probes(a, w)
    σp, wp = a[pr], w[pr, :]
    function est_at(L)
        kL, kb = try
            solve_imk(σp, L), solve_imk(σp, Veitchii.rung_below(L))
        catch err
            err isa InterruptException && rethrow()
            @warn "chain length $L failed at the probes of $(key[2:5]): $(sprint(showerror, err))"
            return NaN
        end
        e = [kL[j] != 0 ? abs(1 - kb[j] / kL[j]) : 0.0 for j in eachindex(σp)]
        return Veitchii.band_estimate(e, wp, Wb)
    end

    L, est = Veitchii.choose_rung!(Veitchii.degree_state(key), est_at, tol)
    if L == last(Veitchii.RUNGS) && est > tol && lock(() -> !(key in Veitchii.CAP_WARNED), Veitchii.DEGREES_LOCK)
        lock(() -> push!(Veitchii.CAP_WARNED, key), Veitchii.DEGREES_LOCK)
        @warn @sprintf("veitchii (n = %d, m = %d, spin sign %+d, %s): not within %.0e at chain length %d (estimate %.1e)",
                       key[2], key[3], key[4], key[5], tol, L, est)
    end
    return L, est, length(pr)
end
