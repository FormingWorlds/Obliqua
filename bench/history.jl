#!/usr/bin/env -S julia --startup-file=no
# Performance history of main (bench/rules.md): one entry per change of main, kept on the branch `bench-data` by the
# benchmark workflow and shown on the results page of the documentation.
#   julia --project=. bench/history.jl entry LATEST.json ABBA_DIR|- SHA SUBJECT OUT.json
#
# An entry holds, per suite with its range, the cost in calibration units of the quick run and the step B/A of the A/B comparison
# against the previous state of main (geometric means over the cases of the suite). The page chains the steps: the
# time of a suite relative to its first entry is the product of all later steps. Every step is measured on one
# machine, so the chain does not depend on which runner the jobs got; its noise grows with the number of steps.

include(joinpath(@__DIR__, "report.jl"))

"""Geometric mean, NaN for no values: the natural average of costs and ratios."""
geomean(v) = isempty(v) ? NaN : exp(sum(log, v) / length(v))

"""History entry of one change of main from its quick run `latest` and A/B directory `abba` (or "-")."""
function history_entry(latest, abba, sha, subject)
    d = load(latest)
    unit = d["run"]["calibration"]["unit_s"]
    suites = unique(r["suite"] for r in d["records"])
    # per suite, as [value, low, high]: the cost (fastest call, up to the median call) and the step B/A (range over rounds)
    cost, step = Dict{String,Vector{Float64}}(), Dict{String,Vector{Float64}}()
    rows = []
    if abba != "-" && isfile(joinpath(abba, "abba.json"))
        n = load(joinpath(abba, "abba.json"))["rounds"]
        runs(v) = [load(joinpath(abba, "r$(i)_$(v)$(j).json")) for i in 1:n for j in 1:2]
        rows, _ = compare(runs("A"), runs("B"), n)
    end
    for s in suites
        # suites with errors only are left out
        rs = [r for r in d["records"] if r["suite"] == s && haskey(r, "time_min_s")]
        isempty(rs) || (cost[s] = [geomean([r[t] / unit for r in rs]) for t in ("time_min_s", "time_min_s", "time_med_s")])
        # row: suite, case, time A, time B, ratio B/A, low, high, verdict
        ab = [r for r in rows if r[1] == s && !isnan(r[5])]
        isempty(ab) || (step[s] = [geomean([r[c] for r in ab]) for c in 5:7])
    end
    # pull request number from a squash-merge subject, "... (#36)"
    m = match(r"\(#(\d+)\)\s*$", subject)
    return Dict("sha" => sha, "pr" => m === nothing ? nothing : parse(Int, m[1]), "subject" => subject,
                "date" => d["run"]["date"], "host" => d["run"]["host"], "cpu" => d["run"]["cpu"],
                "cost" => cost, "step" => step)
end

"""
    history_series(dir) -> (entries, suites)

The history in `dir` (one JSON entry per change, named by commit date) for the results page: the changes in the order of
main, and per suite one point `[time, low, high, step]` for each of them (`nothing` where it did not run). `time` is the
product of the A/B steps since the first entry of the suite, with the range of the rounds added in quadrature.
"""
function history_series(dir)
    # file names start with the commit date (bench.yml), so their order is that of main
    E = isdir(dir) ? [load(f) for f in sort(filter(endswith(".json"), readdir(dir; join = true)))] : []
    entries = [Dict(k => e[k] for k in ("sha", "pr", "subject", "date")) for e in E]
    suites = Dict{String,Vector{Any}}()
    for s in unique(s for e in E for s in keys(e["cost"]))
        r, v, started = 1.0, [0.0, 0.0], false             # r: product of the steps; v: squared log errors (low, high)
        suites[s] = map(E) do e
            haskey(e["cost"], s) || return nothing         # not run at this change: a gap
            c, lo, hi = get(e["step"], s, [1.0, 1.0, 1.0]) # no A/B for this suite: counted as no change
            if started                                     # the first entry is the reference, without an error
                r *= c
                v .+= log.([lo, hi] ./ c) .^ 2             # independent steps: errors add in quadrature
            end
            first_point, started = !started, true
            return round.([r, r * exp(-sqrt(v[1])), r * exp(sqrt(v[2])), first_point ? 1.0 : c]; sigdigits = 5)
        end
    end
    return (entries = entries, suites = suites)
end

# command line; docs/results_page.jl includes this file for history_series
if abspath(PROGRAM_FILE) == @__FILE__
    latest, abba, sha, subject, out = ARGS[2:6]
    mkpath(dirname(out))
    open(io -> JSON.print(io, history_entry(latest, abba, sha, subject), 1), out, "w")
    println("history entry: $out")
end
