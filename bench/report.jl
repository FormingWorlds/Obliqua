#!/usr/bin/env -S julia --startup-file=no
# Markdown from benchmark results (bench/rules.md, "Reporting times"):
#   julia --project=. bench/report.jl run FILE.json            one run: times, cost in calibration units, results
#   julia --project=. bench/report.jl abba DIR [--noise=0.05]  an A/B comparison written by bench/abba.jl
# The Markdown goes to stdout.

using JSON, Printf, Statistics

# a results file, the identity of a case, and a value as text
load(f) = JSON.parsefile(f)
key(r) = (r["suite"], r["case"])
fmt(x) = x isa Real ? @sprintf("%.6g", x) : string(x)
fmt10(x) = x isa Real ? @sprintf("%.10g", x) : string(x)

"""One line on the machine, versions and calibration of a run."""
function machine_line(run)
    c = run["calibration"]
    return @sprintf("%s, %s, Julia %s, %d thread(s); commit `%s`, sources `%s`, %s. Calibration unit %.3f ms (LU %.3f ms, scalar loop %.3f ms).",
                    run["host"], run["cpu"], run["julia"], run["threads"], run["commit"], run["src"],
                    first(run["date"], 10), 1e3c["unit_s"], 1e3c["blas_s"], 1e3c["scalar_s"])
end

"""Markdown table of one run: time (fastest call), cost in calibration units, memory and results of every case."""
function run_markdown(d; title = "Benchmark results")
    run, recs = d["run"], d["records"]
    unit = run["calibration"]["unit_s"]
    io = IOBuffer()
    println(io, "### ", title, "\n")
    println(io, "Measured on ", machine_line(run), " The time is the fastest call, the cost that time in calibration units; it compares ",
            "machines to within a factor of about 1.5. Times hold for this machine only.\n")
    println(io, "| Suite | Case | Time [s] | Cost [units] | Memory [MiB] | Held [MiB] | Results |")
    println(io, "| :--- | :--- | ---: | ---: | ---: | ---: | :--- |")
    for r in recs
        if haskey(r, "error")
            # no times; the message without characters that break the table
            println(io, "| ", r["suite"], " | ", r["case"], " | error | | | | ", replace(r["error"], "|" => "/", "\n" => " "), " |")
            continue
        end
        res = join(("$k = $(fmt(v))" for (k, v) in sort(collect(r["results"]); by = first)), ", ")
        # solver storage (largest solve / error estimate), where the run recorded it
        held = haskey(r, "storage_MiB") ? @sprintf("%.1f / %.1f", r["storage_MiB"]["solve"], r["storage_MiB"]["estimate"]) : ""
        @printf(io, "| %s | %s | %.4g | %.4g | %.0f | %s | %s |\n", r["suite"], r["case"], r["time_min_s"],
                r["time_min_s"] / unit, r["alloc_MiB"], held, res)
    end
    return String(take!(io))
end

"""
    compare(runs_a, runs_b, rounds; noise = 0.05) -> (rows, diffs)

Per case of an ABBA comparison: the ratio B/A of the fastest times of all rounds, its range over the single
rounds, and the verdict: faster / slower only when the whole range lies beyond the noise of the case, which is the largest
difference between the two runs of one version in a round, and at least `noise`. `diffs` lists results that differ
between A and B by more than 1e-8 relative, or that are finite in one version only.
"""
function compare(runs_a, runs_b, rounds; noise = 0.05)
    # records of every run by case; the cases are those of B
    idx(d) = Dict(key(r) => r for r in d["records"])
    A = [idx(d) for d in runs_a]; B = [idx(d) for d in runs_b]
    cases = [key(r) for r in runs_b[1]["records"]]
    rows = []; diffs = []
    time_of(x, k) = haskey(x, k) ? get(x[k], "time_min_s", NaN) : NaN
    for k in cases
        # fastest run of each version per round; a round with an error is left out
        ta, tb = ([minimum(time_of(x, k) for x in X[2i-1:2i]) for i in 1:rounds] for X in (A, B))
        ok = isfinite.(ta) .& isfinite.(tb)
        if !any(ok)
            push!(rows, (k..., NaN, NaN, NaN, NaN, NaN, "not run on both"))
            continue
        end
        # ratio of the fastest runs of all rounds; its range over the rounds must lie beyond the noise for a verdict
        a, b = minimum(ta[ok]), minimum(tb[ok])
        lo, hi = extrema(tb[ok] ./ ta[ok])
        # two runs of the same version in a round differ by the load on the machine only
        spread = maximum(maximum(p) / minimum(p) - 1 for X in (A, B) for i in findall(ok)
                         for p in ([time_of(x, k) for x in X[2i-1:2i]],) if all(isfinite, p); init = 0.0)
        nz = max(noise, spread)
        verdict = hi < 1 - nz ? "faster" : lo > 1 + nz ? "slower" : "no change"
        push!(rows, (k..., a, b, b / a, lo, hi, verdict))
        # results of the first run of each: they do not depend on the round
        ra, rb = get(A[1], k, Dict()), get(B[1], k, Dict())
        # solver storage: deterministic, so any difference is a change of the code
        for n in ("solve", "estimate")
            va = get(get(ra, "storage_MiB", Dict()), n, nothing); vb = get(get(rb, "storage_MiB", Dict()), n, nothing)
            (va isa Real && vb isa Real && va != vb) && push!(diffs, (k..., "held $n [MiB]", va, vb, abs(vb - va) / max(abs(va), 1e-300)))
        end
        for (n, vb) in get(rb, "results", Dict())
            va = get(get(ra, "results", Dict()), n, nothing)
            if !(va isa Real && vb isa Real)
                # NaN and Inf are stored as text (harness.jl)
                va === nothing || va == vb || push!(diffs, (k..., n, va, vb, Inf))
                continue
            end
            rel = abs(vb - va) / max(abs(va), 1e-300)
            rel > 1e-8 && push!(diffs, (k..., n, va, vb, rel))
        end
    end
    return rows, diffs
end

"""Markdown of the A/B comparison in `dir` (written by bench/abba.jl): times and verdicts, then differing results."""
function abba_markdown(dir; noise = 0.05)
    meta = load(joinpath(dir, "abba.json"))
    rounds = meta["rounds"]
    runs_a = [load(joinpath(dir, @sprintf("r%d_A%d.json", i, j))) for i in 1:rounds for j in 1:2]
    runs_b = [load(joinpath(dir, @sprintf("r%d_B%d.json", i, j))) for i in 1:rounds for j in 1:2]
    rows, diffs = compare(runs_a, runs_b, rounds; noise = noise)
    io = IOBuffer()
    println(io, "### A/B comparison\n")
    println(io, "A: `", meta["a"], "` (sources `", runs_a[1]["run"]["src"], "`), B: `", meta["b"], "` (sources `",
            runs_b[1]["run"]["src"], "`); ", rounds, " round(s) A B B A on ", machine_line(runs_b[1]["run"]), "\n")
    @printf(io, "Ratio B/A of the fastest times, with its range over the rounds; faster or slower only when every round is beyond %.0f %% and beyond the difference between two runs of one version.\n\n",
            100noise)
    println(io, "| Suite | Case | A [s] | B [s] | B/A | Range | Verdict |")
    println(io, "| :--- | :--- | ---: | ---: | ---: | :--- | :--- |")
    for (s, c, ta, tb, r, lo, hi, v) in rows
        if isnan(r)
            println(io, "| $s | $c | | | | | $v |")
        else
            @printf(io, "| %s | %s | %.4g | %.4g | %.3f | %.3f to %.3f | %s |\n", s, c, ta, tb, r, lo, hi, v)
        end
    end
    if !isempty(diffs)
        println(io, "\nResults that differ between A and B (relative difference above 1e-8):\n")
        println(io, "| Suite | Case | Result | A | B | Relative |")
        println(io, "| :--- | :--- | :--- | ---: | ---: | ---: |")
        for (s, c, n, va, vb, rel) in diffs
            @printf(io, "| %s | %s | %s | %s | %s | %.1e |\n", s, c, n, fmt10(va), fmt10(vb), rel)
        end
    end
    return String(take!(io))
end

# command line; abba.jl and history.jl include this file for its functions
if abspath(PROGRAM_FILE) == @__FILE__
    i = findfirst(a -> startswith(a, "--noise="), ARGS)
    noise = i === nothing ? 0.05 : parse(Float64, split(ARGS[i], "=")[2])
    mode, path = ARGS[1], ARGS[2]
    print(mode == "run" ? run_markdown(load(path)) : abba_markdown(path; noise = noise))
end
