#!/usr/bin/env -S julia --startup-file=no
# Markdown from benchmark results (bench/rules.md, "Reporting times"):
#   julia --project=. bench/report.jl run FILE.json            one run: times, cost in calibration units, results
#   julia --project=. bench/report.jl abba DIR [--noise=0.05]  an A/B comparison written by bench/abba.jl
# The Markdown goes to stdout.

using JSON, Printf, Statistics

load(f) = JSON.parsefile(f)
key(r) = (r["suite"], r["case"])
fmt(x) = x isa Real ? @sprintf("%.6g", x) : string(x)

function machine_line(run)
    c = run["calibration"]
    return @sprintf("%s, %s, Julia %s, %d thread(s); commit `%s`, sources `%s`, %s. Calibration unit %.3f ms (LU %.3f ms, scalar loop %.3f ms).",
                    run["host"], run["cpu"], run["julia"], run["threads"], run["commit"], run["src"],
                    first(run["date"], 10), 1e3c["unit_s"], 1e3c["blas_s"], 1e3c["scalar_s"])
end

"""Markdown table of one run: median time, cost in calibration units, memory and results of every case."""
function run_markdown(d; title = "Benchmark results")
    run, recs = d["run"], d["records"]
    unit = run["calibration"]["unit_s"]
    io = IOBuffer()
    println(io, "### ", title, "\n")
    println(io, "Measured on ", machine_line(run), " The cost is the median time in calibration units; it compares ",
            "machines to within a factor of about 1.5. Times hold for this machine only.\n")
    println(io, "| Suite | Case | Median time [s] | Cost [units] | Memory [MiB] | Results |")
    println(io, "| :--- | :--- | ---: | ---: | ---: | :--- |")
    for r in recs
        if haskey(r, "error")
            println(io, "| ", r["suite"], " | ", r["case"], " | error | | | ", replace(r["error"], "|" => "/", "\n" => " "), " |")
            continue
        end
        res = join(("$k = $(fmt(v))" for (k, v) in sort(collect(r["results"]))), ", ")
        @printf(io, "| %s | %s | %.4g | %.4g | %.0f | %s |\n", r["suite"], r["case"], r["time_med_s"],
                r["time_med_s"] / unit, r["alloc_MiB"], res)
    end
    return String(take!(io))
end

"""
    compare(runs_a, runs_b, rounds; noise = 0.05) -> (rows, diffs)

Per case of an ABBA comparison: the ratio B/A of the summed median times of each round, its median and range over
rounds, and the verdict (faster / slower only when the whole range lies beyond 1 -+ noise). `diffs` lists results that
differ between A and B by more than 1e-8 relative.
"""
function compare(runs_a, runs_b, rounds; noise = 0.05)
    idx(d) = Dict(key(r) => r for r in d["records"])
    A = [idx(d) for d in runs_a]; B = [idx(d) for d in runs_b]
    cases = [key(r) for r in runs_b[1]["records"]]
    rows = []; diffs = []
    for k in cases
        ratios = Float64[]
        for i in 1:rounds
            ta = [get(x[k], "time_med_s", NaN) for x in A[2i-1:2i] if haskey(x, k)]
            tb = [get(x[k], "time_med_s", NaN) for x in B[2i-1:2i] if haskey(x, k)]
            (length(ta) == 2 && length(tb) == 2 && all(isfinite, ta) && all(isfinite, tb)) || continue
            push!(ratios, sum(tb) / sum(ta))
        end
        if isempty(ratios)
            push!(rows, (k..., NaN, NaN, NaN, NaN, NaN, "not run on both"))
            continue
        end
        lo, hi = extrema(ratios)
        verdict = hi < 1 - noise ? "faster" : lo > 1 + noise ? "slower" : "no change"
        ta = median(x[k]["time_med_s"] for x in A if haskey(x, k) && haskey(x[k], "time_med_s"))
        tb = median(x[k]["time_med_s"] for x in B if haskey(x, k) && haskey(x[k], "time_med_s"))
        push!(rows, (k..., ta, tb, median(ratios), lo, hi, verdict))
        ra, rb = get(A[1], k, Dict()), get(B[1], k, Dict())
        for (n, vb) in get(rb, "results", Dict())
            va = get(get(ra, "results", Dict()), n, nothing)
            (va isa Real && vb isa Real) || continue
            rel = abs(vb - va) / max(abs(va), 1e-300)
            rel > 1e-8 && push!(diffs, (k..., n, va, vb, rel))
        end
    end
    return rows, diffs
end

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
    @printf(io, "Ratio B/A of the median times per round; faster or slower only when every round is beyond %.0f %%.\n\n",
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
            @printf(io, "| %s | %s | %s | %.10g | %.10g | %.1e |\n", s, c, n, va, vb, rel)
        end
    end
    return String(take!(io))
end

if abspath(PROGRAM_FILE) == @__FILE__
    i = findfirst(a -> startswith(a, "--noise="), ARGS)
    noise = i === nothing ? 0.05 : parse(Float64, split(ARGS[i], "=")[2])
    mode, path = ARGS[1], ARGS[2]
    print(mode == "run" ? run_markdown(load(path)) : abba_markdown(path; noise = noise))
end
