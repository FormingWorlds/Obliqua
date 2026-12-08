#!/usr/bin/env -S julia --startup-file=no
# Performance history of main (bench/rules.md): one entry per change of main, kept on the branch `bench-data` by the
# benchmark workflow, and its figure in the documentation.
#   julia --project=. bench/history.jl entry LATEST.json ABBA_DIR|- SHA SUBJECT OUT.json
#   julia --project=. bench/history.jl plot HISTORY_DIR OUT.svg
#
# An entry holds, per suite, the cost in calibration units of the quick run and the step B/A of the A/B comparison
# against the previous state of main (geometric means over the cases of the suite). The figure chains the steps: the
# time of a suite relative to its first entry is the product of all later steps. Every step is measured on one
# machine, so the chain does not depend on which runner the jobs got; its noise grows with the number of steps.

include(joinpath(@__DIR__, "report.jl"))

geomean(v) = isempty(v) ? NaN : exp(sum(log, v) / length(v))

"""History entry of one change of main from its quick run `latest` and A/B directory `abba` (or "-")."""
function history_entry(latest, abba, sha, subject)
    d = load(latest)
    unit = d["run"]["calibration"]["unit_s"]
    suites = unique(r["suite"] for r in d["records"])
    cost = Dict{String,Float64}()
    for s in suites
        g = geomean([r["time_med_s"] / unit for r in d["records"] if r["suite"] == s && haskey(r, "time_med_s")])
        isfinite(g) && (cost[s] = g)                 # a suite with errors only has no cost
    end
    step = Dict{String,Float64}()
    if abba != "-" && isfile(joinpath(abba, "abba.json"))
        meta = load(joinpath(abba, "abba.json")); n = meta["rounds"]
        runs(v) = [load(joinpath(abba, "r$(i)_$(v)$(j).json")) for i in 1:n for j in 1:2]
        rows, _ = compare(runs("A"), runs("B"), n)
        for s in suites
            g = geomean([r[5] for r in rows if r[1] == s && !isnan(r[5])])
            isnan(g) || (step[s] = g)
        end
    end
    m = match(r"\(#(\d+)\)\s*$", subject)
    return Dict("sha" => sha, "pr" => m === nothing ? nothing : parse(Int, m[1]), "subject" => subject,
                "date" => d["run"]["date"], "host" => d["run"]["host"], "cpu" => d["run"]["cpu"],
                "cost" => cost, "step" => step)
end

"""Figure of the history in `dir` (one JSON entry per change, named by commit date): chained A/B steps and costs per suite.
Needs Plots loaded by the caller."""
function plot_history(dir, out)
    # file names start with the commit date (bench.yml), so their order is that of main
    E = [load(f) for f in sort(filter(f -> endswith(f, ".json"), readdir(dir; join = true)))]
    isempty(E) && error("no history entries in $dir")
    suites = sort(unique(s for e in E for s in keys(e["cost"])))
    labels = [e["pr"] === nothing ? first(e["sha"], 7) : "#$(e["pr"])" for e in E]
    x = 1:length(E)
    # Wong palette
    colours = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#000000"]
    styles = [:solid, :dash, :dot]
    common = (xticks = (x, labels), xrotation = 45, framestyle = :box, tick_direction = :in, legend = :outerright,
              fontfamily = "sans-serif", grid = false)
    p1 = plot(; ylabel = "time / first entry", title = "Chained A/B steps", common...)
    hline!(p1, [1.0]; color = :gray, linestyle = :dot, label = "")
    p2 = plot(; ylabel = "cost [calibration units]", title = "Cost of the quick run", yscale = :log10, common...)
    for (k, s) in enumerate(suites)
        rel = Float64[]; r = NaN
        for e in E
            if haskey(e["cost"], s)
                r = isnan(r) ? 1.0 : r * get(e["step"], s, 1.0)   # no A/B for this suite: counted as no change
                push!(rel, r)
            else
                push!(rel, NaN)                                   # not run at this change: a gap
            end
        end
        cost = [get(e["cost"], s, NaN) for e in E]
        kw = (label = s, color = colours[mod1(k, length(colours))], linestyle = styles[mod1(cld(k, length(colours)), 3)],
              marker = :circle, markersize = 3)
        plot!(p1, x, rel; kw...)
        plot!(p2, x, cost; kw...)
    end
    fig = plot(p1, p2; layout = (2, 1), size = (900, 750), dpi = 150, left_margin = 5Plots.mm,
                            bottom_margin = 5Plots.mm)
    mkpath(dirname(out))
    savefig(fig, out)
    return length(E)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS[1] == "entry"
        latest, abba, sha, subject, out = ARGS[2:6]
        mkpath(dirname(out))
        open(io -> JSON.print(io, history_entry(latest, abba, sha, subject), 1), out, "w")
        println("history entry: $out")
    else
        ENV["GKSwstype"] = "100"
        @eval using Plots
        n = Base.invokelatest(plot_history, ARGS[2], ARGS[3])
        println("history figure of $n entries: $(ARGS[3])")
    end
end
