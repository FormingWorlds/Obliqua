# The page "Latest results": tests and benchmarks of run_tides, of its parts and of the solvers, one card each.
# Included by make.jl. Inputs are the files of the test and benchmark runs.

include(joinpath(@__DIR__, "..", "bench", "history.jl"))

# card: title, what it does, tests (test file, or "file:testset" for one testset of it), benchmark suites (first: the headline)
const RUN_TIDES = [("run_tides", "The complete calculation", ["obliqua"], ["obliqua"])]
const STAGES = [
    ("Config", "Read and check the options", ["config"], ["config"]),
    ("Interior", "Profiles, gravity and phases", ["interior", "interfaces"], ["interior"]),
    ("Spectrum", "Tidal modes and Hansen coefficients", ["spectrum", "hansen"], ["spectrum", "hansen"]),
    ("Rheology", "Complex moduli per frequency", ["rheology", "gassmann"], ["rheology"]),
    ("Segments", "Layers to segments, a model for each", ["segments"], ["segments"]),
    ("Solver", "Love numbers and heating per segment", ["driver", "response", "profile_coupling"], ["solver", "response"]),
    ("Stacking", "Segments to one planet", ["stacking", "segments:load rule of the stacking"], ["stacking"]),
    ("Clamps", "Passivity and Love number limits",
     ["clamps", "obliqua:cap_lovenumber", "profile_coupling:nonnegative_heating: clamp and report, never flip"], ["clamps"]),
    ("Output", "Heating, power and netCDF file", ["output"], ["output"]),
]
const WHOLE_COLUMN = "fluid_column:run_tides: whole column and new profiles"
const MELT = "fluid_column:run_tides: melt below porosity_thresh keeps its fraction (Gassmann layers)"
const ZERO_FREQUENCY = "fluid_column:run_tides: zero-frequency switch stays local"
const SOLVERS = [
    ("solid1d", "Propagator matrix", ["solid1d", "obliqua:solid1d module"], ["solid1d"]),
    ("solid1d-relax", "Relaxation", ["solid1d_relax", "obliqua:solid1d-relax module", WHOLE_COLUMN, ZERO_FREQUENCY], ["solid1d_relax"]),
    ("solid1d-mush", "Propagator matrix, two-phase", ["solid1d_mush", "obliqua:solid1d-mush module", MELT], ["solid1d_mush"]),
    ("solid1d-mush-relax", "Relaxation, two-phase",
     ["solid1d_mush_relax", "mush_interfaces", "obliqua:solid1d-mush-relax module", WHOLE_COLUMN], ["solid1d_mush_relax"]),
    ("fluid1d-relax", "Relaxation, whole column", ["fluid1d_relax", WHOLE_COLUMN, MELT], ["fluid1d_relax"]),
    ("veitchii", "Face nodes and adapted grid, whole column", ["veitchii_smoke", "veitchii", "veitchii_run"],
     ["veitchii"]),
    ("solid1d-equil-relax", "Equilibrium tide", ["solid1d_equil_relax", WHOLE_COLUMN, MELT, ZERO_FREQUENCY], String[]),
    ("solid0d", "Homogeneous sphere", ["solid0d"], String[]),
    ("fluid0d, fluid1d", "Magma ocean",
     ["fluid0d", "fluid_heating", "obliqua:Fluid module models", WHOLE_COLUMN, MELT, ZERO_FREQUENCY], String[]),
    ("interp", "Interpolation between segments", String[], String[]),
]
# the smoke test runs every model with an entry in MODEL_INPUTS
for (models, _, tests, _) in SOLVERS
    append!(tests, ["smoke:Tidal response of $m" for m in split(models, ", ") if haskey(Obliqua.MODEL_INPUTS, m)])
end

const HISTORY_SHOWN = 100            # changes of main in the charts

esc(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;", "`" => "&#96;")

"""Time [s] with a fitting unit."""
function fmt_time(t)
    f, u = t < 1e-6 ? (1e9, "ns") : t < 1e-3 ? (1e6, "µs") : t < 1 ? (1e3, "ms") : (1.0, "s")
    return @sprintf("%.3g %s", round(f * t; sigdigits = 3), u)
end

"""Count with separators: 21,806."""
fmt_count(n) = replace(string(n), r"(?<=\d)(?=(\d{3})+$)" => ",")

"""Whether suite `s` has at least two points to draw."""
has_history(d, s) = count(!isnothing, get(d.history.suites, s, [])) > 1

mark(ok) = ok === nothing ? "<span class=\"ob-mark none\">–</span>" :
           ok ? "<span class=\"ob-mark ok\" title=\"passed\">✓</span>" : "<span class=\"ob-mark bad\" title=\"failed\">✗</span>"

"""Testsets of a card: those named in `specs`, from the recorded test files `files`."""
function find_tests(files, specs)
    found = []
    for spec in specs
        file, set = (split(spec, ":"; limit = 2)..., nothing)
        haskey(files, file) || continue
        f = files[file]
        # the outer testset of a file only repeats its name: take what is inside
        inner = vcat((isempty(c["children"]) ? [c] : c["children"] for c in f["children"])...)
        if set === nothing
            append!(found, inner)
            # results outside these testsets, e.g. an error that stopped the file
            pass, fail = (f[k] - sum(c -> c[k], inner; init = 0) for k in ("pass", "fail"))
            pass + fail > 0 && push!(found, Dict("name" => "outside a testset", "pass" => pass, "fail" => fail))
        else
            i = findall(c -> c["name"] == set, inner)
            # the file stopped before this testset, or the testset has another name now
            isempty(i) ? push!(found, Dict("name" => "$set (did not run)", "pass" => 0, "fail" => 1)) : append!(found, inner[i])
        end
    end
    return found
end

"""Verdict of a suite from its A/B rows: slower or faster as soon as one case is."""
function suite_verdict(rows)
    v = [r[8] for r in rows]
    isempty(v) && return ""
    for (word, sign) in (("slower", "▲"), ("faster", "▼"))
        i = findall(==(word), v)
        isempty(i) && continue
        worst = argmax(j -> abs(log(rows[j][5])), i)
        return @sprintf("<span class=\"ob-verdict %s\">%s %.0f %% %s</span>", word, sign, 100abs(rows[worst][5] - 1), word)
    end
    all(==("not run on both"), v) && return "<span class=\"ob-verdict\">new</span>"
    return "<span class=\"ob-verdict\">no change</span>"
end

"""One card: a summary line (check mark, name, tests, time, change; open when something failed), and the chart, cases and testsets when opened."""
function card(io, (title, about, tests, suites), d; open = false, chart = true)
    found = find_tests(d.files, tests)
    absent = unique(first(split(spec, ":"; limit = 2)) for spec in tests)
    filter!(file -> !haskey(d.files, file), absent)
    pass, fail = (sum(c -> c[k], found; init = 0) for k in ("pass", "fail"))
    recs = [r for s in suites for r in d.records if r["suite"] == s]
    rows = [r for s in suites for r in d.rows if r[1] == s]
    timed = filter(r -> haskey(r, "time_min_s"), recs)
    broken = length(timed) < length(recs)                  # a benchmark case that does not run

    if !isempty(found) && !isempty(absent)
        about *= length(absent) == 1 ? " (1 file not run)" : " ($(length(absent)) files not run)"
    end
    println(io, "<details class=\"ob-card\"", open || fail > 0 || broken ? " open" : "", "><summary>")
    println(io, mark(fail > 0 || broken ? false : isempty(found) || !isempty(absent) ? nothing : true))
    println(io, "<span class=\"ob-name\"><b>", esc(title), "</b><small>", esc(about), "</small></span>")
    println(io, "<span class=\"ob-tests\">", fail > 0 ? "$fail of $(fmt_count(pass + fail)) failed" : isempty(found) ? "not run" : "$(fmt_count(pass)) checks", "</span>")
    print(io, "<span class=\"ob-time\">")
    if !isempty(timed)
        t = timed[1]["time_min_s"]
        print(io, fmt_time(t))
        share = get(d.shares, suites[1], nothing)          # stages: part of the time of run_tides
        share === nothing || @printf(io, "<i title=\"%.2g %% of run_tides\"><i style=\"width:%.1f%%\"></i></i>", 100share, 100share)
    end
    println(io, "</span><span class=\"ob-change\">", broken ? "<span class=\"ob-verdict slower\">failed</span>" : suite_verdict(rows), "</span></summary><div class=\"ob-body\">")

    if chart && !isempty(suites) && has_history(d, suites[1])
        println(io, "<div class=\"ob-chart\" data-suites=\"", suites[1], "\"></div>")
    end
    if !isempty(recs)
        println(io, "<table class=\"ob-cases\"><thead><tr><th>Benchmark</th><th>Time</th><th>Memory</th><th>vs previous</th></tr></thead><tbody>")
        for r in recs
            name = length(suites) > 1 ? r["suite"] * " " * r["case"] : r["case"]
            print(io, "<tr><td>", esc(name), "</td>")
            if haskey(r, "time_min_s")
                i = findfirst(x -> x[1:2] == key(r), rows)
                # ratio to the previous state of main, with the range of the rounds
                ab = i === nothing ? "" : isnan(rows[i][5]) ? "new" :
                     @sprintf("<span title=\"%.3f to %.3f\">×%.2f</span>", rows[i][6], rows[i][7], rows[i][5])
                mem = r["alloc_MiB"] < 1 ? @sprintf("%.0f KiB", 1024r["alloc_MiB"]) : @sprintf("%.0f MiB", r["alloc_MiB"])
                println(io, "<td>", fmt_time(r["time_min_s"]), "</td><td>", mem, "</td><td>", ab, "</td></tr>")
            else
                println(io, "<td colspan=\"3\">", mark(false), esc(first(r["error"], 120)), "</td></tr>")
            end
        end
        println(io, "</tbody></table>")
    end
    # results that the latest change moved
    for (s, c, n, va, vb, _) in d.diffs
        s in suites && println(io, "<p class=\"ob-note\">Result changed: ", esc("$c, $n: $(fmt(va)) → $(fmt(vb))"), "</p>")
    end
    if !isempty(found) || !isempty(absent)
        println(io, "<ul class=\"ob-checks\">")
        for file in absent
            println(io, "<li>", mark(nothing), esc(file), " (not run)</li>")
        end
        for c in found
            println(io, "<li>", mark(c["fail"] == 0), esc(c["name"]), " <small>", c["pass"] + c["fail"], "</small></li>")
        end
        println(io, "</ul>")
    end
    println(io, "</div></details>")
end

"""
    results_page(; tests, bench, abba, history) -> String

Markdown of the page from the recorded tests (test/recorder.jl), the quick benchmarks, the A/B comparison directory and the
history directory; a path that does not exist leaves its part out.
"""
function results_page(; tests = "", bench = "", abba = "", history = "")
    t = isfile(tests) ? load(tests) : Dict("files" => [])
    files = Dict{String,Any}(f["name"] => f for f in t["files"])
    run, records = isfile(bench) ? (b = load(bench); (b["run"], b["records"])) : (nothing, [])
    rows, diffs = [], []
    if isfile(joinpath(abba, "abba.json"))
        n = load(joinpath(abba, "abba.json"))["rounds"]
        runs(v) = [load(joinpath(abba, "r$(i)_$(v)$(j).json")) for i in 1:n for j in 1:2]
        rows, diffs = compare(runs("A"), runs("B"), n)
    end
    # part of every stage in the time of all stages
    stage_times = Dict(r["suite"] => r["time_min_s"] for r in records
                       if haskey(r, "time_min_s") && any(s -> s[4][1] == r["suite"], STAGES))
    shares = Dict(s => t / sum(values(stage_times)) for (s, t) in stage_times)
    d = (; files, records, rows, diffs, shares, history = history_series(history))

    io = IOBuffer()
    println(io, "# Latest results\n")
    if isempty(files) && isempty(records)
        println(io, "This build of the documentation has no test or benchmark results. See [Benchmarking](@ref) for how to add them.")
        return String(take!(io))
    end
    raw(f) = (println(io, "```@raw html"); f(); println(io, "```\n"))

    raw() do
        pass, fail = (sum(f -> f[k], values(files); init = 0) for k in ("pass", "fail"))
        errors = count(r -> haskey(r, "error"), records)
        slower = count(r -> r[8] == "slower", rows)
        faster = count(r -> r[8] == "faster", rows)
        tile(ok, value, label) = println(io, "<div>", mark(ok), "<b>", value, "</b><small>", label, "</small></div>")
        println(io, "<div class=\"ob-tiles\">")
        isempty(files) ? tile(nothing, "No", "test results") : tile(fail == 0, fail == 0 ? fmt_count(pass) : "$fail of $(fmt_count(pass + fail))", fail == 0 ? "checks passed" : "checks failed")
        isempty(records) || tile(errors == 0, length(records) - errors, "benchmarks run" * (errors > 0 ? ", $errors failed" : ""))
        isempty(rows) || tile(slower == 0, slower > 0 ? slower : faster > 0 ? faster : "0",
                              slower > 0 ? "cases slower" : faster > 0 ? "cases faster" : "cases slower")
        println(io, "</div>")
        # the two can come from different commits: the page takes the runs that are finished when it is built
        println(io, "<p class=\"ob-note\">")
        haskey(t, "commit") && println(io, "Tests: commit ", esc(t["commit"]), ", ", first(t["date"], 10), ".")
        run === nothing || println(io, "Benchmarks: commit ", esc(run["commit"]), ", ", first(run["date"], 10), ", ", esc(run["cpu"]),
                                   ", Julia ", run["julia"], ".")
        println(io, "Click a block for its checks and timings.</p>")
        any(s -> has_history(d, s), keys(d.history.suites)) ||
            println(io, "<p class=\"ob-note\">Charts of the run time appear here after two benchmarked changes of main.</p>")
        # last changes only; the curves keep their value relative to the first entry
        keep = max(1, length(d.history.entries) - HISTORY_SHOWN + 1):length(d.history.entries)
        data = Dict("entries" => d.history.entries[keep], "suites" => Dict(s => v[keep] for (s, v) in d.history.suites),
                    "repo" => "https://github.com/FormingWorlds/Obliqua")
        println(io, "<script type=\"application/json\" id=\"ob-data\">", replace(JSON.json(data), "<" => "\\u003c", "`" => "\\u0060"),
                "</script>")
    end

    println(io, "### Complete run\n")
    raw(() -> foreach(c -> card(io, c, d; open = true), RUN_TIDES))
    println(io, "### Parts\n")
    raw() do
        isempty(shares) || println(io, "<p class=\"ob-note\">The bar is the share of the run time.</p>")
        foreach(c -> card(io, c, d), STAGES)
    end
    println(io, "### Solvers\n")
    raw() do
        # one chart for all solvers, so their cards have none
        timed = [c[4][1] for c in SOLVERS if !isempty(c[4]) && has_history(d, c[4][1])]
        isempty(timed) || println(io, "<div class=\"ob-chart\" data-suites=\"", join(timed, ","), "\"></div>")
        foreach(c -> card(io, c, d; chart = false), SOLVERS)
    end
    # test files that no card shows
    shown = Set(first(split(t, ":")) for c in vcat(RUN_TIDES, STAGES, SOLVERS) for t in c[3])
    rest = sort(setdiff(collect(keys(files)), shown))
    haskey(files, "smoke") && push!(rest, "smoke:Equilibrium and dissipative limits")
    if !isempty(rest)
        println(io, "### Shared code\n")
        raw(() -> card(io, ("Numerics and helpers", join((first(split(t, ":"; limit = 2)) for t in rest), ", "), rest, String[]), d))
    end
    return String(take!(io))
end
