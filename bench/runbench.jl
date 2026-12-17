#!/usr/bin/env -S julia --color=yes --startup-file=no
# Run the benchmarks (bench/rules.md):
#   julia --project=. bench/runbench.jl [suite ...] [--quick] [--out=FILE] [--label=NAME]
# A suite is the name of a bench_<suite>.jl file ("all" or none: every suite). Results are written as JSON to FILE
# (default bench/results/<date>_<label>.json) and printed.

include(joinpath(@__DIR__, "harness.jl"))
include(joinpath(@__DIR__, "fixtures.jl"))

# value of --name=value, or the default
opt(name, default) = (a = findfirst(x -> startswith(x, "--$name="), ARGS); a === nothing ? default : split(ARGS[a], "=", limit = 2)[2])
QUICK[] = "--quick" in ARGS
label = opt("label", "local")
out = opt("out", joinpath(BENCH_DIR, "results", Dates.format(now(), "yyyymmdd_HHMMSS") * "_" * label * ".json"))

# suites: the bench_<suite>.jl files, all of them unless some are named
available = sort([m[1] for m in (match(r"^bench_(.+)\.jl$", f) for f in readdir(BENCH_DIR)) if m !== nothing])
asked = filter(a -> !startswith(a, "--"), ARGS)
suites = (isempty(asked) || "all" in asked) ? available : asked
unknown = setdiff(suites, available)
isempty(unknown) || error("unknown suites: $(join(unknown, ", ")); available: $(join(available, ", "))")

# errors only, so that logging does not add to the times
global_logger(ConsoleLogger(stderr, Logging.Error))
start_run(; label = label, quick = QUICK[])
t0 = time()
for s in suites
    println("== $s")
    include(joinpath(BENCH_DIR, "bench_$s.jl"))    # runs its cases, which fill RECORDS
end
RUN["wall_s"] = time() - t0
save_run(out)
n_err = count(r -> haskey(r, "error"), RECORDS)
@printf("%d cases, %d errors, %.0f s\n", length(RECORDS), n_err, RUN["wall_s"])
