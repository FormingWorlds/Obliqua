# Measuring and recording of the benchmarks (bench/rules.md). Included by runbench.jl.

using Obliqua, Printf, Logging, LinearAlgebra, Statistics, Dates, JSON, SHA

const BENCH_DIR = @__DIR__
const ROOT = normpath(joinpath(BENCH_DIR, ".."))

# ------------------------------------------------------------------------------------------------ run metadata

"""SHA-1 (8 characters) of the `.jl` files under the loaded package's `src`: tells uncommitted versions apart."""
function source_hash()
    src = dirname(pathof(Obliqua))
    files = String[]
    for (d, _, fs) in walkdir(src), f in fs
        endswith(f, ".jl") && push!(files, joinpath(d, f))
    end
    # sorted, so the hash does not depend on the directory order
    return bytes2hex(sha1(reduce(vcat, read.(sort(files)); init = UInt8[])))[1:8]
end

"""Short commit of the repository at `dir`, or "none" outside git."""
function git_commit(dir)
    try
        return strip(read(`git -C $dir rev-parse --short HEAD`, String))
    catch
        return "none"
    end
end

const SINK = Ref(0.0)                       # keeps the calibration results alive (no dead-code elimination)
const SEED = Ref(0.3)                       # read at run time, so the loop is not evaluated at compile time

"""Calibration kernels [s]: LU of a dense complex 400 x 400 matrix (BLAS/LAPACK) and a scalar loop (Julia code)."""
function calibrate()
    # diagonally dominant, so the LU is well conditioned
    A = [sin(1.0i + 2j) + 1im * cos(i - 0.5j) + (i == j ? 400 : 0) for i in 1:400, j in 1:400]
    blas() = (SINK[] = real(lu(A).factors[1]))
    function scalar()                       # logistic map: each step depends on the last, no vectorising
        x = SEED[]
        for _ in 1:20_000_000
            x = 3.9x * (1 - x)
        end
        SINK[] = x
    end
    blas(); scalar()                        # compile
    # minimum over repeats: the least disturbed by other load
    tb = minimum(@elapsed(blas()) for _ in 1:20)
    ts = minimum(@elapsed(scalar()) for _ in 1:5)
    return (blas_s = tb, scalar_s = ts, unit_s = sqrt(tb * ts))     # unit: geometric mean
end


const RUN = Dict{String,Any}()              # metadata of this run
const RECORDS = Vector{Dict{String,Any}}()  # one entry per case

"""Start a run: one BLAS thread, empty records, the metadata and the calibration of this machine."""
function start_run(; label = "", quick = false)
    BLAS.set_num_threads(1)
    Threads.nthreads() > 1 && @warn "bench: $(Threads.nthreads()) Julia threads; the cases are timed on one"
    empty!(RECORDS)
    merge!(RUN, Dict(
        "label" => label, "quick" => quick, "date" => string(now()),
        "commit" => git_commit(dirname(dirname(pathof(Obliqua)))), "src" => source_hash(),
        "julia" => string(VERSION), "host" => gethostname(), "cpu" => Sys.cpu_info()[1].model,
        "threads" => Threads.nthreads(), "blas_threads" => BLAS.get_num_threads(),
        "calibration" => Dict(pairs(calibrate())),
    ))
    c = RUN["calibration"]
    @printf("bench run %s: commit %s, sources %s, %s (%s), Julia %s\n", label, RUN["commit"], RUN["src"],
            RUN["host"], RUN["cpu"], RUN["julia"])
    @printf("calibration: LU %.3f ms, scalar loop %.3f ms, unit %.3f ms\n", 1e3c[:blas_s], 1e3c[:scalar_s],
            1e3c[:unit_s])
end

"""Write the metadata and records of the run to `path` as JSON."""
function save_run(path)
    mkpath(dirname(path))
    # to text first: an error while writing would leave an empty file
    text = JSON.json(Dict("run" => RUN, "records" => RECORDS), 1)
    write(path, text)
    println("results: $path")
end

# ------------------------------------------------------------------------------------------------ measuring

const QUICK = Ref(false)                    # --quick (set by runbench.jl)

# Solver storage of a case (Veitchii: bytes held by its largest solve and largest error estimate, from the array sizes,
# so the same in every call). An older version without it records none, so an A/B comparison still runs.
const VEITCHII = isdefined(Obliqua, :Veitchii) ? Obliqua.Veitchii : nothing
has_storage() = VEITCHII !== nothing && isdefined(VEITCHII, :storage_peaks)
storage_reset() = has_storage() ? VEITCHII.reset_storage!() : nothing
storage_MiB() = has_storage() ? Dict{String,Any}(string(k) => v / 2^20 for (k, v) in pairs(VEITCHII.storage_peaks())) :
                nothing

"""
    bench_case(f, suite, case; setup = () -> nothing, results = r -> Dict(), evals = 1)

Time `f(setup())`: one untimed call (compilation), then at least three and at most 30 calls, until about one second of
timed calls (`--quick`: 0.3 s and 20 calls). The fastest call is the time of the case: load on the machine only adds
time, so the minimum varies least between runs. `setup` runs before every call and is not timed (a new output folder for a
cold case). Calls of microseconds are timed `evals` at a time, and the time is that of one. `results(r)` turns the return value of the last call into the recorded results. An exception is recorded
as an error of the case.
"""
function bench_case(f, suite::AbstractString, case::AbstractString; setup = () -> nothing,
                    results = r -> Dict{String,Any}(), evals::Integer = 1)
    rec = Dict{String,Any}("suite" => suite, "case" => case)
    try
        f(setup())                          # compile, not timed
        storage_reset()
        times = Float64[]; allocs = Float64[]; gcs = Float64[]
        r = nothing
        nmax, budget = QUICK[] ? (20, 0.3) : (30, 1.0)
        # at least three calls, then until the time budget [s] or nmax calls
        while length(times) < 3 || (length(times) < nmax && sum(times) < budget)
            x = setup()                     # not timed
            s = @timed (for _ in 2:evals; f(x); end; f(x))
            push!(times, s.time); push!(allocs, s.bytes / 2^20 / evals); push!(gcs, s.gctime)
            r = s.value
        end
        merge!(rec, Dict("time_min_s" => minimum(times) / evals, "time_med_s" => median(times) / evals, "reps" => length(times),
                         "alloc_MiB" => median(allocs), "gc_frac" => sum(gcs) / sum(times),
                         "results" => storable(results(r))))
        st = storage_MiB()
        st === nothing || (rec["storage_MiB"] = st)
        @printf("  %-14s %-40s %10.4g s (median %10.4g, %2d calls) %8.0f MiB%s  %s\n", suite, case, rec["time_min_s"],
                rec["time_med_s"], rec["reps"], rec["alloc_MiB"],
                st === nothing || iszero(maximum(values(st))) ? "" : @sprintf(" (held %.1f / %.1f MiB)", st["solve"], st["estimate"]),
                fmt_results(rec["results"]))
    catch err
        # keep going: a case this version cannot run is recorded, not skipped
        rec["error"] = first(sprint(showerror, err), 300)
        @printf("  %-14s %-40s ERROR %s\n", suite, case, rec["error"])
    end
    push!(RECORDS, rec)
    flush(stdout)                           # show progress in CI logs
    return rec
end

# results as JSON can hold them: NaN and Inf as text, which the comparison reports as a difference
storable(d) = Dict{String,Any}(k => v isa AbstractFloat && !isfinite(v) ? string(v) : v for (k, v) in d)

# results of a case as "name = value, ..." for the terminal
fmt_results(d) = join(("$k = $(v isa Real ? @sprintf("%.6g", v) : v)" for (k, v) in sort(collect(d); by = first)), ", ")
