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
    return bytes2hex(sha1(reduce(vcat, read.(sort(files)); init = UInt8[])))[1:8]
end

function git_commit(dir)
    try
        return strip(read(`git -C $dir rev-parse --short HEAD`, String))
    catch
        return "none"
    end
end

const SINK = Ref(0.0)                       # keeps the calibration results alive (no dead-code elimination)
const SEED = Ref(0.3)

"""Calibration kernels [s]: LU of a dense complex 400 x 400 matrix (BLAS/LAPACK) and a scalar loop (Julia code)."""
function calibrate()
    A = [sin(1.0i + 2j) + 1im * cos(i - 0.5j) + (i == j ? 400 : 0) for i in 1:400, j in 1:400]
    blas() = (SINK[] = real(lu(A).factors[1]))
    function scalar()                       # logistic map: each step depends on the last, no vectorising
        x = SEED[]
        for _ in 1:20_000_000
            x = 3.9x * (1 - x)
        end
        SINK[] = x
    end
    blas(); scalar()
    tb = minimum(@elapsed(blas()) for _ in 1:20)
    ts = minimum(@elapsed(scalar()) for _ in 1:5)
    return (blas_s = tb, scalar_s = ts, unit_s = sqrt(tb * ts))
end


const RUN = Dict{String,Any}()
const RECORDS = Vector{Dict{String,Any}}()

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

function save_run(path)
    mkpath(dirname(path))
    open(io -> JSON.print(io, Dict("run" => RUN, "records" => RECORDS), 1), path, "w")
    println("results: $path")
end

# ------------------------------------------------------------------------------------------------ measuring

const QUICK = Ref(false)

"""
    bench_case(f, suite, case; setup = () -> nothing, results = r -> Dict())

Time `f(setup())`: one untimed call (compilation), then repeated calls until about one second of timed calls, at least
three and at most ten (`--quick`: three). `setup` runs before every call and is not timed (a new output folder for a
cold case). `results(r)` turns the return value of the last call into the recorded results. An exception is recorded
as an error of the case.
"""
function bench_case(f, suite::AbstractString, case::AbstractString; setup = () -> nothing,
                    results = r -> Dict{String,Any}())
    rec = Dict{String,Any}("suite" => suite, "case" => case)
    try
        f(setup())
        times = Float64[]; allocs = Float64[]; gcs = Float64[]
        r = nothing
        nmin, nmax = QUICK[] ? (3, 3) : (3, 10)
        while length(times) < nmax && (length(times) < nmin || sum(times) < 1.0)
            x = setup()
            s = @timed f(x)
            push!(times, s.time); push!(allocs, s.bytes / 2^20); push!(gcs, s.gctime)
            r = s.value
        end
        merge!(rec, Dict("time_min_s" => minimum(times), "time_med_s" => median(times), "reps" => length(times),
                         "alloc_MiB" => median(allocs), "gc_frac" => sum(gcs) / sum(times),
                         "results" => results(r)))
        @printf("  %-14s %-40s %9.4f s (min %9.4f, %2d calls) %8.0f MiB  %s\n", suite, case, rec["time_med_s"],
                rec["time_min_s"], rec["reps"], rec["alloc_MiB"], fmt_results(rec["results"]))
    catch err
        rec["error"] = sprint(showerror, err)[1:min(end, 300)]
        @printf("  %-14s %-40s ERROR %s\n", suite, case, rec["error"])
    end
    push!(RECORDS, rec)
    flush(stdout)
    return rec
end

fmt_results(d) = join(("$k = $(v isa Real ? @sprintf("%.6g", v) : v)" for (k, v) in sort(collect(d))), ", ")
