# Records the outcome of every testset (included by runtests.jl), so that the documentation can show which checks passed.

using JSON, Test

"""Testset that counts its results and keeps its nested testsets; it prints failures and errors when they happen."""
mutable struct RecordedSet <: Test.AbstractTestSet
    name::String
    pass::Int
    fail::Int                       # failed tests and errors
    broken::Int
    children::Vector{RecordedSet}
    start::Float64
    seconds::Float64
    RecordedSet(name::AbstractString; kwargs...) = new(name, 0, 0, 0, RecordedSet[], time(), 0.0)
end

Test.record(s::RecordedSet, r::Test.Pass) = (s.pass += 1; r)
Test.record(s::RecordedSet, r::Test.Broken) = (s.broken += 1; r)
Test.record(s::RecordedSet, c::RecordedSet) = (push!(s.children, c); c)
# everything else is a failure or an error
Test.record(s::RecordedSet, r) = (s.fail += 1; println("\n", s.name, ": ", r, "\n"); r)

function Test.finish(s::RecordedSet)
    s.seconds = time() - s.start
    # nested testsets go to their parent, the outermost one to the caller
    Test.get_testset_depth() > 0 && Test.record(Test.get_testset(), s)
    return s
end

"""Number of results of kind `f` (`:pass`, `:fail`, `:broken`) in `s` and its nested testsets."""
total(s::RecordedSet, f::Symbol) = getfield(s, f) + sum(c -> total(c, f), s.children; init = 0)

# as written to the results file
as_dict(s::RecordedSet) = Dict("name" => s.name, "pass" => total(s, :pass), "fail" => total(s, :fail),
                               "broken" => total(s, :broken), "seconds" => s.seconds, "children" => as_dict.(s.children))

"""Return the results from a fresh module. Print one summary per top-level file."""
function run_recorded(name, file)
    s = @testset RecordedSet "$name" begin
        scope = Core.eval(Main, :(module $(gensym(:Tests)) end))
        Core.eval(scope, :(using Main: ROOT_DIR, RES_DIR, TEST_DIR, OUT_DIR, visc_interfaces, rtol, atol))
        Base.include(scope, file)
    end
    Test.get_testset_depth() > 0 && return s
    p, f, b = total(s, :pass), total(s, :fail), total(s, :broken)
    println(f == 0 ? "✓ " : "✗ ", rpad(name, 22), lpad(p, 6), " passed", f > 0 ? ", $f FAILED" : "",
            b > 0 ? ", $b broken" : "", "  (", round(s.seconds; digits = 1), " s)")
    flush(stdout)
    return s
end

"""Check each file and require the sum of fast file times to stay below 400 s."""
function check_limits(suite, selected, results)
    for (file, result) in zip(selected, results)
        limit = LIMITS[file.tier]
        result.seconds <= limit || error("$(file.name) exceeded the $(file.tier) limit of $limit s")
        total(result, :pass) + total(result, :fail) > 0 || error("No checks in $(file.path)")
    end
    if suite == "fast" && sum(r -> r.seconds, results) >= 400
        error("The fast suite must take less than 400 s")
    end
    return nothing
end

"""Short commit of this repository, or "none" outside git."""
function test_commit()
    try
        return String(strip(read(`git -C $(@__DIR__) rev-parse --short HEAD`, String)))
    catch
        return "none"
    end
end

"""Write the outcome of the test files `sets` to `path` as JSON, with the commit and the date."""
function save_tests(path, sets, files)
    data = [merge(as_dict(s), Dict("tier" => string(f.tier))) for (s, f) in zip(sets, files)]
    mkpath(dirname(abspath(path)))
    open(io -> JSON.print(io, Dict("commit" => test_commit(), "date" => Libc.strftime("%Y-%m-%dT%H:%M:%S", time()), "files" => data), 1), path, "w")
end
