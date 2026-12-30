using Glob

"""Time limits per test file in seconds."""
const LIMITS = (unit = 30, smoke = 120, integration = 300, slow = 3600)

"""Read the tier without executing tests from unselected files."""
function file_tier(path)
    lines = filter(line -> occursin(r"^\s*const\s+TIER\b", line), readlines(path))
    length(lines) == 1 || error("$path must declare one test tier")
    m = match(r"^const TIER = :(\w+)$", only(lines))
    isnothing(m) && error("Invalid tier declaration in $path")
    tier = Symbol(m[1])
    haskey(LIMITS, tier) || error("Unknown tier $tier in $path")
    return tier
end

"""Return names, paths and tiers in alphabetical file order for the runner and badges."""
function test_files(dir)
    return [(name = splitext(basename(path))[1][6:end], path = path, tier = file_tier(path))
            for path in sort(glob("test_*.jl", dir))]
end

"""Select all files, fast tests, one tier, or a named test file."""
function suite_files(files, suite)
    suite == "all" && return files
    suite == "fast" && return filter(f -> f.tier in (:unit, :smoke), files)
    suite in ("0", "none") && return filter(f -> f.name == "setup", files)
    if haskey(LIMITS, Symbol(suite))
        return filter(f -> f.tier == Symbol(suite), files)
    end
    any(f -> f.name == suite, files) || error("Unknown test suite '$suite'")
    # The input checks exercise every solver. Count their first calls in the timed smoke tests.
    names = suite == "model_inputs" ? ("setup", "smoke", suite) : ("setup", suite)
    return filter(f -> f.name in names, files)
end

"""Order selected files for execution. Named tests always keep their prerequisites."""
function select_tests(files, suite)
    selected = suite_files(files, suite)
    isempty(selected) && error("No tests selected for $suite")
    if suite == "unit"
        # Put model_inputs between response and rheology to reuse compiled methods in either order.
        ordered = sort(selected; by = f -> (f.name != "setup", f.name == "model_inputs" ? "rheology" : f.name))
    else
        ordered = sort(selected; by = f -> (f.name != "setup", f.tier != :smoke))
    end
    complete = suite in ("fast", "all") || haskey(LIMITS, Symbol(suite))
    get(ENV, "REVERSE_TESTS", "") == "true" && complete && reverse!(ordered)
    return ordered
end
