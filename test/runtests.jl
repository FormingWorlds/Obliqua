#!/usr/bin/env -S julia --color=yes --startup-file=no

# Get Obliqua root directory
ROOT_DIR = abspath(joinpath(dirname(abspath(@__FILE__)),"../"))

# Activate environment
ENV["GKSwstype"] = "100"

# Include libraries
using LoggingExtras
using Obliqua
using Glob
using Test

include("recorder.jl")

@info "Begin Obliqua tests"

# Configure
LOG_LEVEL = Logging.Error
include("tiers.jl")

# Prepare
RES_DIR         = joinpath(ROOT_DIR,"res/")
OUT_DIR         = joinpath(ROOT_DIR,"out/")
TEST_DIR        = joinpath(ROOT_DIR,"test/")

suite = isempty(ARGS) ? "all" : strip(only(ARGS))
files = [(name = splitext(basename(path))[1][6:end], path = path, tier = file_tier(path))
         for path in sort(glob("test_*.jl", TEST_DIR))]
# Let the smoke tests compile each solver before the unit tests vary its inputs.
sort!(files; by = f -> (f.name != "setup", f.tier != :smoke))
selected = select_tests(files, suite)
# Compile the individual components before the input checks exercise all solvers.
suite == "unit" && sort!(selected; by = f -> f.name == "model_inputs")
isempty(selected) && error("No tests selected for $suite")
get(ENV, "REVERSE_TESTS", "") == "true" && reverse!(selected)

# remove old files
rm(OUT_DIR,force=true,recursive=true)
if !isdir(OUT_DIR) && !isfile(OUT_DIR)
    mkdir(OUT_DIR)
end
# remove stale coverage files recursively across repository
for (dir, _, files) in walkdir(ROOT_DIR)
    for f in files
        if endswith(f, ".cov")
            rm(joinpath(dir, f), force=true)
        end
    end
end
for f in glob("coverage.*", ROOT_DIR)
    rm(f, force=true)
end

# Parameters for test suite
rtol = 1e-3
atol = 1e-18  

"""Interfaces list of the configuration: solid | mush at viscosity `sus`, mush | fluid at `lus`."""
visc_interfaces(sus, lus) = [Dict{String,Any}("lower" => "solid", "upper" => "mush", "variable" => "viscosity", "value" => sus),
                             Dict{String,Any}("lower" => "mush", "upper" => "fluid", "variable" => "viscosity", "value" => lus)]

results = RecordedSet[]
for file in selected
    LoggingExtras.global_logger(Logging.SimpleLogger(LOG_LEVEL))
    push!(results, run_recorded(file.name, file.path))
end

haskey(ENV, "TEST_RESULTS") && save_tests(ENV["TEST_RESULTS"], results, selected)
for (file, result) in zip(selected, results)
    limit = LIMITS[file.tier]
    result.seconds <= limit || error("$(file.name) exceeded the $(file.tier) limit of $limit s")
    total(result, :pass) + total(result, :fail) > 0 || error("No checks in $(file.path)")
end

n_failed = sum(s -> total(s, :fail), results)
println(n_failed == 0 ? "All $(sum(s -> total(s, :pass), results)) tests passed" : "$n_failed tests FAILED")
exit(n_failed == 0 ? 0 : 1)

