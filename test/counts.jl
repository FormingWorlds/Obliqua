using JSON, TOML

"""Read the minimum line coverage in percent."""
function coverage_floor(path)
    value = TOML.parsefile(path)["fail_under"]
    value isa Real && !(value isa Bool) && 0 <= value <= 100 || error("Invalid coverage floor in $path")
    return value
end

"""Compare the proposed floor with the base commit when it has a floor."""
function check_base_floor(minimum_pct, base)
    if isfile(base)
        minimum_pct >= coverage_floor(base) || error("The coverage floor cannot decrease")
    end
    return nothing
end

"""Reject a coverage loss below the floor and raise the minimum up to 90 percent."""
function next_floor(covered, lines, minimum_pct)
    0 <= covered <= lines && lines > 0 || error("Invalid line counts")
    pct = 100 * covered / lines
    pct >= minimum_pct || error("Coverage $pct% is below $minimum_pct%")
    return max(minimum_pct, min(90, floor(pct; digits = 2)))
end

"""Count passed assertions once, at the root of each test file."""
function pass_counts(files, expected)
    counts = Dict(t => 0 for t in keys(LIMITS))
    seen = Set{String}()
    for file in files
        name = file["name"]
        tier = Symbol(file["tier"])
        name in seen && error("Duplicate test file $name")
        get(expected, name, nothing) == tier || error("Unexpected test file or tier for $name")
        file["fail"] == 0 && file["pass"] > 0 || error("No successful result for $name")
        counts[tier] += file["pass"]
        push!(seen, name)
    end
    issetequal(seen, keys(expected)) || error("Incomplete test results")
    counts[:total] = sum(values(counts))
    return counts
end

"""Write Shields endpoint files for a complete test run."""
function write_badges(dir, counts)
    mkpath(dir)
    for (tier, count) in counts
        label = tier == :total ? "Tests" : uppercasefirst(string(tier)) * " tests"
        badge = (; schemaVersion = 1, label, message = string(count), color = "blue")
        open(io -> JSON.print(io, badge), joinpath(dir, "tests-$tier.json"), "w")
    end
end
