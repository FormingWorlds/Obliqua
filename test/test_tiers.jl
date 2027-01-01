const TIER = :unit

using Test, Obliqua
include("tiers.jl")
include("counts.jl")

@testset "Selection by tier and file name" begin
    files = [(name = name, tier = tier) for (name, tier) in
             zip(("setup", "small", "column", "reference"), keys(LIMITS))]
    @test suite_files(files, "fast") == files[1:2]
    @test suite_files(files, "all") == files
    @test suite_files(files, "column") == files[[1, 3]]
    @test suite_files(files, "none") == suite_files(files, "0") == files[1:1]
    @test_throws ErrorException suite_files(files, "typo")
    @test_throws ErrorException select_tests(files[1:2], "slow")
    @test vcat([suite_files(files, string(t)) for t in keys(LIMITS)]...) == files
end

@testset "Each file declares one known tier" begin
    mktempdir() do dir
        path = joinpath(dir, "case.jl")
        line = "const TIER = :smoke\n"
        write(path, line * "error(\"unselected\")")
        @test file_tier(path) == :smoke
        for bad in ("", line^2, "const TIER = :other", "const TIER = 1")
            write(path, bad)
            @test_throws ErrorException file_tier(path)
        end
    end
end

@testset "Test order from an alphabetical inventory" begin
    files = test_files(TEST_DIR)
    names(suite) = [f.name for f in select_tests(files, suite)]
    @test issorted([f.name for f in files])
    withenv("REVERSE_TESTS" => "false") do
        @test names("model_inputs") == ["setup", "smoke", "model_inputs"]
        @test names("common") == ["setup", "common"]
        @test names("fast")[1:2] == ["setup", "smoke"]
        unit = names("unit")
        @test first(unit) == "setup"
        @test findfirst(==("response"), unit) < findfirst(==("model_inputs"), unit) < findfirst(==("rheology"), unit)
        suites = ("unit", "fast", "all", "integration", "slow", "smoke")
        forward = Dict(suite => names(suite) for suite in suites)
        withenv("REVERSE_TESTS" => "true") do
            @test names("model_inputs") == ["setup", "smoke", "model_inputs"]
            for suite in suites
                @test names(suite) == reverse(forward[suite])
            end
        end
    end
end

include(joinpath(ROOT_DIR, "docs", "results_page.jl"))

@testset "Solver cards for the fluid column" begin
    switch = "run_tides: zero-frequency switch stays local"
    whole = "run_tides: whole column and new profiles"
    melt = "run_tides: melt below porosity_thresh keeps its fraction (Gassmann layers)"
    cases = [Dict("name" => name, "pass" => 1, "fail" => 0) for name in (whole, melt, switch)]
    column = Dict("pass" => 2, "fail" => 1, "children" => [Dict("children" => cases)])
    files = Dict("fluid_column" => column)
    for failed in cases
        for row in cases
            row["fail"] = Int(row === failed)
            row["pass"] = 1 - row["fail"]
        end
        for (name, _, specs, _) in SOLVERS
            found = find_tests(files, filter(t -> startswith(t, "fluid_column:"), specs))
            expected = if name in ("fluid0d, fluid1d", "solid1d-equil-relax")
                [whole, melt, switch]
            elseif name == "solid1d-mush-relax"
                [whole]
            elseif name == "fluid1d-relax"
                [whole, melt]
            elseif name == "solid1d-relax"
                [whole, switch]
            elseif name == "solid1d-mush"
                [melt]
            else
                String[]
            end
            @test [row["name"] for row in found] == expected
            @test sum(row -> row["fail"], found; init = 0) == Int(failed["name"] in expected)
        end
    end
end

@testset "Smoke failures and files outside the selected tier" begin
    models = sort(collect(keys(Obliqua.MODEL_INPUTS)))
    cases = [Dict("name" => "Tidal response of $model", "children" => [], "pass" => 1, "fail" => 0)
             for model in models]
    files = Dict("smoke" => Dict("children" => cases))
    data = (; files, records = [], rows = [], diffs = [])
    for (model, failed) in zip(models, cases)
        failed["fail"] = 1
        failed["pass"] = 0
        red = String[]
        for solver in SOLVERS
            html = sprint(io -> card(io, solver, data; chart = false))
            occursin("ob-mark bad", html) && push!(red, first(solver))
        end
        @test red == [model in ("fluid0d", "fluid1d") ? "fluid0d, fluid1d" : model]
        failed["fail"] = 0
        failed["pass"] = 1
    end
    solver = only(filter(s -> first(s) == "solid1d-equil-relax", SOLVERS))
    partial = sprint(io -> card(io, solver, data; chart = false))
    @test occursin("ob-mark none", first(split(partial, "</summary>")))
    @test count("fluid_column (not run)", partial) == 1
    @test !occursin("smoke:", partial)
    @test occursin("Tidal response of solid1d-equil-relax", partial)
    html = sprint(io -> card(io, only(RUN_TIDES), data; chart = false))
    @test occursin("obliqua (not run)", html)
    @test !occursin("ob-mark bad", html)
    @test !occursin("ob-mark ok", html)
end

@testset "Test inventory and module isolation" begin
    mktempdir() do dir
        for name in ("left", "right")
            write(joinpath(dir, "test_$name.jl"), "const TIER = :unit\n", """
                using Test
                @testset "Scope" begin
                    @test !isdefined(@__MODULE__, :local_value)
                    global local_value = 7
                    @test local_value == 7
                end
                """)
        end
        write(joinpath(dir, "helper.jl"), "error(\"not a test\")")
        files = test_files(dir)
        log = joinpath(dir, "console.txt")
        results = Main.RecordedSet[]
        @testset "Independent module scopes" begin
            open(log, "w") do io
                redirect_stdout(io) do
                    for file in files
                        push!(results, Main.run_recorded(file.name, file.path))
                    end
                end
            end
            @test [f.name for f in files] == ["left", "right"]
            @test isempty(read(log, String))
        end
        @testset "Recorded files and counts" begin
            path = joinpath(dir, "results.json")
            Main.save_tests(path, results, files)
            rows = JSON.parsefile(path)["files"]
            @test [r["tier"] for r in rows] == ["unit", "unit"]
            @test [only(r["children"])["pass"] for r in rows] == [2, 2]
            @test pass_counts(rows, Dict(f.name => f.tier for f in files))[:total] == 4
        end
    end
end

@testset "Time per file and total time for the fast suite" begin
    files = [(name = "case$i", path = "case$i.jl", tier = :unit) for i in 1:14]
    results = [Main.RecordedSet(f.name) for f in files]
    for result in results
        result.pass = 1
        result.seconds = 30
    end
    results[end].seconds = 10                              # 400 s in all
    @test Main.check_limits("unit", files, results) === nothing
    @test_throws ErrorException Main.check_limits("fast", files, results)
    results[end].seconds = 9
    @test Main.check_limits("fast", files, results) === nothing
    results[1].seconds = 31
    @test_throws ErrorException Main.check_limits("unit", files, results)
    smoke = [(name = "smoke", path = "test_smoke.jl", tier = :smoke)]
    results[1].seconds = 120
    @test Main.check_limits("smoke", smoke, results[1:1]) === nothing
    results[1].seconds = 121
    @test_throws ErrorException Main.check_limits("smoke", smoke, results[1:1])
    results[1].seconds = 1
    results[1].pass = 0
    @test_throws ErrorException Main.check_limits("unit", files, results)
end
