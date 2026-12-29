const TIER = :unit

using Test
include("tiers.jl")
include("counts.jl")

@testset "Selection by tier and file name" begin
    files = [(name = name, tier = tier) for (name, tier) in
             zip(("setup", "small", "column", "reference"), keys(LIMITS))]
    @test select_tests(files, "fast") == files[1:2]
    @test select_tests(files, "all") == files
    @test select_tests(files, "column") == files[[1, 3]]
    @test select_tests(files, "none") == select_tests(files, "0") == files[1:1]
    @test_throws ErrorException select_tests(files, "typo")
    @test vcat([select_tests(files, string(t)) for t in keys(LIMITS)]...) == files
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

@testset "Solver checks before a named input test" begin
    files = [(name = name, tier = name == "smoke" ? :smoke : :unit)
             for name in ("setup", "smoke", "other", "model_inputs")]
    @test select_tests(files, "model_inputs") == files[[1, 2, 4]]
    @test select_tests(files, "other") == files[[1, 3]]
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
        @test [f.name for f in files] == ["left", "right"]
        results = [Main.run_recorded(f.name, f.path) for f in files]
        path = joinpath(dir, "results.json")
        Main.save_tests(path, results, files)
        rows = JSON.parsefile(path)["files"]
        @test [r["tier"] for r in rows] == ["unit", "unit"]
        @test [only(r["children"])["pass"] for r in rows] == [2, 2]
        @test pass_counts(rows, Dict(f.name => f.tier for f in files))[:total] == 4
    end
end

@testset "Time per file and total time for the fast suite" begin
    files = [(name = "case$i", path = "case$i.jl", tier = :unit) for i in 1:5]
    results = [Main.RecordedSet(f.name) for f in files]
    for result in results
        result.pass = 1
        result.seconds = 30
    end
    @test Main.check_limits("unit", files, results) === nothing
    @test_throws ErrorException Main.check_limits("fast", files, results)
    results[1].seconds = 29
    @test Main.check_limits("fast", files, results) === nothing
    results[1].seconds = 31
    @test_throws ErrorException Main.check_limits("unit", files, results)
    results[1].seconds = 1
    results[1].pass = 0
    @test_throws ErrorException Main.check_limits("unit", files, results)
end
