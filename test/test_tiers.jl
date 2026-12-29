const TIER = :unit

using Test
include("tiers.jl")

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
