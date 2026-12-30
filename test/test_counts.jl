const TIER = :unit

using Test
include("tiers.jl")
include("counts.jl")

@testset "Only complete results count towards the badges" begin
    file = Dict("name" => "example", "tier" => "unit", "pass" => 3, "fail" => 0,
                "children" => [Dict("pass" => 2)])
    expected = Dict("example" => :unit)
    counts = pass_counts([file], expected)
    @test counts[:unit] == counts[:total] == 3
    @test counts[:slow] == 0
    @test_throws ErrorException pass_counts([], expected)
    @test_throws ErrorException pass_counts([file, file], expected)
    for change in ("tier" => "slow", "fail" => 1, "pass" => 0)
        @test_throws ErrorException pass_counts([merge(file, Dict(change))], expected)
    end
    mktempdir() do dir
        write_badges(dir, counts)
        @test JSON.parsefile(joinpath(dir, "tests-total.json"))["message"] == "3"
        @test JSON.parsefile(joinpath(dir, "tests-slow.json"))["message"] == "0"
    end
end

@testset "Full suite coverage floor" begin
    @test next_floor(8, 9, 88) ≈ 88.88 rtol = 0 atol = 0
    @test next_floor(9, 10, 90) == 90
    @test next_floor(10, 10, 88) == 90
    @test next_floor(10, 10, 92) == 92
    @test_throws ErrorException next_floor(8799, 10000, 88)
    @test_throws ErrorException next_floor(0, 0, 88)
    mktempdir() do dir
        path = joinpath(dir, "floor.toml")
        write(path, "fail_under = 88.5")
        @test coverage_floor(path) ≈ 88.5 rtol = 0 atol = 0
        for bad in ("true", "nan", "inf", "-1", "101", "\"88\"")
            write(path, "fail_under = $bad")
            @test_throws ErrorException coverage_floor(path)
        end
    end
end

@testset "Pull requests cannot lower the coverage floor" begin
    mktempdir() do dir
        base = joinpath(dir, "base-floor.toml")
        @test check_base_floor(88, base) === nothing
        write(base, "fail_under = 89")
        @test_throws ErrorException check_base_floor(88, base)
        @test check_base_floor(89, base) === nothing
        @test check_base_floor(90, base) === nothing
    end
end
