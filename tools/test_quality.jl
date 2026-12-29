using Test
include("check_test_quality.jl")

"""Build a test file without evaluating its contents."""
function sample(body; name="\"response\"", tier="const TIER = :unit")
    "$tier\n@testset $name begin\n$body\nend\n"
end

const pair = "@test x > 0\n@test x ≈ 2"
const good = sample(pair)

@testset "Test quality" begin
    for (rule, bad) in [
        ("tier", sample(pair; tier="# const TIER = :unit")),
        ("tier", sample(pair; tier="const TIER = :quick")),
        ("tier", sample(pair; tier="const TIER = :unit\nconst TIER = :slow")),
        ("name", sample(pair; name="")),
        ("name", sample(pair; name="\"  \"")),
        ("no_assertions", sample("# @test x\n\"@test y\"")),
        ("single_assert", sample("@test x ≈ 2")),
        ("weak_only", sample("@test x !== nothing\n@test length(x) > 0")),
        ("weak_only", sample("@test x isa Real\n@test x > 0")),
        ("float_eq_literal", sample("@test x == 0.1\n@test y == 1")),
        ("float_eq_literal", sample("@test -1.2 == x\n@test y == 1")),
        ("float_eq_literal", sample("@test x == 3.0 == z\n@test y == 1")),
        ("float_eq_literal", sample("@test all(x .== 0.5)\n@test y == 1")),
        ("weak_only", sample("Test.@test x > 0\n@test !isnothing(y)")),
        ("weak_only", sample("@test !(x === nothing)\n@test y > 0")),
        ("weak_only", sample("@test true\n@test y > 0")),
        ("single_assert", sample("@test x == 1 skip=true\n@test y == 1")),
        ("single_assert", sample("@test x == 1 broken=true\n@test y == 1")),
        ("rtol", sample("@test x ≈ y rtol=0.1 # rtol:\n@test y == 1")),
        ("or", sample("@test (x == 1 || x == 2) && ok\n@test y == 1")),
        ("rtol", sample("@test x ≈ y rtol=0.01001\n@test z == 1")),
        ("rtol", sample("@test isapprox(x, y; rtol=2e-2) # rtol:\n@test z == 1")),
    ]
        @testset "$rule" begin
            @test first.(violations(bad)) == [rule]
            @test isempty(violations(good))
        end
    end

    @test isempty(violations(sample("@test x == 0.0\n@test y == 3")))
    @test isempty(violations(sample("@test x ≈ y rtol=0.01\n@test z == 1")))
    @test isempty(violations(sample("# rtol: coarse mesh error\n@test x ≈ y rtol=0.02\n$pair")))
    @test isempty(violations(sample("@test_throws ErrorException f()\n@test_logs g()")))
    @test isempty(violations(sample("quote\n@test a || b\nend\n$pair")))
    @test isempty(violations(sample("@testset \"case \$i\" for i in 1:3\n$pair\nend")))
    @test first.(violations(sample("@testset \"child\" begin\n@test x == 1\nend"))) ==
          ["single_assert"]
    @test first.(violations(sample("@test x > 0\n@testset \"child\" begin\n$pair\nend"))) ==
          ["single_assert", "weak_only"]

    @test isempty(violations(sample("@test x ≈ y rtol=0.02 # rtol: grid spacing\n$pair")))
    @test isempty(violations(sample("@test_throws ErrorException (x || y)\n$pair")))
    @test isempty(violations("function helper()\n$pair\nend\n" * good))
    @test isempty(violations(sample("@test 0.1 < x == y\n@test x == 0.0")))
    @test first.(violations(sample("@test x ≈ y rtol=0.02\n$pair"))) == ["rtol"]

    mktempdir() do dir
        baseline = joinpath(dir, "counts.json")
        file = joinpath(dir, "test_case.jl")
        runcheck(mode="--check") = main([mode, dir, baseline])
        @test_throws ArgumentError runcheck("--baseline")
        write(file, sample("@test x == 1"))
        @test runcheck("--baseline") == 0
        @test runcheck() == 0
        write(file, good)
        @test runcheck() == 0
        write(file, sample("@test x == 0.1\n@test y == 1"))
        @test runcheck() == 1
        write(file, "@testset begin")
        @test_throws JuliaSyntax.ParseError runcheck("--baseline")
        @test_throws ArgumentError runcheck("--unknown")
    end
end
