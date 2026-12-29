using Test
const TIER = :unit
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
        @test first.(violations(bad)) == [rule]
    end
    @test isempty(violations(good))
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

    for tier in ("unit", "smoke", "integration", "slow")
        @test isempty(violations(replace(sample(pair; tier="const TIER = :$tier"), "\n" => "\r\n")))
    end
    for wrapper in ("warn", "nowarn", "deprecated", "logs")
        @test isempty(violations(sample("@test_$wrapper f()\n@test y ≈ 2")))
    end
    @test violations("const TIER = :unit\n$pair") == [("name", 1)]
    @test violations(sample("@test_nowarn begin\n@test x == 0.1\n@test y ≈ 2\nend")) ==
          [("float_eq_literal", 4)]
    @test violations(sample("@test_logs (:warn,) @test a || b\n@test y ≈ 2")) == [("or", 3)]
    @test violations(sample("@testset begin\n@testset \"child\" begin\n$pair\nend\nend")) ==
          [("name", 3)]
    @test_throws ArgumentError violations(sample("@test()\n$pair"))
    @test isempty(violations(sample("open(f) do io\n$pair\nend")))
    for def in ("function h(x)\n@test a || b\nend", "h(x) = @test a || b",
                "h(x::T) where T = @test a || b", "h = x -> @test a || b")
        @test sort(first.(violations(sample("$def\n@test y ≈ 2")))) == ["or", "single_assert"]
    end
    @test violations("function h()\n@testset begin\n$pair\nend\nend\n" * good) == [("name", 2)]
    for expr in ("x < 0", "x >= 0", "x ≤ 0", "0 < x", "x == nothing", "nothing != y",
                 "x > 0 && y > 0", "Base.isempty(x)", "isfinite(y)", "haskey(d,k)",
                 "isdefined(Obliqua, func)", "eltype(converted[1]) == solid1d_mush.prec",
                 "Float64 === Base.eltype(xs)", "all(x .> 0)", "begin\n x ≥ 0\nend")
        @test violations(sample("@test $expr\n@test x > 0")) == [("weak_only", 2)]
    end
    for expr in ("0.1 == x < y", "x == [1.5, 2]", "x == (0, 0.2)", "x == 1 + 0.5im",
                 "x === - 0.1", "isequal(x, 0.2)", "all((==).(x, 0.1))", "x .=== 0.1")
        @test violations(sample("@test $expr\n$pair")) == [("float_eq_literal", 3)]
    end
    @test isempty(violations(sample("@test f(0.5) == 1\n@test a == [0.0]")))
    @test violations(sample("@test all(x .|| y)\n$pair")) == [("or", 3)]
    @test isempty(violations(sample("@test !isapprox(x,y; rtol=0.5)\n@test f(x; rtol=0.1) == 1")))
    @test isempty(violations(sample("@test x ≉ y rtol=0.5\n$pair")))
    @test violations(sample("analytic_rtol = 1e-1\n$pair")) == [("rtol", 3)]
    @test violations(sample("@test isapprox(x,y;\nrtol=0.1)\n$pair")) == [("rtol", 4)]
    @test isempty(violations(sample("@test isapprox(x,y;\nrtol=0.1) # rtol: coarse mesh\n$pair")))
    @test isempty(violations(sample("@test isapprox(x,y;\n# rtol: grid\nrtol=0.1)\n$pair")))
    @test violations(sample("#= grid =# @test x ≈ y rtol=0.2 # rtol: grid\n@test z ≈ y rtol=0.2")) ==
          [("rtol", 4)]

    @test violations(good * "const TIER::Symbol = :slow\n") == [("tier", 1)]
    @test violations(sample("@test x .≈ y rtol=0.1\n$pair")) == [("rtol", 3)]
    @test violations(sample("@test all(isapprox.(x,y; rtol=0.1))\n$pair")) == [("rtol", 3)]
    @test violations(sample("@test Base.isapprox(x,y; rtol=0.1)\n$pair")) == [("rtol", 3)]
    @test violations(sample("@test @inbounds x[1] == 0.1\n$pair")) == [("float_eq_literal", 3)]

    for expr in ("all(isfinite, xs)", "any(isinf, xs)", "all(isfinite.(xs))",
                 "any(isfinite(v) for v in xs)", "all(>(0), xs)", "all(v -> v > 0, xs)",
                 "all(x .!= nothing)", "all(.!(x .> 0))", "any(x .> 0)", "x !== missing",
                 "!ismissing(x)", "!isnan(x)", "typeof(x) == Float64", "0 < x < Inf")
        @test violations(sample("@test $expr\n@test y > 0")) == [("weak_only", 2)]
    end
    for expr in ("x > 5", "x > 0 && y ≈ 2", "all(>(2), xs)", "all(isapprox, xs)",
                 "x > false", "0 < x < 5", "all(v -> v ≈ 1, xs)")
        @test isempty(violations(sample("@test $expr\n@test y > 0")))
    end
    for expr in ("x == fill(0.5, 3)", "x == Float64[1.2, 2]", "x == ComplexF64[0.5im]",
                 "x == [1 0.1]", "x == [1; 0.1]", "x == [1 2; 3 0.1]", "x == [1.0;; 2]",
                 "x == Float64[1.0 2]", "x == Float64[1.0; 2]", "x == (a=1.5, b=2)",
                 "x == 0.1 .* y", "x ≡ 0.5")
        @test violations(sample("@test $expr\n$pair")) == [("float_eq_literal", 3)]
    end
    @test isempty(violations(sample("@test x == fill(y, 3)\n@test x == y[1.0]")))
    for setting in ("local rtol = 1", "global rtol = 0.1", "rtol::Float64 = 0.1",
                    "a = rtol = 0.1", "rtol = a = 0.1", "atol, rtol = 0.0, 0.1",
                    "h(x; rtol=0.1)::Int = x", "h(x::U; rtol=0.1) where U = x",
                    "function h(x::U; rtol::Float64=0.1)::U where U\nx\nend",
                    "h = (x; rtol=0.1) -> x", "h = (x, rtol=0.1) -> x",
                    "function h(x; rtol=0.1)\n@test x ≈ 2 rtol=rtol\nend")
        @test violations(sample("$setting\n$pair")) == [("rtol", 3)]
    end
    for setting in ("const analytic_rtol = 0.1", "rtol = 0.1")
        @test violations("$setting\n" * good) == [("rtol", 1)]
    end
    @test violations(sample("@test isapprox(x,y) rtol=1\n$pair")) == [("rtol", 3)]
    @test violations(sample("@test !!isapprox(x,y;rtol=0.2)\n$pair")) == [("rtol", 3)]
    @test violations(sample("@test isapprox(begin\nmy_rtol = 0.5\nf(my_rtol)\nend,y)\n$pair")) ==
          [("rtol", 4)]
    for body in ("use_rtol = true", "@test all(.!isapprox.(x,y;rtol=0.5))",
                 "@test isapprox(f(x;rtol=0.5), y)", "@test isapprox((rtol=0.5,), y)",
                 "@test isapprox == f < (rtol=0.5,)",
                 "# rtol: coarse grid\n# at the surface\n@test x ≈ y rtol=0.2",
                 "@test isapprox(x,y; # rtol: mesh\nrtol=0.2)",
                 "@test isapprox(x,y;\nrtol=0.2,\n) # rtol: mesh")
        @test isempty(violations(sample("$body\n$pair")))
    end
    @test violations(sample("@test isapprox == f == (rtol=0.5,)\n$pair")) ==
          [("float_eq_literal", 3)]
    @test isempty(violations(sample("@test (skip = true)\n@test x ≈ 1")))
    @test isempty(violations(sample("@test_nowarn (broken = true)\n@test x ≈ 1")))
    @test isempty(violations(sample("@test x ≈ 1 skip=cond\n@test y ≈ 2")))
    @test violations(sample("@test (@test x == 0.1)\n$pair")) == [("float_eq_literal", 3)]
    @test violations(sample("h() = @testset \"nested\" begin\n$pair\nend")) ==
          [("no_assertions", 2)]
    @test violations(sample("# rtol: coarse grid\n\n@test x ≈ y rtol=0.2\n$pair")) ==
          [("rtol", 5)]

    for declaration in ("x = 1; const TIER = :slow", "const global TIER = :slow",
                        "begin\nconst TIER::Symbol = :slow\nend")
        @test violations("$declaration\n" * good) == [("tier", 1)]
    end
    @test violations(sample("macro h()\n$pair\nend")) == [("no_assertions", 2)]
    @test isempty(violations(sample("@test x.enabled\n@test y ≈ 2")))
    @test violations(sample("h(x; rtol=0.1) = x\n$pair")) == [("rtol", 3)]
    @test violations(sample("let rtol=0.1\nx\nend\n$pair")) == [("rtol", 3)]
    @test isempty(violations(sample("@test isapprox(x,y;rtol=true)\n$pair")))
    @test isempty(violations(sample("@test .!isapprox.(x,y;rtol=0.5)\n$pair")))

    mktempdir() do dir
        # A failed guard can only change the temporary copy.
        checker = joinpath(dir, "check_test_quality.jl")
        cp(joinpath(@__DIR__, basename(checker)), checker)
        sandbox = Module()
        Base.include(sandbox, checker)
        limits = joinpath(dir, "test_quality_baseline.json")
        original = """{"tier":1}"""
        suite = mkdir(joinpath(dir, "other"))
        write(joinpath(suite, "test_case.jl"), good)
        save(path) = Base.invokelatest(() -> sandbox.main(["--baseline", suite, path]))
        @test_throws ArgumentError save(limits)
        @test !ispath(limits)
        write(limits, original)
        alias = joinpath(dir, "alias.json")
        symlink(limits, alias)
        for path in (limits, alias)
            @test_throws ArgumentError save(path)
            @test read(limits, String) == original
        end
    end

    mktempdir() do dir
        baseline = joinpath(dir, "counts.json")
        file = joinpath(dir, "test_case.jl")
        runcheck(mode="--check") = main([mode, dir, baseline])
        @test_throws ArgumentError runcheck("--baseline")
        write(file, sample("@test x == 1"))
        @test_throws ArgumentError main(["--check", dir])
        @test runcheck("--baseline") == 0
        @test runcheck() == 0
        write(file, good)
        @test runcheck() == 0
        write(file, sample("@test x == 0.1\n@test y == 1"))
        @test runcheck() == 1
        write(joinpath(dir, "helper.jl"), "@testset begin")
        write(joinpath(dir, "test_more.jl"), sample("@test x == 0.5"))
        @test runcheck() == 1
        @test runcheck("--baseline") == 1
        @test JSON.parsefile(baseline) == Dict("single_assert" => 1)
        write(file, good)
        @test runcheck() == 1
        write(baseline, """{"float_eq_literal":1,"single_assert":1}""")
        @test runcheck() == 0
        write(file, sample("@test y == 0.2\n@test x == 1"))
        @test runcheck() == 1
        write(file, good)
        write(joinpath(dir, "test_more.jl"), good)
        @test runcheck("--baseline") == 0
        @test isempty(JSON.parsefile(baseline))
        for invalid in ("[]", "null", """{"name":true}""", """{"tier":-1}""",
                        """{"tier":1.5}""", """{"typo":1}""")
            write(baseline, invalid)
            @test_throws ArgumentError runcheck()
        end
        write(joinpath(dir, "test_data.txt"), "@testset begin")
        nested = joinpath(mkdir(joinpath(dir, "nested")), "test_child.jl")
        write(nested, sample("@test x == 1"))
        write(baseline, "{}")
        @test runcheck() == 1
        write(nested, good)
        @test runcheck() == 0

        driver = "@test x == 0.1 || y > 0\nrtol = 0.1"
        @test violations(driver; filename="runtests.jl") == [("rtol", 2)]
        runner = joinpath(dir, "runtests.jl")
        write(runner, "rtol = 1e-3")
        @test runcheck() == 0
        write(runner, "rtol = 0.1")
        @test runcheck() == 1
        write(runner, "rtol = 0.1 # rtol: coarse mesh")
        @test runcheck() == 0

        write(file, "@testset begin")
        @test_throws JuliaSyntax.ParseError runcheck("--baseline")
        @test_throws ArgumentError runcheck("--unknown")
    end
end
