#!/usr/bin/env -S julia --startup-file=no
# A/B comparison of two versions of Obliqua on one machine (bench/rules.md, "Comparing versions"):
#   julia --project=. bench/abba.jl --a=REF_OR_DIR --b=REF_OR_DIR [--rounds=3] [--noise=0.05] [--dir=DIR]
#                                   [suite ...] [--quick]
# A and B are git refs of this repository (checked out once into bench/nogit_trees/<sha>) or directories that hold an
# Obliqua project ("." for the working tree). Every round runs A B B A, each a fresh Julia process with the project of
# that version and the benchmark files of this checkout. The results go to DIR (default
# bench/results/abba_<date>) and the comparison is printed (bench/report.jl).

include(joinpath(@__DIR__, "report.jl"))
using Dates

const BENCH = @__DIR__
const REPO = normpath(joinpath(BENCH, ".."))
const JULIA = joinpath(Sys.BINDIR, Base.julia_exename())

# value of --name=value, or the default
opt(name, default) = (i = findfirst(x -> startswith(x, "--$name="), ARGS); i === nothing ? default :
                      split(ARGS[i], "=", limit = 2)[2])

"""Project directory of version `v`: a directory as given, or a detached worktree of git ref `v`, instantiated."""
function project_of(v)
    isdir(v) && return abspath(v)
    # one worktree per commit, kept for later comparisons
    ref = "$(v)^{commit}"
    sha = strip(read(`git -C $REPO rev-parse --verify $ref`, String))
    dir = joinpath(BENCH, "nogit_trees", sha[1:10])
    if !isdir(dir)
        mkpath(dirname(dir))
        run(`git -C $REPO worktree add --detach $dir $sha`)
    end
    # install and precompile now, so that no timed run does
    run(`$JULIA --project=$dir --startup-file=no -e "using Pkg; Pkg.instantiate(); using Obliqua"`)
    return dir
end

a, b = opt("a", nothing), opt("b", nothing)
(a === nothing || b === nothing) && error("give both --a and --b")
rounds = parse(Int, opt("rounds", "3"))
noise = parse(Float64, opt("noise", "0.05"))
dir = abspath(opt("dir", joinpath(BENCH, "results", "abba_" * Dates.format(now(), "yyyymmdd_HHMMSS"))))
# suite names and --quick go on to runbench.jl
pass = filter(x -> !startswith(x, "--") || x == "--quick", ARGS)
mkpath(dir)
pa, pb = project_of(a), project_of(b)
# what was compared, read back by report.jl
open(io -> JSON.print(io, Dict("a" => a, "b" => b, "project_a" => pa, "project_b" => pb, "rounds" => rounds,
                               "args" => pass), 1), joinpath(dir, "abba.json"), "w")

# one thread everywhere, in both versions
env = merge(ENV, Dict("JULIA_NUM_THREADS" => "1", "OPENBLAS_NUM_THREADS" => "1", "OMP_NUM_THREADS" => "1"))
for i in 1:rounds
    # A B B A: a slow drift of the machine falls on both alike
    for (v, j) in (("A", 1), ("B", 1), ("B", 2), ("A", 2))
        proj = v == "A" ? pa : pb
        out = joinpath(dir, "r$(i)_$(v)$(j).json")
        println("== round $i: $v ($j)")
        run(setenv(`$JULIA --project=$proj --startup-file=no $(joinpath(BENCH, "runbench.jl")) --out=$out --label=$v $pass`,
                   env))
    end
end

# comparison table, to the file and the terminal
md = abba_markdown(dir; noise = noise)
write(joinpath(dir, "summary.md"), md)
print(md)
