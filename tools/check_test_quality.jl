using JuliaSyntax, JSON

const TIERS = (:unit, :smoke, :integration, :slow)
const CHECKS = (Symbol("@test"), Symbol("@test_throws"), Symbol("@test_logs"),
                Symbol("@test_warn"), Symbol("@test_nowarn"), Symbol("@test_deprecated"))

"""Require one top-level tier declaration in the form read by the test runner."""
function valid_tier(tree, lines)
    declarations = filter(tree.args) do node
        Meta.isexpr(node, :const) && Meta.isexpr(node.args[1], :(=)) &&
            node.args[1].args[1] == :TIER
    end
    length(declarations) == 1 || return false
    tier = only(declarations).args[1].args[2]
    tier isa QuoteNode && tier.value in TIERS || return false
    return filter(l -> occursin(r"^\s*const\s+TIER\b", l), lines) == ["const TIER = :$(tier.value)"]
end

"""Identify checks of presence, type or positivity alone."""
function weak(check)
    check.args[1] == Symbol("@test") || return false
    expr = check.args[3]
    Meta.isexpr(expr, :call) || return false
    op, args... = expr.args
    op in (:isa, :isnothing, :isempty) && return true
    op == :! && return Meta.isexpr(first(args), :call) && first(args).args[1] in (:isempty, :isnothing)
    length(args) == 2 || return false
    return (op == :> && args[2] == 0) || (op == :< && args[1] == 0) ||
           (op in (:(===), :(!==), :(==), :(!=)) && :nothing in args)
end

"""Inspect literal comparisons and tolerance keywords, including nested calls."""
function inspect!(issues, expr, line, reasons)
    expr isa Expr && expr.head != :quote || return
    args = expr.args
    if expr.head == :call && args[1] == :(==) && any(x -> x isa AbstractFloat && !iszero(x), args)
        push!(issues, ("float_eq_literal", line))
    elseif expr.head == :||
        push!(issues, ("or", line))
    elseif expr.head in (:kw, :(=)) && args[1] == :rtol && args[2] isa Real &&
           args[2] > 0.01 && !(line - 1 in reasons)
        push!(issues, ("rtol", line))
    end
    for arg in args
        inspect!(issues, arg, line, reasons)
    end
end

"""Collect direct assertions and child sets without counting quoted examples."""
function collect_tests!(checks, sets, node)
    node isa Expr && node.head != :quote || return
    if node.head == :macrocall
        name = node.args[1]
        Meta.isexpr(name, :.) && (name = name.args[end].value)
        if name == Symbol("@testset")
            push!(sets, node)
            return
        elseif name in CHECKS
            push!(checks, node)
            return
        end
    end
    for arg in node.args
        collect_tests!(checks, sets, arg)
    end
end

"""Check a test set or the file scope that contains the outer sets."""
function check_set!(issues, node, reasons)
    file = node.head == :toplevel
    line = file ? 1 : node.args[2].line
    checks, sets = Expr[], Expr[]
    collect_tests!(checks, sets, file ? node : last(node.args))
    if !file || !isempty(checks) || isempty(sets)
        named = !file && any(node.args[3:end-1]) do arg
            (arg isa String && !isempty(strip(arg))) || Meta.isexpr(arg, :string)
        end
        named || push!(issues, ("name", line))
        isempty(checks) && isempty(sets) && push!(issues, ("no_assertions", line))
        length(checks) == 1 && push!(issues, ("single_assert", line))
        !isempty(checks) && all(weak, checks) && push!(issues, ("weak_only", line))
    end
    for check in checks
        inspect!(issues, check, check.args[2].line, reasons)
    end
    for child in sets
        check_set!(issues, child, reasons)
    end
end

"""Return (rule, line) pairs for a Julia source string."""
function violations(source)
    tree = parseall(Expr, source)
    issues = Tuple{String,Int}[]
    lines = split(source, '\n')
    valid_tier(tree, lines) || push!(issues, ("tier", 1))
    file = SourceFile(source)
    reasons = Set{Int}()
    for token in tokenize(source)
        kind(token) == K"Comment" || continue
        line = JuliaSyntax.source_line(file, first(token.range))
        occursin(r"^\s*#\s*rtol:\s*\S", lines[line]) && push!(reasons, line)
    end
    check_set!(issues, tree, reasons)
    return issues
end

"""
Check Julia test files without executing them.

Run `julia --project=tools tools/check_test_quality.jl --check test`.
Use `--baseline` to record lower counts. An optional final path selects the JSON file.
A test set needs a name and two assertions of its own unless it only groups other
sets. For a literal rtol above 1%, put `# rtol: reason` just before the assertion.
"""
function main(args)
    length(args) in (2, 3) && args[1] in ("--baseline", "--check") ||
        throw(ArgumentError("Expected --baseline or --check, test directory and optional JSON path"))
    mode, dir = args
    path = get(args, 3, joinpath(@__DIR__, "test_quality_baseline.json"))
    files = [joinpath(root, f) for (root, _, names) in walkdir(dir)
             for f in names if occursin(r"^test_.*\.jl$", f)]
    isempty(files) && throw(ArgumentError("No test_*.jl files in $dir"))
    counts = Dict{String,Int}()
    for file in sort(files)
        for (rule, line) in violations(read(file, String))
            println("$file:$line $rule")
            counts[rule] = get(counts, rule, 0) + 1
        end
    end
    if mode == "--baseline"
        write(path, JSON.json(counts) * "\n")
        return 0
    end
    limits = JSON.parsefile(path)
    failed = false
    for rule in sort(collect(keys(counts)))
        limit = get(limits, rule, 0)
        println("$rule: $(counts[rule]) (limit $limit)")
        failed |= counts[rule] > limit
    end
    return Int(failed)
end

abspath(PROGRAM_FILE) == (@__FILE__) && exit(main(ARGS))
