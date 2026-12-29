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
function weak(expr)
    expr isa Bool && return true
    Meta.isexpr(expr, :call) || return false
    op, args... = expr.args
    op in (:isa, :isnothing, :isempty) && return true
    op == :! && length(args) == 1 && return weak(only(args))
    length(args) == 2 || return false
    return (op == :> && args[2] == 0) || (op == :< && args[1] == 0) ||
           (op in (:(===), :(!==), :(==), :(!=)) && :nothing in args)
end

"""Match each equality with its two neighbours in a chained comparison."""
function float_equality(expr)
    args = expr.args
    literal(x) = x isa AbstractFloat && !iszero(x)
    equality(op) = op in (:(==), Symbol(".=="))
    if expr.head == :comparison
        return any(i -> equality(args[i]) && (literal(args[i-1]) || literal(args[i+1])),
                   2:2:length(args)-1)
    end
    return expr.head == :call && equality(args[1]) && any(literal, args)
end

"""Inspect literal comparisons and tolerance keywords, including nested calls."""
function inspect!(issues, expr, line, reasons)
    expr isa Expr && expr.head != :quote || return
    args = expr.args
    if float_equality(expr)
        push!(issues, ("float_eq_literal", line))
    elseif expr.head == :||
        push!(issues, ("or", line))
    elseif expr.head in (:kw, :(=)) && args[1] == :rtol && args[2] isa Real &&
           args[2] > 0.01 && !(line in reasons)
        push!(issues, ("rtol", line))
    end
    for arg in args
        inspect!(issues, arg, line, reasons)
    end
end

"""Return the unqualified name of a test macro."""
function macro_name(node)
    name = node.args[1]
    return Meta.isexpr(name, :.) && last(name.args) isa QuoteNode ? last(name.args).value : name
end

"""Collect direct assertions and child sets without counting quoted examples."""
function collect_tests!(checks, sets, node)
    node isa Expr && node.head != :quote || return
    node.head == :function && return
    if node.head == :macrocall
        name = macro_name(node)
        if name == Symbol("@testset")
            push!(sets, node)
            return
        elseif name in CHECKS
            disabled = any(node.args[3:end]) do arg
                Meta.isexpr(arg, :(=)) && arg.args[1] in (:skip, :broken) && arg.args[2] === true
            end
            disabled || push!(checks, node)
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
        if !isempty(checks) && all(c -> macro_name(c) == Symbol("@test") && weak(c.args[3]), checks)
            push!(issues, ("weak_only", line))
        end
    end
    for check in checks
        macro_name(check) == Symbol("@test") && inspect!(issues, check, check.args[2].line, reasons)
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
        occursin(r"^#\s*rtol:\s*\S", untokenize(token, source)) || continue
        push!(reasons, startswith(lstrip(lines[line]), "#") ? line + 1 : line)
    end
    check_set!(issues, tree, reasons)
    return issues
end

"""
Check Julia test files without executing them.

Run `julia --project=tools tools/check_test_quality.jl --check test`.
Use `--baseline` to record lower counts. An optional final path selects the JSON file.
A test set needs a name and two assertions of its own unless it only groups other
sets. For a literal rtol above 1%, put `# rtol: reason` on the assertion line or just above it.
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
