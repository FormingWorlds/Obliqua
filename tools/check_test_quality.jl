using JuliaSyntax, JSON
using JuliaSyntax: children, source_line

const TIERS = (:unit, :smoke, :integration, :slow)
const CHECKS = (Symbol("@test"), Symbol("@test_throws"), Symbol("@test_logs"),
                Symbol("@test_warn"), Symbol("@test_nowarn"), Symbol("@test_deprecated"))
const RULES = ("tier", "name", "no_assertions", "single_assert", "weak_only",
               "float_eq_literal", "or", "rtol")

"""Require a single top-level declaration on a line such as `const TIER = :unit`."""
function valid_tier(tree, lines)
    written = filter(contains(r"^\s*const\s+TIER\b"), lines)
    declarations = [Expr(n) for n in children(tree) if kind(n) == K"const" &&
                    kind(n[1]) == K"=" && Expr(n[1][1]) == :TIER]
    return any(t -> declarations == [:(const TIER = $(QuoteNode(t)))] &&
                    written == ["const TIER = :$t"], TIERS)
end

"""Return the last component of a qualified function or macro name."""
unqualified(name) = Meta.isexpr(name, :.) && last(name.args) isa QuoteNode ?
                    last(name.args).value : name

"""Identify assertions that check only presence, type, finiteness or sign."""
function weak(expr)
    expr isa Bool && return true
    expr isa Expr || return false
    expr.head == :&& && return all(weak, expr.args)
    expr.head == :block && return !isempty(expr.args) && weak(last(expr.args))
    expr.head == :call || return false
    op, args... = expr.args
    op = unqualified(op)
    op in (:isa, :isnothing, :isempty, :haskey, :isfinite) && return true
    op in (:!, :all, :any) && length(args) == 1 && return weak(only(args))
    length(args) == 2 || return false
    sign = lstrip(string(op), '.') in ("<", ">", "<=", ">=", "≤", "≥")
    return (sign && any(a -> a isa Real && iszero(a), args)) ||
           (op in (:(===), :(!==), :(==), :(!=)) && :nothing in args)
end

"""Find nonzero float literals in scalar, complex and array values."""
function has_float(value)
    value isa AbstractFloat && return !iszero(value)
    value isa Expr || return false
    if value.head in (:vect, :tuple, :hcat, :vcat, :row) ||
       (value.head == :call && first(value.args) in (:+, :-, :*, :/))
        return any(has_float, value.args)
    end
    return false
end

"""Check only operands adjacent to an equality in a comparison chain."""
function float_equality(expr)
    args = expr.args
    equality(op) = unqualified(op) in (:(==), :(===), :isequal, Symbol(".=="), Symbol(".==="))
    if expr.head == :comparison
        return any(i -> equality(args[i]) && (has_float(args[i-1]) || has_float(args[i+1])),
                   2:2:length(args)-1)
    end
    return expr.head in (:call, :.) && equality(args[1]) && any(has_float, args[2:end])
end

"""Find lines covered by an inline or immediately preceding tolerance comment."""
function reason_lines(source)
    file = SourceFile(source)
    reasons = Set{Int}()
    for token in tokenize(source)
        kind(token) == K"Comment" || continue
        occursin(r"^#\s*rtol:\s*\S", untokenize(token, source)) || continue
        start = first(token.range)
        line = source_line(file, start)
        prev = findprev('\n', source, start)
        prefix = SubString(source, isnothing(prev) ? 1 : prev+1, prevind(source, start))
        push!(reasons, isempty(strip(prefix)) ? line+1 : line)
    end
    return reasons
end

"""Report unexplained literal tolerances on comparisons and named settings."""
function tolerance!(issues, node, reasons, assertion=0)
    name, value = Expr(node).args
    name isa Symbol && occursin(r"(^|_)rtol$", String(name)) || return
    line = source_line(node)
    if value isa Real && value > 0.01 && !(line in reasons || assertion in reasons)
        push!(issues, ("rtol", line))
    end
end

"""Inspect assertions, including nested comparisons but excluding solver keywords."""
function inspect!(issues, node, reasons, line, negative=false, comparison=false)
    k = kind(node)
    k == K"quote" && return
    k == K"macrocall" && unqualified(Expr(node[1])) in CHECKS && return
    if k in (K"call", K"dotcall", K"comparison")
        expr = Expr(node)
        float_equality(expr) && push!(issues, ("float_eq_literal", source_line(node)))
        op = unqualified(first(expr.args))
        negative = xor(negative, op in (:!, :≉))
        comparison = op in (:isapprox, :≈, :≉)
    elseif k == K"||"
        push!(issues, ("or", source_line(node)))
    elseif k == K"=" && comparison && !negative
        tolerance!(issues, node, reasons, line)
    end
    for arg in something(children(node), ())
        inspect!(issues, arg, reasons, line, negative, comparison)
    end
end

"""Inspect a macro and count active assertions in the enclosing set."""
function assertion!(issues, node, name, reasons, checks)
    args = children(node)[2:end]
    isempty(args) && throw(ArgumentError("Empty $name at line $(source_line(node))"))
    disabled = any(args) do arg
        kind(arg) == K"=" && Expr(arg[1]) in (:skip, :broken) && Expr(arg[2]) === true
    end
    disabled && return
    test = name == Symbol("@test")
    isnothing(checks) || push!(checks, test && weak(Expr(first(args))))
    if test
        line = source_line(node)
        inspect!(issues, first(args), reasons, line)
        expr = Expr(first(args))
        if Meta.isexpr(expr, :call) && unqualified(first(expr.args)) in (:≈, Symbol(".≈"), :isapprox)
            for arg in args[2:end]
                kind(arg) == K"=" && tolerance!(issues, arg, reasons, line)
            end
        end
    end
    for arg in args
        collect_tests!(issues, arg, reasons, checks)
    end
end

"""Check helper bodies separately and descend into wrapper macros."""
function collect_tests!(issues, node, reasons, checks)
    k = kind(node)
    k == K"quote" && return 0
    k in (K"function", K"->") && (checks = nothing)
    if k == K"macrocall"
        name = unqualified(Expr(node[1]))
        if name == Symbol("@testset")
            check_set!(issues, node, reasons)
            return 1
        elseif name in CHECKS
            assertion!(issues, node, name, reasons, checks)
            return 0
        end
    end
    sets = 0
    for arg in something(children(node), ())
        if k in (K"block", K"toplevel", K"const") && kind(arg) == K"="
            tolerance!(issues, arg, reasons)
        end
        sets += collect_tests!(issues, arg, reasons, checks)
    end
    return isnothing(checks) ? 0 : sets
end

"""Count direct assertions in the source, independently of calls and loop lengths."""
function check_set!(issues, node, reasons)
    at_file_scope = kind(node) == K"toplevel"
    checks = Bool[]
    sets = collect_tests!(issues, at_file_scope ? node : last(children(node)), reasons, checks)
    at_file_scope && isempty(checks) && sets > 0 && return
    line = at_file_scope ? 1 : source_line(node)
    named = !at_file_scope && any(children(node)[2:end-1]) do arg
        kind(arg) == K"string" && !isempty(strip(string(Expr(arg))))
    end
    named || push!(issues, ("name", line))
    isempty(checks) && sets == 0 && push!(issues, ("no_assertions", line))
    length(checks) == 1 && push!(issues, ("single_assert", line))
    !isempty(checks) && all(checks) && push!(issues, ("weak_only", line))
end

"""Return (rule, line) pairs for a Julia source string."""
function violations(source; filename="none")
    source = replace(source, "\r\n" => "\n")
    tree = parseall(SyntaxNode, source; filename)
    issues = Tuple{String,Int}[]
    valid_tier(tree, split(source, '\n')) || push!(issues, ("tier", 1))
    check_set!(issues, tree, reason_lines(source))
    return issues
end

"""Read nonnegative integer limits keyed by rule name."""
function read_limits(path)
    isfile(path) || throw(ArgumentError("Missing $path. Create it with --baseline."))
    limits = JSON.parsefile(path)
    limits isa AbstractDict && all(k in RULES && v isa Int && v >= 0 for (k, v) in limits) ||
        throw(ArgumentError("Expected rule names and nonnegative integer counts in $path"))
    return limits
end

"""
Check Julia test files without executing them.

Run `julia --project=tools tools/check_test_quality.jl --check test`.
Use `--baseline` to create the limits or lower them. An optional final path selects the JSON file.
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
        for (rule, line) in violations(read(file, String); filename=file)
            println("$file:$line $rule")
            counts[rule] = get(counts, rule, 0) + 1
        end
    end
    if mode == "--check" || isfile(path)
        limits = read_limits(path)
        failed = false
        for rule in sort(collect(union(keys(counts), keys(limits))))
            count, limit = get(counts, rule, 0), get(limits, rule, 0)
            status = count > limit ? " above limit" : ""
            println("$rule: $count (limit $limit)$status")
            failed |= count > limit
        end
        failed && return 1
    end
    mode == "--baseline" && write(path, JSON.json(counts) * "\n")
    return 0
end

abspath(PROGRAM_FILE) == (@__FILE__) && exit(main(ARGS))
