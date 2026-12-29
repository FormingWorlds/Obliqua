using JuliaSyntax, JSON
using JuliaSyntax: children, source_line

const TIERS = (:unit, :smoke, :integration, :slow)
const CHECKS = (Symbol("@test"), Symbol("@test_throws"), Symbol("@test_logs"),
                Symbol("@test_warn"), Symbol("@test_nowarn"), Symbol("@test_deprecated"))
const RULES = ("tier", "name", "no_assertions", "single_assert", "weak_only",
               "float_eq_literal", "or", "rtol")

"""Collect constant tier declarations, including statements after a semicolon."""
function tier_declarations!(decls, node)
    if kind(node) in (K"toplevel", K"block", K"global")
        for child in children(node)
            tier_declarations!(decls, child)
        end
    elseif kind(node) == K"const"
        binding = node[1]
        kind(binding) == K"global" && (binding = binding[1])
        name = binding[1]
        kind(name) == K"::" && (name = name[1])
        Expr(name) == :TIER && push!(decls, Expr(node))
    end
    return decls
end

"""Require one top-level tier and the exact line that the tier reader accepts."""
function valid_tier(tree, lines)
    written = filter(contains(r"^\s*const\s+TIER\b"), lines)
    declarations = tier_declarations!(Expr[], tree)
    return any(t -> declarations == [:(const TIER = $(QuoteNode(t)))] &&
                    written == ["const TIER = :$t"], TIERS)
end

"""Return the last component of a qualified function or macro name."""
unqualified(name) = Meta.isexpr(name, :.) && last(name.args) isa QuoteNode ?
                    last(name.args).value : name

"""Read a function name without its module or broadcast prefix."""
function operator(name)
    name = unqualified(name)
    return name isa Symbol ? Symbol(lstrip(String(name), '.')) : name
end

const PREDICATES = (:isa, :isnothing, :ismissing, :isempty, :haskey, :isdefined,
                    :isfinite, :isnan, :isinf)
const ORDER = (:<, :>, :<=, :>=, :≤, :≥)

"""Identify assertions that check only presence, type, finiteness or sign."""
function weak(expr)
    expr isa Bool && return true
    expr isa Expr || return false
    args = expr.args
    expr.head == :&& && return all(weak, args)
    expr.head in (:block, :->) && return !isempty(args) && weak(last(args))
    expr.head == :generator && return weak(first(args))
    if expr.head == :comparison
        return all(i -> args[i] in ORDER && any(isbound, (args[i-1], args[i+1])),
                   2:2:length(args)-1)
    end
    expr.head in (:call, :.) || return false
    expr.head == :. && !Meta.isexpr(last(args), :tuple) && return false
    op = operator(first(args))
    op in PREDICATES && return true
    values = expr.head == :. ? last(args).args : args[2:end]
    isempty(values) && return false
    op == :! && return weak(first(values))
    if op in (:all, :any)
        pred = first(values)
        return (length(values) > 1 && unqualified(pred) in PREDICATES) || weak(pred)
    end
    op in ORDER && return any(isbound, values)
    return op in (:(===), :(!==), :(==), :(!=)) && any(values) do v
        v in (:nothing, :missing) ||
            (Meta.isexpr(v, :call) && unqualified(v.args[1]) in (:typeof, :eltype))
    end
end

"""Match zero or infinity as a bound in a sign or finiteness check."""
isbound(x) = x == :Inf || (x isa Real && !(x isa Bool) && iszero(x))

"""Find nonzero float literals in scalar, complex and array values."""
function has_float(value)
    value isa AbstractFloat && return !iszero(value)
    value isa Expr || return false
    args = value.args
    if value.head == :call && operator(first(args)) == :fill
        return length(args) > 1 && has_float(args[2])
    end
    literal = value.head in (:vect, :tuple, :(=), :hcat, :vcat, :row, :ncat, :nrow,
                             :typed_hcat, :typed_vcat, :typed_ncat) ||
              (value.head == :ref && unqualified(first(args)) in
               (:Float16, :Float32, :Float64, :BigFloat, :ComplexF16, :ComplexF32, :ComplexF64)) ||
              (value.head == :call && operator(first(args)) in (:+, :-, :*, :/))
    return literal && any(has_float, args)
end

"""Check only operands adjacent to an equality in a comparison chain."""
function float_equality(expr)
    args = expr.args
    equality(op) = operator(op) in (:(==), :(===), :≡, :isequal)
    if expr.head == :comparison
        return any(i -> equality(args[i]) && (has_float(args[i-1]) || has_float(args[i+1])),
                   2:2:length(args)-1)
    end
    return expr.head in (:call, :.) && equality(args[1]) && any(has_float, args[2:end])
end

"""Accept an inline reason or a comment paragraph directly above the code."""
function reason_lines(source)
    file = SourceFile(source)
    lines = split(source, '\n')
    reasons = Set{Int}()
    for token in tokenize(source)
        kind(token) == K"Comment" || continue
        text = untokenize(token, source)
        occursin(r"^#\s*rtol:\s*\S", text) || continue
        line = source_line(file, first(token.range))
        if lstrip(lines[line]) == text
            line += 1
            while line <= length(lines) && occursin(r"^\s*#(?![=])", lines[line])
                line += 1
            end
        end
        push!(reasons, line)
    end
    return reasons
end

"""Match literal relative tolerances in simple, chained and tuple assignments."""
function loose_rtol(name, value)
    Meta.isexpr(name, :(::)) && return loose_rtol(first(name.args), value)
    if Meta.isexpr(value, :(=))
        return loose_rtol(value.args...) || loose_rtol(name, last(value.args))
    end
    if Meta.isexpr(name, :tuple) && Meta.isexpr(value, :tuple)
        return any(loose_rtol(k, v) for (k, v) in zip(name.args, value.args))
    end
    return name isa Symbol && occursin(r"(^|_)rtol$", String(name)) &&
           value isa Real && !(value isa Bool) && value > 0.01
end

"""Report unexplained literal tolerances on comparisons and named settings."""
function tolerance!(issues, node, reasons, assertion_lines=())
    line = source_line(node)
    if !(line in reasons) && !any(in(reasons), assertion_lines) && loose_rtol(Expr(node).args...)
        push!(issues, ("rtol", line))
    end
end

"""Check only direct keywords of this call or signature."""
function keywords!(issues, node, reasons, assertion_lines=())
    for arg in something(children(node), ())
        if kind(arg) == K"parameters"
            keywords!(issues, arg, reasons, assertion_lines)
        elseif kind(arg) == K"="
            tolerance!(issues, arg, reasons, assertion_lines)
        end
    end
end

"""Inspect assertions, including nested comparisons but excluding solver keywords."""
function inspect!(issues, node, reasons, assertion_lines, negated=false)
    k = kind(node)
    k == K"quote" && return
    k == K"macrocall" && unqualified(Expr(node[1])) in CHECKS && return
    if k in (K"call", K"dotcall", K"comparison")
        expr = Expr(node)
        float_equality(expr) && push!(issues, ("float_eq_literal", source_line(node)))
        if k != K"comparison"
            op = operator(first(expr.args))
            negated = xor(negated, op in (:!, :≉))
            if !negated && op in (:isapprox, :≈, :≉)
                keywords!(issues, node, reasons, assertion_lines)
            end
        end
    elseif k == K"||"
        push!(issues, ("or", source_line(node)))
    end
    for arg in something(children(node), ())
        inspect!(issues, arg, reasons, assertion_lines, negated)
    end
end

"""Inspect a macro and count active assertions in the enclosing set."""
function assertion!(issues, node, name, reasons, weak_flags)
    args = children(node)[2:end]
    isempty(args) && throw(ArgumentError("Empty $name at line $(source_line(node))"))
    is_test = name == Symbol("@test")
    disabled = is_test && any(args[2:end]) do arg
        kind(arg) == K"=" && Expr(arg[1]) in (:skip, :broken) && Expr(arg[2]) === true
    end
    disabled && return
    expr = Expr(first(args))
    isnothing(weak_flags) || push!(weak_flags, is_test && weak(expr))
    if is_test
        last_line = source_line(JuliaSyntax.sourcefile(node), JuliaSyntax.last_byte(node))
        assertion_lines = (source_line(node), last_line)
        inspect!(issues, first(args), reasons, assertion_lines)
        if Meta.isexpr(expr, :call) && operator(first(expr.args)) in (:≈, :isapprox)
            for arg in args[2:end]
                kind(arg) == K"=" && tolerance!(issues, arg, reasons, assertion_lines)
            end
        end
    end
    for arg in args
        collect_tests!(issues, arg, reasons, weak_flags)
    end
end

"""
Return the number of child sets and record which direct assertions are weak.
Inside a definition, use `nothing` to inspect checks without counting them in the caller.
"""
function collect_tests!(issues, node, reasons, weak_flags)
    k = kind(node)
    k == K"quote" && return 0
    if k in (K"function", K"->", K"macro")
        weak_flags = nothing
        if k != K"macro"
            signature = node[1]
            while kind(signature) in (K"where", K"::")
                signature = signature[1]
            end
            keywords!(issues, signature, reasons)
        end
    end
    if k == K"macrocall"
        name = unqualified(Expr(node[1]))
        if name == Symbol("@testset")
            check_set!(issues, node, reasons)
            return 1
        elseif name in CHECKS
            assertion!(issues, node, name, reasons, weak_flags)
            return 0
        end
    end
    sets = 0
    for arg in something(children(node), ())
        if k in (K"block", K"toplevel", K"const", K"local", K"global") && kind(arg) == K"="
            tolerance!(issues, arg, reasons)
        end
        sets += collect_tests!(issues, arg, reasons, weak_flags)
    end
    return isnothing(weak_flags) ? 0 : sets
end

"""Count direct assertions in the source, independently of calls and loop lengths."""
function check_set!(issues, node, reasons)
    at_file_scope = kind(node) == K"toplevel"
    weak_flags = Bool[]
    sets = collect_tests!(issues, at_file_scope ? node : last(children(node)), reasons, weak_flags)
    at_file_scope && isempty(weak_flags) && sets > 0 && return
    line = at_file_scope ? 1 : source_line(node)
    named = !at_file_scope && any(children(node)[2:end-1]) do arg
        kind(arg) == K"string" && !isempty(strip(string(Expr(arg))))
    end
    named || push!(issues, ("name", line))
    isempty(weak_flags) && sets == 0 && push!(issues, ("no_assertions", line))
    length(weak_flags) == 1 && push!(issues, ("single_assert", line))
    !isempty(weak_flags) && all(weak_flags) && push!(issues, ("weak_only", line))
end

"""Return (rule, line) pairs for a Julia source string."""
function violations(source; filename="none")
    source = replace(source, "\r\n" => "\n")
    tree = parseall(SyntaxNode, source; filename)
    issues = Tuple{String,Int}[]
    if basename(filename) == "runtests.jl"
        collect_tests!(issues, tree, reason_lines(source), nothing)
        return filter(issue -> first(issue) == "rtol", issues)
    end
    valid_tier(tree, split(source, '\n')) || push!(issues, ("tier", 1))
    check_set!(issues, tree, reason_lines(source))
    return issues
end

"""Read nonnegative integer limits keyed by rule name."""
function read_limits(path)
    isfile(path) || throw(ArgumentError("Missing $path. Create it with --baseline."))
    limits = JSON.parsefile(path)
    limits isa AbstractDict && all(k in RULES && v isa Integer && !(v isa Bool) && v >= 0 for (k, v) in limits) ||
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
    suite = joinpath(@__DIR__, "..", "test")
    default = joinpath(@__DIR__, "test_quality_baseline.json")
    path = get(args, 3, default)
    if !samefile(dir, suite) && (length(args) == 2 ||
        (mode == "--baseline" && (abspath(path) == default || samefile(path, default))))
        throw(ArgumentError("Supply a separate JSON path for $dir"))
    end
    files = [joinpath(root, f) for (root, _, names) in walkdir(dir)
             for f in names if occursin(r"^test_.*\.jl$", f)]
    isempty(files) && throw(ArgumentError("No test_*.jl files in $dir"))
    runner = joinpath(dir, "runtests.jl")
    isfile(runner) && push!(files, runner)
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
            status = count > limit ? " above limit" :
                     count < limit ? " below limit, use --baseline to lower it" : ""
            println("$rule: $count (limit $limit)$status")
            failed |= count > limit
        end
        failed && return 1
    end
    mode == "--baseline" && write(path, JSON.json(counts) * "\n")
    return 0
end

abspath(PROGRAM_FILE) == (@__FILE__) && exit(main(ARGS))
