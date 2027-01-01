# Face-node column: specification and solve (included in module Veitchii).
#
# Same physics, interface conditions, core and surface rows as the column model of fluid1d_relax (nodal profile,
# flux state W). Differences in the discretisation:
#   - the material is the interpolated interior profile evaluated at each node (`material_at`), with the class
#     boundaries located exactly (`column_pieces`) instead of at the nearest cell face of the solver grid;
#   - nodes sit on the cell faces, every step of the profile and every class boundary is a node, an interface
#     is a pair of nodes at one radius; the CMB and the surface are nodes, so the core and surface rows act on node
#     states directly (no extrapolation over a half cell);
#   - gravity is that of the interpolated density (exact enclosed mass).

"""
    face_spec(ω, r, ρ, η, μc, κc, κdc, κl, ηl, ϕ, k, m_core, ρ_core, μ_core, κ_core; kwargs...)

Face-node column at forcing frequency ω. Per input layer: boundaries r, density, viscosity, complex moduli at ω, melt
modulus, porosity, permeability; then the melt viscosity ηl and the core values. The Biot coefficient is
1 - κd / κs of the node moduli. The drag rates [s^-1] at ω, on the tangential (`σ_R`) and the radial (`σ_Rr`) motion,
are one per layer or one for all; the column applies them from the top fluid-like layer down while fluid-like.

Keywords that select a physical limit (`σ_R`, `σ_Rr`, `porosity_thresh`, `core`, `inertial_terms`,
`fluid_class`, `buried_class`, `coriolis_off`: region labels without the Coriolis force, `column_pieces`) are
explained in the docs, Reference > Model overview. The others set the grid
(`dr_min`, `dr_max`, `min_cells`), the interface conditions (`slip`, `pores`), the fluid test (`visc_fluid`,
`fluid_criterion`) and the material profile (`profile`: `:limited` as config key `veitchii.profile`, `:layers` constant
per layer, `:interpolated` for tests). With `nodes` (radii) the grid is built from them as in `with_nodes`, else from
`dr_min`, `dr_max`. With `seed` the first boundary r[1] is the radius of a seed sphere (seed.jl): the first node's
material continued into the centre, with the mass of the profile's density there and the analytic core of the first
node's class (`seed_core`); `m_core`, `ρ_core`, `μ_core`, `κ_core` and `core` are then not used. `viscous`: radii
of the auto fluid pieces (`fluid_class` or `buried_class` `:auto`) to solve as viscous fluid; the others are inviscid.
`ρl`: the intrinsic melt density per layer [kg m^-3] of the Darcy flow (`common.melt_densities`, which also checks it);
equal phase densities without it.

# Returns
NamedTuple: `σ`, `material` (ColumnMaterial), `pieces`, `info` (class boundaries), `grid` (FaceGrid), `mat` (material
of every node), `scales`, `M_tot`, core values and type (those of the seed with `seed`), `inertial_terms`, `slip`,
`pores`, `seed`.
"""
function face_spec(ω::Real, r::AbstractVector, ρ::AbstractVector, η::AbstractVector, μc::AbstractVector,
                   κc::AbstractVector, κdc::AbstractVector, κl::AbstractVector, ηl::Real,
                   ϕ::AbstractVector, k::AbstractVector, m_core::Real, ρ_core::Real, μ_core::Number, κ_core::Number;
                   σ_R = 1e-4, σ_Rr = 0.0, dr_min::Integer = 300, dr_max::Integer = 3000, core::String = "liquid",
                   inertial_terms::Bool = true, porosity_thresh::Real = 0.0,
                   slip::Symbol = :freeslip, pores::Symbol = :open, visc_fluid::Real = 1e8,
                   fluid_criterion::Symbol = :viscosity, min_cells::Integer = 1,
                   profile::Symbol = :limited,
                   fluid_class::Symbol = :fluid, buried_class::Symbol = :off, coriolis_off = (), nodes = nothing,
                   seed::Bool = false, viscous = (), ρl = nothing)
    # check arguments
    check_arg(ω != 0, "face_spec: ω must be nonzero")
    check_arg(visc_fluid > 0, "face_spec: visc_fluid = $visc_fluid must be > 0")
    check_option("face_spec", "fluid_criterion", fluid_criterion, (:viscosity, :skeleton))
    check_option("face_spec", "slip", slip, (:freeslip, :noslip))
    check_option("face_spec", "pores", pores, (:open, :closed))
    check_option("face_spec", "profile", profile, (:limited, :layers, :interpolated))
    check_arg(!seed || r[1] > 0, "face_spec: a seed sphere needs a first boundary r[1] > 0")
    Nl = length(ρ)
    check_arg(length(μc) == Nl && length(κc) == Nl && length(κdc) == Nl, "face_spec: the moduli need one value per layer")
    rates(s, v) = (check_arg(v isa Real || length(v) == Nl, "face_spec: $s needs one value per layer or one");
                   check_arg(all(>=(0), v), "face_spec: $s = $v must be >= 0 (passivity)");
                   v isa Real ? fill(Float64(v), Nl) : Float64.(v))
    σt, σr = rates("σ_R", σ_R), rates("σ_Rr", σ_Rr)

    material(p) = ColumnMaterial(p, Float64(ω), ComplexF64.(μc), ComplexF64.(κc), ComplexF64.(κdc), σt, σr,
                                 Float64(ηl), Float64(porosity_thresh), Float64(visc_fluid), fluid_criterion)
    st = profile === :layers ? fill(true, max(Nl - 1, 0)) : nothing
    ρlv = common.melt_densities(ρ, ϕ, ρl === nothing ? ρ : ρl)
    p = layer_profile(r, ρ, η, ϕ, k, κl, m_core; step = st, lim = profile === :limited, ρl = ρlv)
    seed && (p = seed_profile(p))                       # mass below r[1] from the profile's own density
    m = material(p)
    pieces, info = column_pieces(m; fluid_class = fluid_class, buried_class = buried_class, coriolis_off = coriolis_off,
                                 viscous = viscous)
    fg = nodes === nothing ? face_grid(pieces, dr_min, dr_max; min_cells = Int(min_cells), knots = p.knots) : nodes_grid(pieces, nodes)
    mat = node_materials(m, pieces, fg)
    check_arg(!any(i -> fg.types[i] === :fluid && iszero(mat[i].μ), eachindex(mat)),
              "face_spec: a fluid node has a zero shear modulus (give the melt μ and η)")
    # seed: the core solution and material of the first node's class
    seed && ((core, ρ_core, μ_core, κ_core) = seed_core(mat[1], fg.types[1]))

    R = p.knots[end]
    M_tot = enclosed_mass(p, R)
    return (σ = Float64(ω), material = m, pieces = pieces, info = info, grid = fg, mat = mat,
            scales = Scales(R, M_tot), M_tot = M_tot, ρ_core = Float64(ρ_core), μ_core = ComplexF64(μ_core),
            κ_core = ComplexF64(κ_core), core = core, inertial_terms = inertial_terms, slip = slip, pores = pores,
            seed = seed, zeros = Ref{Any}(nothing))
end

"""
    face_core_rows(fs, ωs, n, t1; core_route=:auto) -> (B, core)

Core rows on the state of node 1 (at the CMB): the left null space of Obliqua's `I_C` (with the free pore pressure
column for a mush on the core), and the core solution `core` they come from. A liquid core is solved as
"inertial-liquid" wherever that solution is finite and of full rank, as in `fluid1d_relax` (`core_route = :static`
skips it); otherwise the static "liquid" core is used, whose slip column leaves V free and whose Y is zero: where
the Bessel functions raise an `AmosException`, their argument beyond the Float64 range (below about 1e-11 rad/s at
degree 20 and 1e-12 rad/s at degree 2 in the test stack), or where the columns of the inertial solution have lost
rank. Any other error of the inertial solution is raised. A seed sphere
(`seed_core`) is solved the same way, at zero frequency without `inertial_terms`.
"""
function face_core_rows(fs, ωs::Real, n::Int, t1::Symbol; core_route::Symbol = :auto)
    sc = fs.scales
    rC = fs.grid.r[1]
    if seeded(fs)
        seed_check(fs, n)
        fs.inertial_terms || (ωs = 0.0)
    end
    gC = G * fs.material.p.m_core / rC^2
    args = (ωs, rC / sc.R0, fs.ρ_core / sc.ρ0, gC / sc.g0, fs.μ_core / sc.μ0, fs.κ_core / sc.μ0)
    # liquid core: the inertial solution where finite and of full rank (it tends to the static one as ω -> 0)
    if fs.core == "liquid" && core_route !== :static
        Ic6 = try
            get_Ic(args..., "inertial-liquid", n; G0 = sc.G0, Y = Y6)
        catch e
            e isa AmosException || rethrow()                # a Bessel argument beyond the Float64 range: static core
            nothing
        end
        if Ic6 !== nothing && all(isfinite, Ic6)
            B = core_solution_rows(fs, Ic6, t1; inertial = true)
            B === nothing || return B, "inertial-liquid"
        end
    end
    Ic6 = get_Ic(args..., fs.core, n; G0 = sc.G0, Y = Y6)
    return core_solution_rows(fs, Ic6, t1), fs.core
end

"""
    core_solution_rows(fs, Ic6, t1; inertial=false) -> B or nothing

Rows of the core solutions Ic6 under a first node of class t1 (`face_core_rows`). With `inertial` (the inertial
liquid core), `nothing` where those solutions have lost rank, instead of an error.
"""
function core_solution_rows(fs, Ic6, t1::Symbol; inertial::Bool = false)
    if t1 === :inviscid
        # inviscid fluid on the core: U, Phi, X, Psi continuous with the core solutions (their slip column has none of
        # these), and on a solid core no shear traction at its surface (Y = 0)
        kp = [1, 3, 4, 6]
        cols = [c for c in 1:size(Ic6, 2) if !iszero(Ic6[kp, c])]
        # the inertial liquid core: its regular and Bessel columns
        inertial && length(cols) != 2 && return nothing
        fs.core == "liquid" && return left_null_rows(Ic6[kp, cols]; strict = !inertial)
        I4 = Matrix{ComplexF64}(I, 4, 4)
        return left_null_rows(vcat(Ic6[kp, cols], Ic6[[5], cols])) * vcat(I4, zeros(ComplexF64, 1, 4))
    end
    Ic = Ic6
    # mush on the core: I_C in the 8 slots plus a free pore pressure column
    if t1 === :mush
        Ic = zeros(ComplexF64, 8, 3); Ic[[SU, SV, SΦ, SX, SY, SΨ], :] .= Ic6
        Ic = hcat(Ic, unit8(SP))
    end
    return left_null_rows(Ic; strict = !inertial)
end

# add the seconds since t0 (time_ns) to timer[key]; no-op without a timer (component benchmarks, bench/components)
tick!(::Nothing, key::Symbol, t0) = nothing
tick!(timer::AbstractDict, key::Symbol, t0) = (timer[key] = get(timer, key, 0.0) + (time_ns() - t0) / 1e9; nothing)

"""
    face_node_matrices(fs, n; work=nothing) -> Vector{Matrix{ComplexF64}}

Stage 1 of `face_solve`: the non-dimensional motion matrix of every node (chain nodes from the workspace `work`).
"""
function face_node_matrices(fs, n; work = nothing)
    fg = fs.grid; sc = fs.scales
    ωs = fs.σ / sc.ω0
    ch = as_chain(n)
    isc = inviscid_scratch(fs, ch)
    return [node_matrix(fs.mat[i], fg.r[i], fg.types[i], ωs, ch, sc; inertial_terms = fs.inertial_terms, work = work,
                        scratch = isc) for i in eachindex(fg.r)]
end

"""
    face_gap_rows(fs, A, n; cell_rule=:trapezoid, timer=nothing) -> (Cu, Du, Cl, Dl, nfast, cellinfo)

Stage 2 of `face_solve` for the plain rules: the rows of every gap i -> i+1, split into the upper half (block row i)
and the lower half (block row i+1). Interface links (`link_rows`), and cells by the trapezoidal rule (`:trapezoid`)
or by Hermite-Simpson with the material at the cell midpoint (`:simpson`). The slaved rule has its own stage 2,
`slaved_gap_rows`. `nfast` is zero (no fitted cells) and `cellinfo` holds the kind of every gap (`GapCell`), so both
stages share one signature.
"""
function face_gap_rows(fs, A::Vector, n; cell_rule::Symbol = :trapezoid, timer = nothing, work = nothing)
    check_option("face_gap_rows", "cell_rule", cell_rule, (:trapezoid, :simpson))
    fg = fs.grid; sc = fs.scales; m = fs.material
    t = fg.types
    N = length(fg.r)
    ωs = fs.σ / sc.ω0
    ch = as_chain(n)
    kw = (inertial_terms = fs.inertial_terms,)
    Cu = Vector{Matrix{ComplexF64}}(undef, N - 1); Du = similar(Cu); Cl = similar(Cu); Dl = similar(Cu)
    cells = Vector{GapCell}(undef, N - 1)
    # scratch of the Hermite-Simpson cells: midpoint matrix and the two products
    Mmax = maximum(size(a, 1) for a in A)
    Xm = wzeros(work, Mmax, Mmax); P1 = wmat(work, Mmax, Mmax); P2 = wmat(work, Mmax, Mmax)
    isc = inviscid_scratch(fs, ch)
    t0 = time_ns()
    for i in 1:N-1
        if fg.link[i]
            Cu[i], Du[i], Cl[i], Dl[i] = gap_link_rows(fs, i, ch)
            cells[i] = LinkCell()
            continue
        end
        h = (fg.r[i+1] - fg.r[i]) / sc.R0
        P = fs.pieces[fg.piece[i+1]]
        if P.cls === :gas
            Cu[i], Du[i], Cl[i], Dl[i] = gas_cell_rows(fs, A, i, ch)
            cells[i] = GasCell()
            continue
        end
        upper = block_layout(P.cls, ch).upper
        if cell_rule === :trapezoid
            Cu[i], Du[i], Cl[i], Dl[i] = P.cls === :inviscid ? inviscid_trapezoid_rows(fs, A, i, ch; work = work) :
                                         trapezoid_rows(A[i], A[i+1], h, upper; work = work)
            cells[i] = TrapezoidCell()
        else
            rm = 0.5 * (fg.r[i] + fg.r[i+1])
            M = size(A[i], 1)
            mtm = material_at(m, rm, P)
            Am = node_matrix!(view(Xm, 1:M, 1:M), mtm, rm, P.cls, ωs, ch, sc; kw..., scratch = isc)
            Cu[i], Du[i], Cl[i], Dl[i] = P.cls === :inviscid ?
                inviscid_cell_rows(fs, A, i, Am, ch, view(P1, 1:M, 1:M), view(P2, 1:M, 1:M); mtm = mtm, work = work) :
                simpson_rows(A[i], Am, A[i+1], h, upper, view(P1, 1:M, 1:M), view(P2, 1:M, 1:M); work = work)
            cells[i] = P.cls === :inviscid ? InviscidCell() : PlainCell()
        end
    end
    tick!(timer, :plain_cells, t0)
    return Cu, Du, Cl, Dl, zeros(Int, N - 1), cells
end

"""
    face_boundary_rows(fs, n; core_route=:auto, heat=nothing) -> (B1, core, Bt, bt)

Stage 3 of `face_solve`: core rows on node 1 (`face_core_rows`) and surface rows on node N: X = Y = 0,
Psi = (2l+1)/R for a forced degree l (0 otherwise), and W = 0 for a porous surface node; on a gas top, the rows of
`gas_top_rows`, with the heating `heat` of each degree (`gas_heating`). For a chain (`n` a `Chain`) the rows of every
degree, block by block, and T = 0 at both ends for every toroidal block (at the bottom of a solid seed its regular
solution, `seed_toroidal_row`); `core`, the core solution of `face_core_rows`, is then a vector per degree. A rotating
chain with a gas top takes the rows of the whole chain block (`gas_top_rows_chain`).
"""
function face_boundary_rows(fs, n; core_route::Symbol = :auto, heat = nothing)
    fg = fs.grid; sc = fs.scales
    t = fg.types; N = length(fg.r)
    ch = as_chain(n)
    Sd = sc.Sd
    std_of = [findfirst(==(s), Y8) for s in 1:8]
    slN = node_slots(t[N]); MN = length(slN)
    loc(s) = findfirst(==(s), slN)
    rowsN = [s for s in (SX, SY, SΨ, SR) if s in slN]          # surface conditions present on node N
    Bs = Matrix{ComplexF64}[]; cores = String[]; Bts = Matrix{ComplexF64}[]; bts = Vector{ComplexF64}[]
    for (b, l) in enumerate(ch.degrees)
        B1, core = face_core_rows(fs, fs.σ / sc.ω0, l, t[1]; core_route = core_route)
        Bt = zeros(ComplexF64, MN ÷ 2, MN); bt = zeros(ComplexF64, MN ÷ 2)
        # X = Y = 0, Psi = (2l+1)/R for a forced degree, W = 0 on a mush (rows in physical units)
        put!(row, s) = (Bt[row, loc(s)] = Sd[std_of[s]])
        foreach(j -> put!(j, rowsN[j]), eachindex(rowsN))
        l in ch.forced && (bt[findfirst(==(SΨ), rowsN)] = (2l + 1) / fg.r[N])
        has_gas(fs) && ((Bt, bt) = gas_top_rows(fs, l, l in ch.forced, heat === nothing ? nothing : heat[b]))
        push!(Bs, B1); push!(cores, core); push!(Bts, Bt); push!(bts, bt)
    end
    # toroidal blocks: no traction on the mantle side of the core and at the surface (W free), the regular solution
    # on a solid seed (`seed_toroidal_row`); an inviscid end node has no toroidal state
    for l in ch.tdeg
        push!(Bs, t[1] === :inviscid ? zeros(ComplexF64, 0, 0) :
                  seeded(fs) ? seed_toroidal_row(fs, l) : ComplexF64[0 1])
        t[N] === :inviscid && (push!(Bts, zeros(ComplexF64, 0, 0)); continue)
        push!(Bts, ComplexF64[0 1]); push!(bts, ComplexF64[0])
    end
    B1, Btop = single(ch) ? (Bs[1], Bts[1]) : (blockdiag(Bs), blockdiag(Bts))
    btop = single(ch) ? bts[1] : reduce(vcat, bts)
    # a rotating gas top couples the degrees: its rows replace the per-degree ones (an inviscid top has no toroidal
    # state, so the top node holds the spheroidal blocks only)
    if !single(ch) && has_gas(fs) && coriolis_at(ch, :inviscid)
        Btop, btop = gas_top_rows_chain(fs, ch, heat)
        check_arg(size(Btop, 2) == MN * nblocks(ch), "face_boundary_rows: gas top node is not inviscid")
    end
    # rows on the stored states of the end nodes (an inviscid node, gas nodes included, stores D in the slot of X)
    v1, vN = point_vars(t[1], fs.mat[1], ch, sc), point_vars(t[N], fs.mat[N], ch, sc)
    v1.nb > 0 && (B1 = stored_rows!(v1, copy(B1)))
    vN.nb > 0 && (Btop = stored_rows!(vN, copy(Btop)))
    single(ch) && return B1, cores[1], Btop, btop
    return B1, cores, Btop, btop
end

# rows of the interface link of gap i on the stored node states (an inviscid node stores D in the slot of X, a gas
# node Psi~ in the slot of Psi)
function gap_link_rows(fs, i::Int, ch::Chain)
    fg = fs.grid; t = fg.types
    pores = link_pores(fs.pieces[fg.piece[i]], fs.pieces[fg.piece[i+1]], fs.pores)
    Cu, Du, Cl, Dl = link_rows(t[i], t[i+1], ch; slip = fs.slip, pores = pores)
    va, vb = point_vars(t[i], fs.mat[i], ch, fs.scales), point_vars(t[i+1], fs.mat[i+1], ch, fs.scales)
    stored_rows!(va, Cu); stored_rows!(va, Cl); stored_rows!(vb, Du); stored_rows!(vb, Dl)
    gas_psi_rows!(fs, i, Cu, ch); gas_psi_rows!(fs, i, Cl, ch)
    gas_psi_rows!(fs, i + 1, Du, ch); gas_psi_rows!(fs, i + 1, Dl, ch)
    return Cu, Du, Cl, Dl
end

"""
    equilibrate_rows(B1, Cu, Du, Cl, Dl, Bt, bt, su, sl) -> the same, scaled

The rows of the sweep (core, the upper and lower rows of every gap with their right-hand sides `su`, `sl` or none,
top) each scaled by a power of 2, exactly, so that its largest entry lies in [1, 2): partial pivoting then compares
the rows on one scale. A gas column mixes entries of order 1 / (σ σ_R) with entries of order 1; in the heated test
gas at 1e-13 rad/s the sweep of the unscaled rows put Im k_J 1e-7 of |k_J| off a 256-bit solve of the same rows, and
the scaled sweep within 1e-14. New arrays; the given ones are not changed.
"""
function equilibrate_rows(B1, Cu, Du, Cl, Dl, Bt, bt, su, sl)
    two(m) = m > 0 ? exp2(-exponent(m)) : 1.0
    scale(C, D) = [two(max(maximum(abs, view(C, a, :); init = 0.0), maximum(abs, view(D, a, :); init = 0.0)))
                   for a in axes(C, 1)]
    d1 = scale(B1, zeros(size(B1, 1), 0)); dt = scale(Bt, zeros(size(Bt, 1), 0))
    du = [scale(Cu[i], Du[i]) for i in eachindex(Cu)]; dl = [scale(Cl[i], Dl[i]) for i in eachindex(Cl)]
    src(s, d) = s === nothing ? nothing : [d[i] .* s[i] for i in eachindex(s)]
    return d1 .* B1, [du[i] .* Cu[i] for i in eachindex(Cu)], [du[i] .* Du[i] for i in eachindex(Du)],
           [dl[i] .* Cl[i] for i in eachindex(Cl)], [dl[i] .* Dl[i] for i in eachindex(Dl)], dt .* Bt, dt .* bt,
           src(su, du), src(sl, dl)
end

"""
    face_states(fs, z, n=2; tang=nothing) -> (ys, ws)

Stage 5 of `face_solve`: physical node profiles (standard order U, V, y3, y4, Phi, Psi, P, R) from the
non-dimensional node states, one 8 x N matrix per degree of the chain `n` (`ys[b]`, block b), and the melt flux W at
the nodes (`ws[b]`); slot 8 of a mush node is W, returned as R = W / phi in y. `tang` is the tangential motion of the
inviscid nodes (`inviscid_tangentials`), computed here when not given.
"""
function face_states(fs, z, n = 2; tang = nothing)
    fg = fs.grid; sc = fs.scales
    t = fg.types; N = length(fg.r)
    ch = as_chain(n)
    Sd = sc.Sd
    std_of = [findfirst(==(s), Y8) for s in 1:8]
    K = nblocks(ch)
    tang === nothing && (tang = inviscid_tangentials(fs, z, ch))
    ys = [zeros(ComplexF64, 8, N) for _ in 1:K]; ws = [zeros(ComplexF64, N) for _ in 1:K]
    for i in 1:N
        sl = node_slots(t[i]); Mb = length(sl)
        zi = gas_psi!(fs, i, physical(point_vars(t[i], fs.mat[i], ch, sc), z[i]), ch)
        # physical = Sd * non-dimensional, in the standard order
        for b in 1:K, (j, s) in enumerate(sl)
            ys[b][std_of[s], i] = Sd[std_of[s]] * zi[(b-1)*Mb+j]
        end
        if t[i] === :mush
            for b in 1:K
                ws[b][i] = ys[b][8, i]
                ys[b][8, i] /= fs.mat[i].ϕ
            end
        elseif t[i] === :inviscid
            e = tang[i]                                           # V of every spheroidal block first
            foreach(b -> ys[b][2, i] = Sd[2] * e[b], 1:K)
        end
    end
    return ys, ws
end

# physical toroidal states of a chain: ts[t] = 2 x N (W [m], T [Pa], scaled as V and Y)
function toroidal_states(fs, z, ch::Chain; tang = nothing)
    N = length(fs.grid.r); Sd = fs.scales.Sd
    ts = [zeros(ComplexF64, 2, N) for _ in ch.tdeg]
    isempty(ts) && return ts
    tang === nothing && (tang = inviscid_tangentials(fs, z, ch))
    for i in 1:N
        if fs.grid.types[i] === :inviscid
            # W from the node state, no traction
            e = tang[i]; K = nblocks(ch)
            foreach(t -> ts[t][1, i] = Sd[2] * e[K+t], eachindex(ch.tdeg))
            continue
        end
        for t in eachindex(ch.tdeg)
            o = block_layout(fs.grid.types[i], ch).toffs[t]
            ts[t][1, i] = Sd[2] * z[i][o+1]; ts[t][2, i] = Sd[4] * z[i][o+2]
        end
    end
    return ts
end

"""
    face_solve(fs, n=2; cell_rule=:slaved, core_route=:auto, kwargs...)

Response of the face-node column `fs` (`face_spec`) to a unit degree-n tidal potential, in five stages: node matrices
(`face_node_matrices`), gap rows (`face_gap_rows`), boundary rows (`face_boundary_rows`), block elimination
(`henyey_pivot!`; in a column with a gas piece on rows equilibrated first, `equilibrate_rows`), physical states
(`face_states`). `cell_rule`:
  - `:trapezoid`, `:simpson` (Hermite-Simpson, midpoint material of the cell's piece): `face_gap_rows`;
  - `:slaved` (the production rule): `slaved_gap_rows`, whose keywords (`slave_classes`, `slaving`, `end_decay`,
    `tau`, `gap`, `sep`, ...) pass through `kwargs`. Slaved nodes carry only their slow state (the fast states slaved
    to it), the cells next to a full node are decoupled cells, and the other cells are Hermite-Simpson cells;
    a finite `tau` makes mush cells between full nodes fitted group cells (`fitted_piece_rows!`, the tests'
    reference) where their pressure layers are too thin for Hermite-Simpson.
With a `timer` (a Dict{Symbol,Float64}) the seconds of every stage are added to it: `node_matrices`, `slaving`,
`end_cells`, `fitted_cells`, `cells` (slaved rule) or `plain_cells` (plain rules), `boundary`, `elimination`,
`states`.
With a `work` (`ColumnWork`) the matrices of the solve come from it and stay valid until its `reset!`.
`heating` (a column with a gas piece only): thermal forcing of the gas, a NamedTuple (J = J(x), Q_s) for degree n or a
Dict from degree to such (`gas_heating`), solved with the tidal forcing of the forced degrees (none with
`forced = Int[]`); it enters the sweep as gap right-hand sides (`gas_rhs`) and the top rows. The returned `heating`
holds it per block; `ks` then are the potentials at R of the whole response less the unit tidal forcing.
`forced` (the unit-forced degrees, default [n]) applies to `degrees` and to a given `chain` alike (`Int[]` for heating
alone); give `degrees` or `chain`, not both.

# Returns
NamedTuple: `k`, `h` (Love numbers at R), `y` (8 x N physical node profiles, standard order U, V, y3, y4, Phi, Psi,
P, R; R = W / phi at mush nodes), `w` (melt flux W at the nodes, zero elsewhere), `z` (non-dimensional node states),
`r` (node radii), `types`, `finite`, `r_top`, `nfast` (fast modes per gap of a fitted cell, else 0), `cellinfo`
(per gap: its kind, `GapCell`, with the data its heating needs), `A` (node matrices), `slaving` (per-node slaving data), `rule`, `n`;
for a chain of degrees (`degrees`, with the unit-forced ones in `forced`, default [n]; block order as given) also
`chain`, `ks`, `hs`, `ys`, `ws` per degree, `ts` (toroidal W and T per toroidal degree, 2 x N), and `k`, `h`, `y`,
`w` are those of degree n.
"""
function face_solve(fs, n::Int = 2; cell_rule::Symbol = :slaved, core_route::Symbol = :auto,
                    degrees = nothing, forced = nothing, chain = nothing, timer = nothing,
                    work = nothing, heating = nothing, kwargs...)
    check_option("face_solve", "cell_rule", cell_rule, (:trapezoid, :simpson, :slaved))
    check_option("face_solve", "core_route", core_route, (:auto, :static))
    check_arg(chain === nothing || degrees === nothing, "face_solve: give degrees or chain, not both")
    ch = chain === nothing ? Chain(something(degrees, [n]), something(forced, [n])) :
         forced === nothing ? chain : with_forced(chain, forced)
    fg = fs.grid; N = length(fg.r)
    heat = gas_heating(heating, ch, n)
    check_arg(heat === nothing || has_gas(fs), "face_solve: heating needs a gas piece (with_gas)")
    t0 = time_ns()
    A = face_node_matrices(fs, ch; work = work)
    tick!(timer, :node_matrices, t0)
    emb = nothing; sdiag = nothing
    if cell_rule === :slaved
        Cu, Du, Cl, Dl, nfast, cellinfo, emb, sdiag = slaved_gap_rows(fs, A, ch; heat = heat, timer = timer,
                                                                      work = work, kwargs...)
    else
        Cu, Du, Cl, Dl, nfast, cellinfo = face_gap_rows(fs, A, ch; cell_rule = cell_rule, timer = timer, work = work,
                                                        kwargs...)
    end
    t0 = time_ns()
    B1, _, Bt, bt = face_boundary_rows(fs, ch; core_route = core_route, heat = heat)
    su, sl = heat === nothing ? (nothing, nothing) : gas_rhs(fs, ch, heat, Cu, Du, Cl, Dl; cells = cellinfo)
    has_gas(fs) && ((B1, Cu, Du, Cl, Dl, Bt, bt, su, sl) = equilibrate_rows(B1, Cu, Du, Cl, Dl, Bt, bt, su, sl))
    tick!(timer, :boundary, t0); t0 = time_ns()
    Mmax = max(maximum(size(c, 2) for c in Cu), size(Bt, 2))
    ew = pivot_work(work, N, Mmax)
    z = try
        henyey_pivot!(ew, B1, Cu, Du, Cl, Dl, Bt, bt; su = su, sl = sl)
    catch e
        e isa SingularPivot ? throw(SingularPivot(e.node, e.state, fg.r[e.node])) : rethrow()
    end
    note_storage!(:solve, arrays_bytes(A) + rows_bytes(Cu, Du, Cl, Dl) + elim_bytes(ew, Cu, Du) + arrays_bytes(z) +
                          sum(cell_bytes, cellinfo; init = 0))
    tick!(timer, :elimination, t0); t0 = time_ns()
    # slaved mush nodes: full states from the reduced ones
    if emb !== nothing
        for i in eachindex(z)
            emb[i] === nothing || (z[i] = emb[i] * z[i])
        end
    end
    tang = inviscid_tangentials(fs, z, ch)                # tangential motion of the inviscid nodes, once
    ys, ws = face_states(fs, z, ch; tang = tang)
    # Love numbers of every degree: the potential at R minus the unit forcing of a forced degree (under a gas piece,
    # the external potential at its top referred to the ground radius)
    ks = [(ys[b][5, N] - (l in ch.forced ? top_forcing(fs, l) : 0)) * love_scale(fs, l)
          for (b, l) in enumerate(ch.degrees)]
    hs = [fs.mat[N].g * ys[b][1, N] for b in eachindex(ch.degrees)]
    bn = something(findfirst(==(n), ch.degrees), 1)
    ts = toroidal_states(fs, z, ch; tang = tang)
    tick!(timer, :states, t0)
    return (k = ks[bn], h = hs[bn], y = ys[bn], w = ws[bn], z = z, r = fg.r, types = fg.types,
            finite = all(isfinite, z[N]), r_top = love_radius(fs), nfast = nfast, cellinfo = cellinfo,
            rule = cell_rule, n = n, chain = ch, ks = ks, hs = hs, ys = ys, ws = ws, ts = ts, slaving = sdiag, A = A,
            heating = heat)
end
