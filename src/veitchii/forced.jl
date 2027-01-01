# Response of the Veitchii column to a unit forcing (included in module Veitchii): the face-node specification at one
# frequency, the solve on the adapted grid, and the heating per layer and channel. The rheology comes from Obliqua as a
# function of frequency (`o.moduli`), so the column can be solved at any frequency a table asks for.
#
# Arguments shared by the functions below:
#   p  interior: layer boundaries `r`, density `ρ`, viscosity `η`, porosity `ϕ`, permeability `K`, melt modulus `κl`,
#      core mass and density `m_core`, `ρ_core`, radius `R`, layer volumes `dv`
#   o  options: `moduli(ω)` (NamedTuple: per layer `μc`, `κc`, `κdc` and the drag rates `σt`, `σr`; core `μ_core`,
#      `κ_core`), melt viscosity `visc_l`, `cell_rule`, grid tolerance
#      `grid_tol`, `grid_edges`, cache key `outpath`, and `kw` (keywords of `face_spec`)

"""
    face_spec_at(ω, p, o; nodes=nothing, viscous=())

Face-node specification of the interior `p` at frequency ω > 0 on the node radii `nodes`, or on the grid spacing of
`o.kw` (`dr_min`, `dr_max`) without them; `viscous`: radii of the auto fluid pieces solved as viscous fluid
(`column_pieces`). The melt density is `p.ρl` where `p` has one, else that of equal phase densities.
"""
function face_spec_at(ω::Float64, p, o; nodes = nothing, viscous = ())
    check_arg(!haskey(o.kw, :σ_R) && !haskey(o.kw, :σ_Rr), "face_spec_at: the drag rates come from o.moduli, not o.kw")
    m = o.moduli(ω)
    return face_spec(ω, p.r, p.ρ, p.η, m.μc, m.κc, m.κdc, p.κl, o.visc_l, p.ϕ, p.K, p.m_core, p.ρ_core, m.μ_core,
                     m.κ_core; o.kw..., σ_R = m.σt, σ_Rr = m.σr, nodes = nodes, viscous = viscous,
                     ρl = hasproperty(p, :ρl) ? p.ρl : nothing)
end


"""
    column_pref(n, σ, R)

Tidal work per unit Im k of a degree-n forcing of unit amplitude at frequency σ on a body of radius R: (2n+1) R σ / 8πG.
"""
column_pref(n, σ, R) = (2n + 1) * R * σ / (8π * G)


"""
    face_channel_powers(H, edges) -> Matrix

Heating power [W] of every interior layer (columns) per channel (rows: shear, bulk, Darcy, drag) from the face heating
`H`, layers bounded by `edges`.
"""
face_channel_powers(H, edges) = permutedims(reduce(hcat, [layer_heating(H, edges; channel = j) for j in 1:4]))


"""
    relaxes_static(o) -> Bool

Whether the column of options `o` is a fluid at σ = 0: no shear modulus left in any layer (`o.moduli(0.0)`) and a
liquid core, or a seed sphere (`o.kw.seed`, the first node's material, which then relaxes too). Its static response
is then the equilibrium tide.
"""
relaxes_static(o) = (get(o.kw, :seed, false) === true || get(o.kw, :core, "liquid") == "liquid") &&
                    all(iszero, o.moduli(0.0).μc)


"""
    forced_response(σ, p, o, n, radii; chain=nothing) -> NamedTuple

Response of the column on the node radii `radii` to a unit degree-n forcing at frequency σ >= 0 [rad s^-1] (with the
degrees of `chain` in a rotating body, `rotating_chain`): Love number
`k`, heating profile `prf` and channel profiles `ch` (4 x layers) per unit volume of the interior layers, scaled so that
their volume integral is the energy closure times the tidal work -pref(n, σ) Im k, and the acceptance diagnostics
`closure`, `passive`, `finite`. A zero frequency returns Re k only: the equilibrium tide (`equilibrium_k`, any
chain) where `relaxes_static(o)`, else the face solve at `STATIC_SIGMA` (1e-18 rad/s), the threshold itself, so
that k is continuous there.

With `o.gas` (`gas_setup`: fs -> fs with the gas piece on top) every column at σ != 0 carries the atmosphere; the zero
frequency stays the interior's. The tidal work then also leaves through the air and its top: `closure` is
(dissipation + energy out of the top) / work (`gas_budget`), and `share` the interior's part of that sum, which the
heating profiles carry (1 without gas).
"""
function forced_response(σ::Float64, p, o, n::Int, radii; chain = nothing)
    static = abs(σ) < STATIC_SIGMA
    ω = static ? STATIC_SIGMA : σ
    # auto fluid pieces: the form of the nearest goal frequency of the grid, checked below where it is algebraic
    vis0 = static ? Float64[] : response_form(String(o.outpath), ω)
    air(f) = static || !hasproperty(o, :gas) ? f : o.gas(f)
    fs = air(face_spec_at(ω, p, o; nodes = radii, viscous = vis0))
    Nl = length(p.ρ)

    # the static response is the equilibrium tide if the column relaxes at σ = 0
    if static && relaxes_static(o)
        k0 = equilibrium_k(fs.material.p, fs.ρ_core, n; seed = seeded(fs))
        return (k=ComplexF64(k0, 0.0), prf=zeros(Float64, Nl), ch=zeros(Float64, 4, Nl), closure=1.0,
                passive=true, finite=isfinite(k0), share=1.0)
    end
    static && @warn "Veitchii: shear modulus left at zero frequency or a core that is not liquid; the static " *
                    "response is the face solve at $STATIC_SIGMA rad/s" maxlog = 1

    # matrices from a pooled workspace. The solution refers to them, so only the heating and k are used after
    w = take_work()

    # solve the column on the grid of the latest call
    c = try
        cc = face_solve_column(fs; n=n, cell_rule=o.cell_rule, chain=chain, work=w)
        # for performance fluid-like cells are solved as inviscid, but if the shear (dissipation) share of a 
        # piece is above the significant threshold, it is promoted to be viscous (if `fluid_class = "auto"`)
        vis = isempty(fs.info.auto) || static ? vis0 :
              union(vis0, viscous_pieces(fs, cc.sol, cc.heating.P_total, o.grid_tol))
        # if the viscous pieces have changed...
        if length(vis) > length(vis0)
            # ...update the face specification
            fs = air(face_spec_at(ω, p, o; nodes = radii, viscous = sort(vis)))
            # solve again
            cc = face_solve_column(fs; n=n, cell_rule=o.cell_rule, chain=chain, work=w)
        end
        cc

    finally
        give_work(w)
    end

    # the response and heating per layer and channel, scaled to the tidal work of this forcing
    k = ComplexF64(c.k)
    static || record_peak!(o, σ, chain, k)
    if static
        return (k=ComplexF64(real(k), 0.0), prf=zeros(Float64, Nl), ch=zeros(Float64, 4, Nl), closure=1.0,
                passive=true, finite=isfinite(k), share=1.0)
    end
    P4 = face_channel_powers(c.heating, p.r)      # interior layers only: the gas lies above p.r[end]
    closure, share = Float64(c.closure), 1.0
    if has_gas(fs)
        bud = gas_budget(fs, c)
        closure = bud.closure + 1
        share = sum(P4) / (bud.P_total + bud.F_top)
    end
    work = -column_pref(n, ω, Float64(p.R)) * imag(k)
    scale = c.P_tide != 0 ? work / c.P_tide : 0.0          # heating in units of the tidal work of this forcing
    ch4 = P4 .* scale ./ Float64.(p.dv)'
    prf = vec(sum(ch4, dims=1))
    return (k=k, prf=prf, ch=ch4, closure=closure, passive=c.passive,
            finite=isfinite(k) && all(isfinite, prf), share=share)
end


"""
    heated_response(σ, p, o, n, radii; chain=nothing, heating) -> ComplexF64

Potential Φ_J [m^2 s^-2] of degree n at the ground radius of the column on the node radii `radii` with the gas of
`o.gas` (`forced_response`) under the heating `heating` alone (no tidal potential; degree -> (J, Q_s) of
`face_solve`, the degrees of `chain`, default degree n only) at the frequency σ > 0 [rad s^-1]. The fluid pieces take
the form of the grid's nearest goal frequency (`response_form`), as the first solve of `forced_response`.
"""
function heated_response(σ::Float64, p, o, n::Int, radii; chain = nothing, heating)
    check_arg(σ >= STATIC_SIGMA, "heated_response: needs σ >= $STATIC_SIGMA rad/s, got $σ")
    check_arg(hasproperty(o, :gas), "heated_response: the options have no gas piece (o.gas)")
    fs = o.gas(face_spec_at(σ, p, o; nodes = radii, viscous = response_form(String(o.outpath), σ)))
    w = take_work()
    try
        sol = face_solve(fs, n; cell_rule = o.cell_rule, chain = chain, forced = Int[], heating = heating, work = w)
        return ComplexF64(sol.ks[findfirst(==(n), sol.chain.degrees)])
    finally
        give_work(w)
    end
end


"""
    GRIDS

Node radii of the adapted grid of the latest call per output folder, the start of the next call's adaptation.
"""
const GRIDS = Dict{String,Vector{Float64}}()
const GRIDS_LOCK = ReentrantLock()


# refinements of the adapted grid while its estimated error (`grid_error`) is above the tolerance; the check itself
# costs one more estimate per goal frequency and chain (the tests need at most one, `column_grid`)
const GRID_CHECKS = 3

# highest degree of the rotating chains in the goal of the adapted grid: longer chains give nearly the same grids at
# several times the cost of the estimate (Note: dedicated solves can go beyond this value, this only affects the grid adaptation)
const GRID_NMAX = 6

"""
    PEAKS

Per output folder and kind of chain (order m and sign of the spin; (-1, 0) without rotation): the frequency and size of
the largest |Im k| among the responses of the latest call, extra goal frequencies of the next call's grid.
"""
const PEAKS = Dict{String,Dict{Tuple{Int,Int},NTuple{2,Float64}}}()
const PEAKS_LOCK = ReentrantLock()

# record the response k at σ of `chain` for the grid goal of the next call of the output folder of `o`
function record_peak!(o, σ::Real, chain, k::Number)
    hasproperty(o, :outpath) || return nothing
    kind = chain === nothing ? (-1, 0) : (chain.m, Int(sign(chain.Ω)))
    a = abs(imag(k))
    lock(PEAKS_LOCK) do
        d = get!(() -> Dict{Tuple{Int,Int},NTuple{2,Float64}}(), PEAKS, String(o.outpath))
        (haskey(d, kind) && d[kind][2] >= a) || (d[kind] = (Float64(σ), a))
    end
    return nothing
end

"""
    goal_frequencies(σs, peaks=[]) -> Vector{Float64}

Frequencies of the grid goal: up to five spread over |σs| (log-spaced, one per decade, from the lowest dynamic
frequency, at most 1 rad/s), and the `peaks` inside that range unless within 2 % of another; `STATIC_SIGMA`, the
frequency of the static solve, when no frequency is dynamic. Near a resonance Im k
changes by the error of the resonance frequency times the quality factor, so a forcing frequency there needs its own
goal.
"""
function goal_frequencies(σs, peaks = Float64[])
    w = sort(unique(abs.(σs[abs.(σs) .>= STATIC_SIGMA])))
    isempty(w) && (w = [STATIC_SIGMA])                      # no dynamic frequency: the static solve
    lo = min(w[1], 1.0); hi = clamp(w[end], lo, 1.0)
    nb = hi / lo < 10 ? (hi > lo ? 2 : 1) : clamp(ceil(Int, log10(hi / lo)) + 1, 2, 5)
    band = nb == 1 ? [lo] : collect(exp.(range(log(lo), log(hi), length = nb)))
    for f in sort(collect(peaks))
        (lo <= f <= hi && all(b -> abs(f / b - 1) > 0.02, band)) && push!(band, f)
    end
    return sort(band)
end

"""
    grid_chains(axial, n_max; full=true) -> tuple

Chains of degrees the grid is adapted for: degree 2 without rotation (`nothing`), and in a body rotating at `axial`
[rad/s] also the degree-2 chains of m = 2 (both signs of the spin) and m = 0 up to degree min(`n_max`, `GRID_NMAX`).
"""
function grid_chains(axial::Real, n_max::Int; full::Bool = true)
    (axial == 0 || n_max < 2) && return (nothing,)
    ch(m, g) = rotating_chain(2, m, min(n_max, GRID_NMAX); Ω = g * axial, full = full)
    return (nothing, ch(2, 1), ch(2, -1), ch(0, 1))
end


# profile knots strictly inside the inviscid pieces of the face specification fs [m]: the buoyancy frequency of the
# profile jumps there, and with it the derivative of the solution, so a cell across one converges slowly
inviscid_knots(fs) = Float64[x for x in fs.material.p.knots
                             if any(P -> P.cls === :inviscid && P.lo < x < P.hi, fs.pieces)]

"""
    singular_points(fs) -> Vector{Float64}

Radii [m] inside the pieces of `fs` that every grid keeps as nodes: where the coefficients of the motion jump (the
profile knots inside inviscid pieces, whose buoyancy frequency is in the matrix) and where a fast scale vanishes (the
zeros of N² inside them, `inviscid_zeros`). The class boundaries and steps are piece ends already. A new class adds
its own here.
"""
singular_points(fs) = vcat(inviscid_knots(fs), [z.r0 for z in inviscid_zeros(fs)])

"""
    column_grid(p, o, σs) -> Vector{Float64}

Node radii for this call: the grid adapted to `o.grid_tol` for the degree-2 response (`adapt_nodes`, goals |k|, Im k and
the total heating) of the chains `o.grid_chains` at the frequencies of `goal_frequencies`: up to five spread over |σs|
and the peaks of |Im k| of the latest call of the output folder (`PEAKS`); with static modes only, `STATIC_SIGMA`
without rotation, or no grid for a column that relaxes (`relaxes_static`). With `o.grid_edges` the interior layer edges
stay nodes; without, a cell across an edge is split by its heating densities (`layer_heating`). The profile knots inside
inviscid pieces are always nodes, and so are the zeros of N² inside them (`singular_points`). The
first call of an output folder runs three passes from a coarse grid (`coarse_start`), the first two without rotation;
later calls one pass from the previous grid (the interior changes little between steps). The grid of the last pass is
estimated again and refined while its error is above the tolerance, at most `GRID_CHECKS` times; the log gives the
estimated error of the returned grid. The kink test of `test_veitchii` at `grid_tol` 1e-5 and the 22 single goals of
the mush test state from 1e-2 to 3e-12 rad/s need at most one. The bound keeps a grid whose estimate does not fall
from growing without end: with the bulk modulus of its melt-rich layers set to 47 to 94 Pa (a compression scale
K/(ρg) of 1 to 2 mm), the mush state at 1e-10 rad/s and `grid_tol` 1e-5 estimates 1.1e-5 to 5.3e-5 over 12 checks
of 1 to 34 nodes each.
"""
function column_grid(p, o, σs)
    # grids are cached per output folder
    key = String(o.outpath)
    # goal frequencies, with the peaks of the latest call (taken here, so that this call records its own)
    peaks = lock(PEAKS_LOCK) do
        d = pop!(PEAKS, key, nothing)
        d === nothing ? Float64[] : [v[1] for v in values(d)]
    end
    band = goal_frequencies(σs, peaks)
    # check if there is a previous grid
    prev = lock(() -> get(GRIDS, key, nothing), GRIDS_LOCK)
    # auto fluid pieces: the viscous ones per goal frequency, promoted pass by pass (`promote_forms!`)
    forms = Dict{Float64,Vector{Float64}}()
    mk(ω; viscous = ()) = face_spec_at(ω, p, o; viscous = viscous)
    # static modes only: the equilibrium tide of a relaxing column uses no grid (not kept), any other column is solved
    # at STATIC_SIGMA without rotation
    static = all(s -> abs(s) < STATIC_SIGMA, σs)
    static && relaxes_static(o) && return coarse_start(mk(STATIC_SIGMA).pieces)
    # the layer edges stay nodes if the user asks (the inviscid knots and zeros of N² always do, `adapt_nodes`)
    keep = o.grid_edges ? Float64.(p.r[2:end-1]) : Float64[]
    # adapt the grid to the band of frequencies, with three passes for a new folder and one pass from the previous grid;
    # the rotating chains join on the last pass, when the grid is near its size; the result is checked (GRID_CHECKS)
    adapt(start, passes, chains, checks) = adapt_nodes(mk, band; tol = o.grid_tol, passes = passes, start = start,
                                                       keep = keep, chains = chains, cell_rule = o.cell_rule,
                                                       checks = checks, forms = forms)
    first_grid() = first(adapt(coarse_start(mk(band[1]).pieces), 2, (nothing,), 0))
    t = @elapsed (radii, _, err) = adapt(prev === nothing ? first_grid() : prev, 1, static ? (nothing,) : o.grid_chains,
                                         GRID_CHECKS)
    lock(() -> (GRIDS[key] = radii), GRIDS_LOCK)
    lock(() -> (FORMS[key] = Dict(ω => get(forms, ω, Float64[]) for ω in band)), FORMS_LOCK)
    @info @sprintf("Veitchii grid: %d nodes (tolerance %.0e, estimated error %.1e, %d frequencies, %s) in %.2f s",
                   length(radii), o.grid_tol, err, length(band),
                   prev === nothing ? "3 passes" : "1 pass from the previous grid", t)
    err > o.grid_tol && @warn @sprintf("Veitchii grid: estimated error %.1e above the tolerance %.0e after %d checks",
                                       err, o.grid_tol, GRID_CHECKS)
    return radii
end
