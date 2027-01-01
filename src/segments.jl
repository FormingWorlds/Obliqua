# Segments of the interior and their models (included in module Obliqua). Each phase (solid, mush, fluid) is assigned a
# model by module_solid / module_mushy / module_fluid. Neighbouring segments whose phases share one model are merged into
# a single segment when that model can solve several phases in one call (`spans`). Every segment is then solved over the
# tidal spectrum with its model (solve_segments; threads and tables: driver.jl), and the segments are stacked into the
# Love number of the planet (stack_segments!, passivity_clamp!).

"""
    MODEL_INFO

What each model can do: 
- `phases`  it can be assigned to, 
- `spans`   whether one call may cover several neighbouring phases,
- `maps`    whether it returns angular heating maps,
- `threads` whether its frequencies may run on several threads, 
- `tables`  whether it has a smooth frequency response and table driver. 

"none" returns zero Love numbers.
"""
const MODEL_INFO = Dict(
    "none"                => (phases = ("solid", "mush", "fluid"), spans = false, maps = false, threads = true, tables = false),
    "solid0d"             => (phases = ("solid",),                 spans = false, maps = false, threads = true, tables = false),
    "solid1d"             => (phases = ("solid",),                 spans = false, maps = false, threads = true, tables = false),
    "solid1d-relax"       => (phases = ("solid",),                 spans = false, maps = true,  threads = true, tables = false),
    "solid1d-mush"        => (phases = ("solid", "mush"),          spans = true,  maps = false, threads = true, tables = false),
    "solid1d-mush-relax"  => (phases = ("solid", "mush"),          spans = true,  maps = true,  threads = true, tables = false),
    "solid1d-equil-relax" => (phases = ("solid",),                 spans = false, maps = false, threads = true, tables = false),
    "fluid0d"             => (phases = ("fluid",),                 spans = false, maps = false, threads = true, tables = false),
    "fluid1d"             => (phases = ("fluid",),                 spans = false, maps = true,  threads = true, tables = false),
    "fluid1d-relax"       => (phases = ("solid", "mush", "fluid"), spans = true,  maps = true,  threads = true, tables = true),
    "interp"              => (phases = ("mush",),                  spans = false, maps = false, threads = true, tables = false),
    "veitchii"            => (phases = ("solid", "mush", "fluid"), spans = true,  maps = false, threads = true, tables = true),
)

"""
    MODEL_INPUTS

Profiles of `run_tides` that each model reads when it is the only model configured. Every model reads `rho` (the
heating profile is returned per unit mass) and `radius`. A model ignores the other profiles, so they may hold zeros,
unless an interface of the configuration sorts the layers by them (viscosity, porosity or permeability). `fluid1d`
takes the melt viscosity from `visc_l` in the configuration, and `interp` spreads the heating of its neighbouring
segments. The table of inputs in the documentation is rendered from this list, and `test_model_inputs.jl` checks every
entry.
"""
const MODEL_INPUTS = Dict(
    "solid0d"             => (:rho, :radius, :visc, :shear),
    "solid1d"             => (:rho, :radius, :visc, :bulk_visc, :shear, :bulk),
    "solid1d-relax"       => (:rho, :radius, :visc, :bulk_visc, :shear, :bulk),
    "solid1d-mush"        => (:rho, :rho_liq, :radius, :visc, :bulk_visc, :shear, :bulk, :bulkd, :bulk_liq, :phi, :perm),
    "solid1d-mush-relax"  => (:rho, :rho_liq, :radius, :visc, :bulk_visc, :shear, :bulk, :bulkd, :bulk_liq, :phi, :perm),
    "solid1d-equil-relax" => (:rho, :radius),
    "fluid0d"             => (:rho, :radius),
    "fluid1d"             => (:rho, :radius),
    "fluid1d-relax"       => (:rho, :rho_liq, :radius, :visc, :bulk_visc, :shear, :bulk, :bulkd, :bulk_liq, :phi, :perm),
    "interp"              => (:rho, :radius),
)

# models that solve the whole column, core to surface
const WHOLE_COLUMN_MODELS = ("fluid1d-relax", "veitchii")

# models solved with two-phase (drained frame, Biot) moduli
const TWO_PHASE_MODELS = ("solid1d-mush", "solid1d-mush-relax", "fluid1d-relax", "veitchii")


"""
    phase_model(phase, c) -> String

Model assigned to a phase label by the configuration `c` ("none" when the module is not set).
"""
function phase_model(phase::AbstractString, c)
    m = phase == "solid" ? c.module_solid : phase == "mush" ? c.module_mushy : phase == "fluid" ? c.module_fluid :
        throw(ArgumentError("phase_model: unknown phase $phase"))
    return m === nothing ? "none" : String(m)
end


"""
    assign_segments(is_seg, segments, c) -> (is_seg, segments, models)

Model of every segment from its phase, with neighbouring segments merged when they share a model that `spans` phases.
A merged segment is labelled by its phases joined with "+", bottom first (e.g. "solid+mush"). Checks that every model
may be assigned to its phase, that the whole-column models cover the whole column, and that a two-phase mush segment starts
at the core.
"""
function assign_segments(is_seg::Vector{Tuple{Int,Int}}, segments::Vector{String}, c)
    out_seg, out_lbl, out_mod = Tuple{Int,Int}[], String[], String[]
    for (k, (seg, lbl)) in enumerate(zip(is_seg, segments))
        # Get the model for the current segment
        model = phase_model(lbl, c)
        # Check that the model is compatible with the phase
        info = get(MODEL_INFO, model, nothing)
        info === nothing && throw(ArgumentError("No compatible $lbl tides module: $model."))
        # Check that the model can be assigned to the phase
        lbl in info.phases || throw(ArgumentError("Model $model cannot be assigned to $lbl layers"))
        # Merge with the previous segment if the model is the same and it spans phases
        if k > 1 && out_mod[end] == model && info.spans
            # same spanning model as the segment below: extend it
            out_seg[end] = (out_seg[end][1], seg[2])
            out_lbl[end] = out_lbl[end] * "+" * lbl
        else
            push!(out_seg, seg); push!(out_lbl, lbl); push!(out_mod, model)
        end
    end
    # Check that the whole-column models cover the whole column
    for m in WHOLE_COLUMN_MODELS
        if m in out_mod && length(out_seg) != 1
            throw(ArgumentError("$m solves the whole column: set module_solid, module_mushy and module_fluid to $m, or
                                 interfaces that make the whole column one phase (got $(out_lbl))."))
        end
    end
    # These models start at the core: on a mush above a segment with another model they would miss the mass and the
    # stiffness of everything below
    for (seg, lbl, m) in zip(out_seg, out_lbl, out_mod)
        if m in ("solid1d-mush", "solid1d-mush-relax") && startswith(lbl, "mush") && seg[1] > 1
            throw(ArgumentError("module_mushy = $m needs the same model in the solid below the mush: set module_solid to $m, " *
                                "or module_mushy to interp or none (got segments $(out_lbl) with models $(out_mod))."))
        end
    end
    return out_seg, out_lbl, out_mod
end


"""
    get_layers(r, phase; min_frac=0.02)

Segments of an interior from its layer phase codes `phase` (1 solid, 0 mush, 2 fluid; `interior.classify_layers`),
with thin segments smoothed away.

# Arguments
- `r::Array{prec,1}`                : Layer boundaries, from core to surface.
- `phase::Vector{Int}`              : Phase code per layer.

# Keyword Arguments
- `min_frac::Float64=0.02`          : Minimal segment thickness, as a fraction of the mantle, before smoothing.

# Returns
- `mask_s::Vector{Bool}`            : Solid region mask.
- `mask_l::Vector{Bool}`            : Fluid region mask.
- `mask_c::Vector{Bool}`            : Mush region mask.
- `is_seg::Vector{Tuple{Int,Int}}`  : Segment [start, stop] index array.
- `segments::Vector{String}`        : Segment phase array.

# Smoothing behaviour
Two passes are applied to `phase_prf` before segments are finalised, and
repeated to a fixed point (segment count only ever decreases, so this always
terminates):

1. **Interior islands**: a segment strictly between two neighbours of the
*same* phase (a "sandwich"), and thinner than `min_frac`, is absorbed into
that surrounding phase. Phase-agnostic: applies equally to a thin solid/mush
sliver in fluid, or a thin fluid sliver between two solid/mush segments.
2. **Edge layers**: a segment touching the CMB (r[1]) or the surface (r[end])
that is thinner than `min_frac` is absorbed into its single neighbour,
but *only* if that neighbour is itself "substantial" (thickness/H ≥
min_frac). This is the CMB-touching residual-melt-layer case: a thin
fluid sliver sitting directly on the core, next to a thick solid/mush
layer, gets folded into the solid/mush segment once the latter is no
longer negligible. If the neighbour is also thin (e.g. early in
crystallisation, before the solid/mush layer has grown past threshold),
no merge happens yet; pass 1 handles that regime instead.
Exception: a liquid layer touching the surface is never merged, however
thin. The residual magma ocean stays a fluid segment (fluid model with drag)
instead of being solved as a skeleton-free porous solid, which gives
non-passive Love numbers. A thin solid or mush surface layer is still merged.
"""
function get_layers(r::Array{prec,1},
                    phase::Vector{Int};
                    min_frac::Float64=0.02
                    )::Tuple{Vector{Bool},Vector{Bool},Vector{Bool},Vector{Tuple{Int,Int}},Vector{String}}

    # total mantle thickness
    H = r[end] - r[1]
    N = length(r) - 1 # subtract CMB layer
    length(phase) == N || throw(ArgumentError("get_layers: $(length(phase)) phase codes for $N layers"))

    # phase encoding: 0 = mush / other, 1 = solid, 2 = liquid
    phase_prf = copy(phase)

    # masks for liquid and solid regions (updated after the smoothing)
    mask_l = phase_prf .== 2
    mask_s = phase_prf .== 1

    # ---- helper: contiguous same-phase runs of phase_prf[1:N] ----
    # NOTE: this mirrors the segment-building loop further below (i <= N,
    # no extra increment after the inner while). The original smoothing loop
    # used `i < N` plus a stray `i += 1` after the inner while, which
    # (a) never visits index N as a segment start, and (b) skips the first
    # index of every segment after the first when reading it back for a
    # neighbour-phase comparison. Both are fixed here.
    function segment_bounds(pf::Vector{Int})
        segs = Vector{Tuple{Int,Int}}()
        j = 1
        while j <= N
            pj = pf[j]
            j_start = j
            while j <= N && pf[j] == pj
                j += 1
            end
            push!(segs, (j_start, j - 1))
        end
        return segs
    end

    # ---- smooth phase profile, to a fixed point ----
    # Bounded above by N: each sweep that changes anything strictly reduces
    # the segment count, which is bounded below by 1, so this cannot loop
    # more than (initial segment count - 1) times. N is a safe, non-arbitrary
    # cap; if it's ever hit without convergence something upstream broke the
    # monotonic-decrease assumption, so warn rather than fail silently.
    converged = false
    for _ in 1:N
        changed = false

        # --- Pass 1: interior islands (sandwich) ---
        segs = segment_bounds(phase_prf)
        for idx in 1:length(segs)
            i_start, i_end = segs[idx]
            if idx > 1 && idx < length(segs)
                p = phase_prf[i_start]
                p_below = phase_prf[segs[idx-1][1]]
                p_above = phase_prf[segs[idx+1][1]]
                if p_below == p_above && p_below != p
                    dr = r[i_end+1] - r[i_start]
                    if dr / H < min_frac
                        phase_prf[i_start:i_end] .= p_below
                        changed = true
                    end
                end
            end
        end

        # --- Pass 2: edge layers (CMB and surface) ---
        segs = segment_bounds(phase_prf)
        if length(segs) > 1
            # bottom (CMB-touching) segment
            i_start, i_end = segs[1]
            i_start2, i_end2 = segs[2]
            p = phase_prf[i_start]
            p_nb = phase_prf[i_start2]
            dr = r[i_end+1] - r[i_start]
            dr_nb = r[i_end2+1] - r[i_start2]
            if p != p_nb && dr / H < min_frac && dr_nb / H >= min_frac
                phase_prf[i_start:i_end] .= p_nb
                changed = true
            end

            # re-fetch: the bottom merge above may have changed segment count
            segs = segment_bounds(phase_prf)
            if length(segs) > 1
                i_start, i_end = segs[end]
                i_start2, i_end2 = segs[end-1]
                p = phase_prf[i_start]
                p_nb = phase_prf[i_start2]
                dr = r[i_end+1] - r[i_start]
                dr_nb = r[i_end2+1] - r[i_start2]
                # A liquid layer at the surface is never folded into the solid/mush below, however thin: the
                # poroelastic solid solver has no valid representation of a near-inviscid liquid without a skeleton
                # (phi > phi_crit, K_d = 0) and returns non-passive Love numbers for it. It stays a fluid segment.
                if p != p_nb && p != 2 && dr / H < min_frac && dr_nb / H >= min_frac
                    phase_prf[i_start:i_end] .= p_nb
                    changed = true
                end
            end
        end

        if !changed
            converged = true
            break
        end
    end
    converged || @warn "get_layers: phase-profile smoothing did not converge within N sweeps; check for an unexpected oscillation."

    # update masks
    mask_s .= phase_prf .== 1
    mask_l .= phase_prf .== 2

    # build segments + bottom mask
    segments = String[]
    mask_c = falses(length(r))

    # build boundary indices array
    is_seg = Vector{Tuple{Int,Int}}()

    i = 1
    while i <= N
        p = phase_prf[i]

        # mark bottom of this
        if i > 1
            mask_c[i-1] = true # "bottom" radius is r[i-1]
        end

        i_start = i

        # step forward through this segment
        while i <= N && phase_prf[i] == p
            i += 1
        end

        i_end = i - 1

        # store boundary indices
        push!(is_seg, (i_start, i_end))

        # store segments
        push!(segments,
            p == 1 ? "solid" :
            p == 2 ? "fluid" :
                    "mush"
        )
    end

    return mask_s, mask_l, mask_c, is_seg, segments
end


"""
    uses_two_phase(c) -> Bool

Whether any configured model needs the two-phase moduli (elastic grain, viscoelastic drained frame, Biot coefficient).
"""
uses_two_phase(c) = any(m -> m !== nothing && m in TWO_PHASE_MODELS, (c.module_solid, c.module_mushy, c.module_fluid))


"""
    tables_on(model, c, spec) -> Bool

Whether `model` is solved through frequency tables. Tables need the Hansen weights of the PROTEUS sums and radial
profiles (`store_3D = false`).
"""
function tables_on(model, c, spec)
    MODEL_INFO[model].tables || return false
    (c.store_3D || length(spec.X_hansen) != length(spec.σ_range)) && return false
    return c.tables === :auto ? model == "veitchii" : c.tables
end


"""
    spectrum_path(model, c, spec) -> Bool

Whether `model` solves all modes of a segment in one call (`solve_spectrum_segment!`): Veitchii always (with or without
tables), the other models when their tables are on.
"""
spectrum_path(model, c, spec) = model == "veitchii" || tables_on(model, c, spec)


"""
    solve_spectrum_segment!(out, s, spec, p, b, mod, c)

Solve segment `s` over the whole spectrum `spec` (nmk, σ, X_hansen, ecc, axial) in one call (`solve_spectrum!`), with
frequency tables when `tables_on`: Love numbers into `out.kT` (no load Love number), heating per unit forcing into
`out.prf`, and the channels (shear, bulk, Darcy, drag) into the one-cell maps `out.mμ`, `out.mκ`, `out.ml`, `out.md`.
The cap on the Love numbers (cap_LN) and the energy rescaling (enforce_ec) are applied per mode inside `solve_spectrum!`.
"""
function solve_spectrum_segment!(out, s, spec, p, b, mod, c)
    c.store_3D && throw(ArgumentError("$(s.model) through solve_spectrum! returns radial channel profiles only: set store_3D = false"))
    size(out.mμ, 2) == 1 || throw(ArgumentError("$(s.model) through solve_spectrum! needs one-cell maps (no map-producing model alongside)"))
    
    # requested modes and frequencies
    nmk, σ_range = spec.nmk, spec.σ_range
    Nσ, Nl = length(σ_range), s.i_end - s.i_start + 1

    # response function for this model
    rot = s.model == "veitchii" && c.veitchii.coriolis !== :none && get(spec, :axial, 0.0) != 0
    resp = s.model == "veitchii" ? veitchii_response(p, b, mod, c, σ_range; axial = rot ? spec.axial : 0.0,
                                                     gas = get(spec, :gas, nothing)) :
           s.model == "fluid1d-relax" ? fluid1d_relax_response(s, p, b, mod, c) :
           throw(ArgumentError("solve_spectrum_segment!: no table response for $(s.model)"))
    
    # initiate the spectrum
    k_mode = zeros(ComplexF64, Nσ)
    prf_mode = zeros(Float64, Nσ, Nl)
    ch_mode = zeros(Float64, Nσ, 4, Nl)
    i0, i1 = s.i_start, s.i_end
    # solve the spectrum
    so = (tables = tables_on(s.model, c, spec), rtol_k = c.table_rtol_k, rtol_h = c.table_rtol_h, dx0 = c.table_dx0,
          prior = c.table_prior, enforce_ec = c.enforce_ec, cap_LN = c.cap_LN, key = c.outpath, model = s.model,
          rot = rot)
    # chain length per frequency class: the slow edge at the weakest drag of any layer
    if rot && c.veitchii.auto_length
        σt = filter(>(0), vec(layer_drag([0.0], p, c).σt))
        σR = isempty(σt) ? 0.0 : minimum(σt)
        so = merge(so, (classify = σ -> Veitchii.degree_class(σ, spec.axial, σR),))
    end
    solve_spectrum!(k_mode, prf_mode, ch_mode, resp, nmk, σ_range, spec.X_hansen, spec.ecc, Float64.(b.dv[i0:i1]),
                    Float64(b.R), so)
    # the thermal tide of the stellar heating on the same grid (Veitchii with the gas piece only)
    th = get(spec, :thermal, nothing)
    if s.model == "veitchii" && th !== nothing
        th.Φ .= thermal_modes(resp, nmk, σ_range, spec.ecc, th.heat; rot = rot)
    end
    s.model == "veitchii" && Veitchii.free_work!()

    # store the results in the output arrays
    iseg = s.iseg
    for i in 1:Nσ
        out.kT[i, iseg] = k_mode[i]
        out.kL[i, iseg] = 0.0
        out.prf[i, i0:i1] .= prf_mode[i, :]
        for (M, j) in ((out.mμ, 1), (out.mκ, 2), (out.ml, 3), (out.md, 4))
            M[i, 1, 1, i0:i1] .= ch_mode[i, j, :]
        end
    end
end


"""
    veitchii_response(p, b, mod, c, σ_range; axial=0.0) -> resp(n, σ; m, g)

Response of the Veitchii column to a unit degree-n forcing at σ >= 0, on the grid adapted for this call (from the
previous call's grid). With a spin `axial` [rad/s] (0: no rotation) and a given order m, the column carries the
rotating chain of (n, m) up to degree L (default `c.veitchii.n_max`), spinning at g * axial (`solve_spectrum!` passes
g = -1 for σ < 0, and L per frequency class with `n_max = "auto"`). `gas` (`gas_setup`) puts the atmosphere on top of
every column solved; the grid of the interior is adapted without it. With `heating` (a function from the degrees of
the chain to the heating of `face_solve`) the response is the potential Φ_J of the heating alone
(`Veitchii.heated_response`).
"""
function veitchii_response(p, b, mod, c, σ_range; axial::Float64 = 0.0, gas = nothing)
    moduli(ω) = moduli_at(ω, p, c, mod)
    # parameters for the column solver
    pv = (r = p.r, ρ = p.ρ, ρl = p.ρl, η = p.η, ϕ = p.ϕ, K = p.K, κl = p.κl_prf, m_core = b.m_core, ρ_core = b.ρ_core,
          R = b.R, dv = b.dv)
    # Veitchii specific config for the column solver
    v = c.veitchii
    full = v.coriolis === :full
    # optional parameters for the column solver
    ov = (moduli = moduli, visc_l = Float64(c.visc_l), cell_rule = :slaved, grid_tol = v.grid_tol,
          grid_edges = v.grid_edges, grid_chains = Veitchii.grid_chains(axial, v.n_max; full = full), outpath = c.outpath,
          kw = (dr_min = Int(c.dr_min), dr_max = Int(c.dr_max), core = String(something(c.core, "liquid")),
                inertial_terms = true_if_true(c.inertial_terms), porosity_thresh = Float64(c.porosity_thresh),
                slip = c.fluid_slip, pores = c.fluid_pores, visc_fluid = c.visc_fluid,
                fluid_criterion = c.fluid_criterion, profile = v.profile, fluid_class = v.fluid_class,
                buried_class = v.buried_class, seed = c.core_props == "mantle", coriolis_off = v.coriolis_off))
    
    # obtain the accuracy based grid resolution for the column solver
    radii = Veitchii.column_grid(pv, ov, σ_range)
    gas === nothing || (ov = merge(ov, (gas = gas,)))

    # Coriolis coupling: the chain of degrees of one forced mode
    chain(n, m, g, L) = m < 0 || axial == 0 ? nothing : Veitchii.rotating_chain(n, m, L; Ω = g * axial, full = full)

    # return a function that solves the column at any degree-n and frequency σ, with the grid adapted for this call
    function resp(n, σ; m = -1, g = 1, L = v.n_max, heating = nothing)
        ch = chain(n, m, g, L)
        heating === nothing && return Veitchii.forced_response(σ, pv, ov, n, radii; chain = ch)
        return Veitchii.heated_response(σ, pv, ov, n, radii; chain = ch,
                                        heating = heating(ch === nothing ? [n] : ch.degrees))
    end
    return resp
end


"""
    fluid1d_relax_response(s, p, b, mod, c) -> resp(n, σ)

Response of fluid1d-relax (`run_fluid1d_relax`, the whole column) to a unit degree-n forcing at σ >= 0: the Love
number, the heating profile and its channels integrated over the sphere. Zero frequency gives the equilibrium tide, as
in `solve_mode!`. The closure and passivity checks are those of `run_fluid1d_relax` itself.
"""
function fluid1d_relax_response(s, p, b, mod, c)
    i0, i1 = s.i_start, s.i_end
    Nl = i1 - i0 + 1
    function resp(n, σ)
        mo = moduli_at(σ, p, c, mod)
        μc, κc = mo.μc[i0:i1], mo.κc[i0:i1]
        if abs(σ) < STATIC_SIGMA
            k, _ = run_solid1d_equil_relax(σ, s.ρ, s.r, s.g, s.η, μc, κc, b.R, b.m_core, b.ρ_core, mo.μ_core,
                                           mo.κ_core; dr_min=c.dr_min, dr_max=c.dr_max, n=n, m=n, core=c.core,
                                           optimize_scales=c.optimize_scales, patch=s.patch)
            return (k = ComplexF64(k), prf = zeros(Nl), ch = zeros(4, Nl), closure = 1.0, passive = true,
                    finite = isfinite(k))
        end
        # m only sets the angular pattern of the maps; their integrals over the sphere do not depend on it
        prf, Eμ, Eκ, El, Ed, k, _ = run_fluid1d_relax(
            σ, s.ρ, s.ρl, s.r, s.η, μc, κc, mo.κdc[i0:i1], mo.α[i0:i1], s.ϕ, s.K, p.κl_prf[i0:i1], b.R, b.m_core,
            b.ρ_core, mo.μ_core, mo.κ_core; dr_min=c.dr_min, dr_max=c.dr_max, n=n, m=n, core=c.core,
            inertial_terms=true_if_true(c.inertial_terms), visc_l=Float64(c.visc_l),
            porosity_thresh=Float64(c.porosity_thresh), sigma_R=Float64(c.sigma_R), visc_fluid=c.visc_fluid,
            n_sub=c.n_sub, fluid_criterion=c.fluid_criterion, slip=c.fluid_slip, pores=c.fluid_pores)
        ch = zeros(4, Nl)
        for (j, E) in enumerate((Eμ, Eκ, El, Ed))
            ch[j, :] .= vec(integrate_maps(reshape(E, 1, size(E)...))[1])
        end
        return (k = ComplexF64(k), prf = Float64.(prf), ch = ch, closure = 1.0, passive = true,
                finite = isfinite(k) && all(isfinite, prf))
    end
    return resp
end


# ---- solving the segments -----------------------------------------------------------------------------------------

"""
    segment_slices(p, b, mod, c, iseg, seg, is_seg, model) -> NamedTuple

Profiles, moduli and derived quantities of one segment: layer range, density ratio to the enclosed mean density
(fluid models), and whether a solid shell patch applies (solid_shell, a solid segment solved by solid1d-relax or
solid1d-mush-relax).
"""
function segment_slices(p, b, mod, c, iseg, seg, is_seg, model)
    i_start, i_end = is_seg[iseg]
    r_seg = p.r[i_start:i_end+1]
    ρ_seg = p.ρ[i_start:i_end]
    η_seg = p.η[i_start:i_end]

    # mean density of the segment over that of the enclosed sphere
    ρ_mean = length(ρ_seg) == 1 ? ρ_seg[1] : fluid0d.mean_rho(ρ_seg, r_seg)
    ρ_ratio = ρ_mean / fluid0d.enclosed_mean_rho(b.M_enc[i_end], p.r[i_end+1])

    # solid shell patch: a fluid-like (low viscosity) segment solved by a solid relax model
    # (solid_shell is read only for those two models; it is `nothing` when no configured model uses it)
    patch = (seg == "solid") && (model == "solid1d-relax" || model == "solid1d-mush-relax") && c.solid_shell &&
            !any(η_seg .> 1e17)

    return (iseg = iseg, seg = seg, model = model, i_start = i_start, i_end = i_end, r = r_seg, g = b.g[i_start:i_end],
            ρ = ρ_seg, ρl = p.ρl[i_start:i_end], η = η_seg, μc = mod.μc[i_start:i_end, :], κc = mod.κc[i_start:i_end, :],
            κdc = mod.κdc[i_start:i_end, :], ϕ = p.ϕ[i_start:i_end], α = mod.α[i_start:i_end, :],
            K = p.K[i_start:i_end], ρ_ratio = ρ_ratio, patch = patch)
end


"""
    solve_segments(segments, is_seg, models, spec, N_σ, p, b, mod, c) -> NamedTuple

Love numbers (tidal `kT`, load `kL`; frequency x segment), heating profiles (frequency x layer) and heating maps
(frequency x lat x lon x layer: shear, bulk, Darcy, friction, drag) of every segment and frequency (S4), each segment
solved by its model (`assign_segments`), with the optional Love number cap and energy rescaling. `spec` holds the
modes `nmk`, frequencies `σ_range`, Hansen coefficients `X_hansen` and the eccentricity `ecc`. The maps have the
angular grid of `constants.jl` only with store_3D or a model that returns maps (`MODEL_INFO`); otherwise one cell.
"""
function solve_segments(segments, is_seg, models, spec, N_σ, p, b, mod, c)
    nmk, σ_range = spec.nmk, spec.σ_range
    N_layers = p.N_layers
    # a model solved through tables returns radial channel profiles (one-cell maps)
    full_maps = c.store_3D || any(m -> MODEL_INFO[m].maps && !spectrum_path(m, c, spec), models)
    nlat, nlon = full_maps ? (length(0:res:180), length(0:res:360-0.001)) : (1, 1)
    out = (kT = zeros(ComplexF64, N_σ, length(segments)), kL = zeros(ComplexF64, N_σ, length(segments)),
           prf = zeros(Float64, N_σ, N_layers),
           mμ = zeros(Float64, N_σ, nlat, nlon, N_layers), mκ = zeros(Float64, N_σ, nlat, nlon, N_layers),
           ml = zeros(Float64, N_σ, nlat, nlon, N_layers), mf = zeros(Float64, N_σ, nlat, nlon, N_layers),
           md = zeros(Float64, N_σ, nlat, nlon, N_layers))

    efficiency_seg = c.efficiency   # Rayleigh drag efficiency, at the core only
    tally = zeros(2)                # the Love numbers cap_LN changed (`report_cap`)
    interp_previous = false         # the segment below is interp: its top is finished with this segment
    solve_idx, rep = distinct_modes(nmk, σ_range)

    # loop over segments
    for (iseg, seg) in pairs(segments)
        s = segment_slices(p, b, mod, c, iseg, seg, is_seg, models[iseg])
        eff = efficiency_seg

        # Veitchii and models with tables on solve all modes of the segment in one call (solve_spectrum!); the others
        # per distinct mode, on the Julia threads when the model allows, each writing only its own rows of `out`
        spectrum_model = spectrum_path(s.model, c, spec)
        # solve all modes at once
        spectrum_model && solve_spectrum_segment!(out, s, spec, p, b, mod, c)
        # solve each mode separately
        foreach_mode(spectrum_model ? Int[] : solve_idx; threaded=MODEL_INFO[s.model].threads) do iss
            n_i, m_i, _ = nmk[iss]
            σ = σ_range[iss]
            # zero forcing frequency: the solid1d variants give the equilibrium tide
            model = (abs(σ) < STATIC_SIGMA && occursin("solid1d", s.model)) ? "solid1d-equil-relax" : s.model
            if model == "interp"
                solve_interp_mode!(out, s, iss, σ, is_seg, b, c, n_i)
            else
                solve_mode!(model, out, s, iss, σ, n_i, m_i, eff, is_seg, p, b, mod, c)
            end
        end
        # repeated modes take the solution of their first occurrence
        for iss in 1:N_σ
            spectrum_model || rep[iss] == iss || copy_mode!(out, s, iss, rep[iss])
        end

        # cap the Love numbers if requested and finish the interp segment below with the heating at the bottom of this one
        for iss in 1:N_σ
            n_i = nmk[iss][1]
            σ = σ_range[iss]
            # cap this mode's Love numbers before the energy rescaling, the heating follows the capped tidal work
            if c.cap_LN
                out.kT[iss, iseg] = cap_heating!(out, iss, s.i_start:s.i_end, out.kT[iss, iseg], n_i; tally = tally)
                out.kL[iss, iseg] = cap_tallied!(tally, out.kL[iss, iseg], n_i)
            end

            # finish the interp mush segment below with the heating at the bottom of this one
            interp_previous && interp_upper!(out, s, iss, σ, n_i, is_seg, p, b, c; tally = tally)
        end

        # rescale the segment's heating to the tidal work of its Love numbers (spectrum models do it per mode)
        if c.enforce_ec && !spectrum_model && any(out.prf[:, s.i_start:s.i_end] .!= 0.0)
            i0, i1 = s.i_start, s.i_end
            ratio = @views enforce_energy_conservation!(out.prf[:, i0:i1], out.kT[:, iseg], σ_range, Float64(b.R),
                Float64.(b.dv[i0:i1]), nmk, out.mμ[:, :, :, i0:i1], out.mκ[:, :, :, i0:i1], out.ml[:, :, :, i0:i1],
                out.mf[:, :, :, i0:i1], out.md[:, :, :, i0:i1])
            report_rescale(ratio, @sprintf("%s (%s segment %d)", s.model, s.seg, iseg))
        end

        # the next segment's drag efficiency becomes 1 (no longer in contact with the core)
        efficiency_seg = 1.         # drag efficiency away from the core
        # the next segment's heating at its bottom finishes the current interp segment
        interp_previous = s.model == "interp" && N_σ > 0
    end
    report_cap(tally, 2 * N_σ * length(segments), "segments")
    return out
end


"""
    solve_mode!(model, out, s, iss, σ, n_i, m_i, efficiency_seg, is_seg, p, b, mod, c)

Solve frequency `iss` of segment `s` with `model`, writing Love numbers, heating profile and maps into `out`.
fluid1d takes the heating maps at the top of the segment below as its bottom boundary; fluid1d-relax solves the whole
column and gives the equilibrium tide at zero frequency.
"""
function solve_mode!(model, out, s, iss, σ, n_i, m_i, efficiency_seg, is_seg, p, b, mod, c)
    iseg, i0, i1 = s.iseg, s.i_start, s.i_end
    μc, κc = s.μc[:, iss], s.κc[:, iss]
    μ_core, κ_core = mod.μ_core[iss], mod.κ_core[iss]
    if model == "none"
        out.kT[iss, iseg], out.kL[iss, iseg] = 0., 0.

    # solid models
    elseif model == "solid0d"
        out.prf[iss, i0:i1], out.kT[iss, iseg], out.kL[iss, iseg] = run_solid0d(σ, μc, s.r, b.M_enc[i1], b.R; n=n_i)
    elseif model == "solid1d"
        out.prf[iss, i0:i1], out.kT[iss, iseg], out.kL[iss, iseg] = run_solid1d(
            σ, s.ρ, s.r, s.η, μc, κc, b.R, b.m_core, b.ρ_core, μ_core, κ_core;
            ncalc=c.ncalc, n=n_i, m=m_i, core=c.core, inertial_terms=c.inertial_terms,
            optimize_scales=c.optimize_scales)
    elseif model == "solid1d-relax"
        out.prf[iss, i0:i1], out.mμ[iss, :, :, i0:i1], out.mκ[iss, :, :, i0:i1],
        out.kT[iss, iseg], out.kL[iss, iseg] = run_solid1d_relax(
            σ, s.ρ, s.r, s.g, s.η, μc, κc, b.R, b.m_core, b.ρ_core, μ_core, κ_core;
            dr_min=c.dr_min, dr_max=c.dr_max, n=n_i, m=m_i, core=c.core, inertial_terms=c.inertial_terms,
            optimize_scales=c.optimize_scales, patch=s.patch)
    elseif model == "solid1d-mush"
        out.prf[iss, i0:i1], out.kT[iss, iseg], out.kL[iss, iseg] = run_solid1d_mush(
            σ, s.ρ, s.ρl, s.r, s.η, μc, κc, s.κdc[:, iss], s.ϕ, s.α[:, iss], s.K, b.R, b.m_core, b.ρ_core,
            μ_core, κ_core;
            ncalc=c.ncalc, n=n_i, m=m_i, core=c.core, inertial_terms=c.inertial_terms, visc_l=c.visc_l,
            bulk_liq=p.κl_prf[i0:i1], porosity_thresh=c.porosity_thresh,
            optimize_scales=c.optimize_scales)
    elseif model == "solid1d-mush-relax"
        out.prf[iss, i0:i1], out.mμ[iss, :, :, i0:i1], out.mκ[iss, :, :, i0:i1], out.ml[iss, :, :, i0:i1],
        out.kT[iss, iseg], out.kL[iss, iseg] = run_solid1d_mush_relax(
            σ, s.ρ, s.ρl, s.r, s.g, s.η, μc, κc, s.κdc[:, iss], s.ϕ, s.α[:, iss], s.K, b.R, b.m_core,
            b.ρ_core, μ_core, κ_core;
            dr_min=c.dr_min, dr_max=c.dr_max, n=n_i, m=m_i, core=c.core, inertial_terms=c.inertial_terms,
            visc_l=c.visc_l, bulk_liq=p.κl_prf[i0:i1], porosity_thresh=c.porosity_thresh,
            optimize_scales=c.optimize_scales, patch=s.patch)
    elseif model == "solid1d-equil-relax"
        # equilibrium (fully relaxed) tide, no heating
        out.kT[iss, iseg], out.kL[iss, iseg] = run_solid1d_equil_relax(
            σ, s.ρ, s.r, s.g, s.η, μc, κc, b.R, b.m_core, b.ρ_core, μ_core, κ_core;
            dr_min=c.dr_min, dr_max=c.dr_max, n=n_i, m=m_i, core=c.core,
            optimize_scales=c.optimize_scales, patch=s.patch)

    # fluid models
    elseif model == "fluid0d"
        out.prf[iss, i0:i1], out.kT[iss, iseg], out.kL[iss, iseg] = run_fluid0d(σ, s.ρ, s.r, s.ρ_ratio, b.R;
                                                          n=n_i, sigma_R=c.sigma_R, g_top=Float64(s.g[end]))
    elseif model == "fluid1d"
        # bottom heating maps: the top layer of the segment below, or zero at the core
        if iseg > 1
            _, i_ep = is_seg[iseg-1]
            P_b = [out.mμ[iss, :, :, i_ep], out.mκ[iss, :, :, i_ep], out.ml[iss, :, :, i_ep]]
        else
            P_b = [zeros(Float64, nlats, nlons) for _ in 1:3]
        end
        out.prf[iss, i0:i1], out.mμ[iss, :, :, i0:i1], out.mκ[iss, :, :, i0:i1], out.ml[iss, :, :, i0:i1],
        out.mf[iss, :, :, i0:i1], out.md[iss, :, :, i0:i1], out.kT[iss, iseg], out.kL[iss, iseg] = run_fluid1d(
            σ, s.ρ, s.r, s.η, s.ρ_ratio, P_b, b.R; n=n_i, sigma_R=c.sigma_R, sigma_inf=c.sigma_R_inf,
            sigma_R_prf=c.sigma_R_prf, H_R=c.H_R, efficiency=efficiency_seg, visc_l=c.visc_l,
            g_top=Float64(s.g[end]))
    elseif model == "fluid1d-relax"
        # whole column, core to surface; it classifies the layers itself (visc_fluid)
        if abs(σ) < STATIC_SIGMA
            # zero frequency: the equilibrium tide of the whole interior, no heating, no load Love number
            out.kT[iss, iseg], _ = run_solid1d_equil_relax(
                σ, s.ρ, s.r, s.g, s.η, μc, κc, b.R, b.m_core, b.ρ_core, μ_core, κ_core;
                dr_min=c.dr_min, dr_max=c.dr_max, n=n_i, m=m_i, core=c.core,
                optimize_scales=c.optimize_scales, patch=s.patch)
            out.kL[iss, iseg] = 0.0
        else
            out.prf[iss, i0:i1], out.mμ[iss, :, :, i0:i1], out.mκ[iss, :, :, i0:i1], out.ml[iss, :, :, i0:i1],
            out.md[iss, :, :, i0:i1], out.kT[iss, iseg], out.kL[iss, iseg] = run_fluid1d_relax(
                σ, s.ρ, s.ρl, s.r, s.η, μc, κc, s.κdc[:, iss], s.α[:, iss], s.ϕ, s.K,
                p.κl_prf[i0:i1], b.R, b.m_core, b.ρ_core, μ_core, κ_core;
                dr_min=c.dr_min, dr_max=c.dr_max, n=n_i, m=m_i, core=c.core,
                inertial_terms=true_if_true(c.inertial_terms), visc_l=Float64(c.visc_l),
                porosity_thresh=Float64(c.porosity_thresh), sigma_R=Float64(c.sigma_R), visc_fluid=c.visc_fluid,
                n_sub=c.n_sub, fluid_criterion=c.fluid_criterion, slip=c.fluid_slip, pores=c.fluid_pores)
        end
    else
        throw(ArgumentError("solve_mode!: unknown model $model"))
    end
end


"""
    cap_heating!(out, iss, cells, k, n; tally = zeros(2)) -> k_capped

Cap the tidal Love number `k` of degree `n` (`cap_lovenumber`, counted in `tally` for `report_cap`) and scale the
heating profile and maps of `cells` at frequency `iss` by Im k_capped / Im k, so that the heating stays the tidal work
of the Love number that is kept.
"""
function cap_heating!(out, iss, cells, k, n; tally = zeros(2))
    capped = cap_tallied!(tally, k, n)
    if imag(capped) != imag(k) && !iszero(imag(k))
        ratio = imag(capped) / imag(k)
        out.prf[iss, cells] .*= ratio
        for channel in (out.mμ, out.mκ, out.ml, out.mf, out.md)
            channel[iss, :, :, cells] .*= ratio
        end
    end
    return capped
end


"""
    solve_interp_mode!(out, s, iss, σ, is_seg, b, c, n_i)

Lower half of an interp mush segment at frequency `iss`: the heating interpolated up from the top of the segment
below. The upper half follows with the next segment (`interp_upper!`).
"""
function solve_interp_mode!(out, s, iss, σ, is_seg, b, c, n_i)
    iseg, i0, i1 = s.iseg, s.i_start, s.i_end
    if i0 > 1 && iseg > 1
        _, i_ep = is_seg[iseg-1]
        P_b = out.prf[iss, i_ep]   # heating at the top of the segment below
        out.prf[iss, i0:i1], out.kT[iss, iseg], out.kL[iss, iseg] = run_interp(
            σ, s.r, b.R, 0., P_b; n=n_i, t_width=c.t_width, b_width=c.b_width)
    end
end


"""
    interp_upper!(out, s, iss, σ, n_i, is_seg, p, b, c; tally = zeros(2))

Add the upper half of the interp mush segment below `s`: the heating interpolated down from the bottom layer of `s`,
and its Love number increments (capped again with cap_LN, counted in `tally` for `report_cap`).
"""
function interp_upper!(out, s, iss, σ, n_i, is_seg, p, b, c; tally = zeros(2))
    iseg = s.iseg
    P_t = out.prf[iss, s.i_start]   # heating in the bottom layer of this segment
    i_sp, i_ep = is_seg[iseg-1]
    Δprf, ΔkT, ΔkL = run_interp(σ, p.r[i_sp:i_ep+1], b.R, P_t, 0.; n=n_i, t_width=c.t_width, b_width=c.b_width)
    out.prf[iss, i_sp:i_ep] .+= Δprf
    out.kT[iss, iseg-1] += ΔkT
    out.kL[iss, iseg-1] += ΔkL
    # the increment can push the capped Love number back out of bounds
    if c.cap_LN
        out.kT[iss, iseg-1] = cap_heating!(out, iss, i_sp:i_ep, out.kT[iss, iseg-1], n_i; tally = tally)
        out.kL[iss, iseg-1] = cap_tallied!(tally, out.kL[iss, iseg-1], n_i)
    end
end


# ---- stacking the segments ----------------------------------------------------------------------------------------

"""
    stack_segments!(out, segments, is_seg, nmk, σ_range, N_σ) -> knms_total

Total Love number of the planet from the segment Love numbers, from the surface down (S5). A solid segment under a
fluid one is loaded by it: its heating and maps are scaled by the load distribution factor, and its tidal and load
Love numbers combine as kT + (1 + kL) k_above (`is_loaded`); other neighbours add their Love numbers. Out-of-range factors and
passivity violations fall back to the homogeneous incompressible load Love number kL = -2/3 (n - 1) kT.
"""
function stack_segments!(out, segments, is_seg, nmk, σ_range, N_σ)
    knms_T, knms_L = out.kT, out.kL
    knms_total = copy(knms_T[:, end])   # top segment
    for iseg in reverse(1:length(segments)-1)
        i_start, _ = is_seg[iseg]
        i_end_ini = last(is_seg[end])   # the loaded segment scales the whole stack above it
        load = is_loaded(segments[iseg], segments[iseg+1])

        # never reached with fluid1d-relax (one segment). In the mush phase the factor is negative for most modes of
        # a solid-fluid layering, so the fallback below is in regular use
        if load
            for i in 1:N_σ
                # load distribution factor (1e-40 avoids division by zero)
                knms_L_seg = knms_L[i, iseg]
                factor = 1 + (imag(knms_L_seg * knms_total[i])) / (imag(knms_T[i, iseg]) + imag(knms_total[i]) + 1e-40)

                if factor < 0. || factor > 1.1
                    # unstable load Love number near singular surface systems: use the homogeneous incompressible
                    # limit at this frequency, unclamped, so that heating and Im k2 stay consistent
                    n_i = nmk[i][1]
                    knms_L_seg = -2.0/3.0 * (n_i - 1) * knms_T[i, iseg]
                    factor_raw = factor
                    factor = 1 + (imag(knms_L_seg * knms_total[i])) / (imag(knms_T[i, iseg]) + imag(knms_total[i]) + 1e-40)
                    @warn "Load distribution factor out of range for frequency index $i and segment $iseg (factor=$factor_raw). Using the incompressible-homogeneous-sphere knms_L; recomputed factor=$factor." maxlog=10
                end

                knms_total_candidate = knms_T[i, iseg] + (1.0 + knms_L_seg) * knms_total[i]

                # passivity: -sign(σ) Im k2 >= 0 (a body cannot gain energy from the tide)
                if sign(σ_range[i]) * imag(knms_total_candidate) > 0
                    n_i = nmk[i][1]
                    knms_L_approx = -2.0/3.0 * (n_i - 1) * knms_T[i, iseg]
                    knms_total_candidate = knms_T[i, iseg] + (1.0 + knms_L_approx) * knms_total[i]
                    @warn "Passivity violated at frequency index $i, segment $iseg (sigma=$(σ_range[i])). Using the incompressible-homogeneous-sphere knms_L estimate for this frequency only." maxlog=10
                end
                # the heating of the loaded segment and the stack above it becomes the tidal work of the Love number
                # that is kept (the factor above unless a fallback replaced knms_L_seg or the candidate)
                if !iszero(σ_range[i])
                    work = imag(knms_T[i, iseg]) + imag(knms_total[i])
                    target = imag(knms_total_candidate)
                    if iszero(work) && !iszero(target)
                        throw(DomainError(work, "Cancelling segment powers cannot supply the loaded tidal work"))
                    end
                    factor = iszero(work) ? 1.0 : target / work
                end
                # scale the heating of the loaded segment and the ones above it
                out.prf[i, i_start:i_end_ini] .*= factor
                out.mμ[i, :, :, i_start:i_end_ini] .*= factor
                out.mκ[i, :, :, i_start:i_end_ini] .*= factor
                out.ml[i, :, :, i_start:i_end_ini] .*= factor
                out.mf[i, :, :, i_start:i_end_ini] .*= factor
                out.md[i, :, :, i_start:i_end_ini] .*= factor

                knms_total[i] = knms_total_candidate
            end
        else
            for i in 1:N_σ
                knms_total[i] = knms_T[i, iseg] + knms_total[i]
            end
        end
    end
    return knms_total
end


"""
    is_loaded(lower, upper) -> Bool

Whether segment `lower` is loaded by the fluid segment `upper` above it: `lower` contains solid and no fluid (a solid
or a merged solid+mush segment), `upper` is fluid.
"""
function is_loaded(lower::AbstractString, upper::AbstractString)
    phases = split(lower, "+")
    return "solid" in phases && !("fluid" in phases) && upper == "fluid"
end


"""
    check_lovenumbers(knms_total, nmk, σ_range)

Throw a `DomainError` if a total Love number is NaN or infinite. `nmk` holds the modes (n, m, s) and `σ_range` the
forcing frequencies [rad/s]. The power checks of the output do not see such a value at zero frequency.
"""
function check_lovenumbers(knms_total, nmk, σ_range)
    for (i, k) in enumerate(knms_total)
        isfinite(k) || throw(DomainError(k, "Love number in row $i, mode (n, m, s) = $(nmk[i]), is not finite at the forcing frequency $(σ_range[i]) rad/s"))
    end
end


"""
    passivity_clamp!(knms_total, σ_range, N_σ, heating=nothing)

Last resort after stacking (S5): a Love number that still violates passivity (sign(σ) Im k > 0) gets Im k = 0. With
`heating` (the `out` of `solve_segments`), the heating profile and maps of that frequency, and of a zero frequency, are
set to zero: there is no tidal work to dissipate.
"""
function passivity_clamp!(knms_total, σ_range, N_σ, heating=nothing)
    for i in 1:N_σ
        violates = sign(σ_range[i]) * imag(knms_total[i]) > 0
        if heating !== nothing && (violates || iszero(σ_range[i]))
            heating.prf[i, :] .= 0
            for channel in (heating.mμ, heating.mκ, heating.ml, heating.mf, heating.md)
                channel[i, :, :, :] .= 0
            end
        end
        if violates
            @warn "Passivity violated at frequency index $i after all segment combinations (Im(k2)=$(imag(knms_total[i])), sigma=$(σ_range[i])). Clamping to zero." maxlog=10
            knms_total[i] = precc(real(knms_total[i]), 0.0)
        end
    end
end
