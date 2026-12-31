# Interior profile of the column as a function of radius (included in module Veitchii).
#
# The layer values of the interior model are given at the layer centres. By default (`lim`) the profile is the limited
# profile of `common.limited_faces`: linear (log of the magnitude for viscosity, permeability, melt bulk modulus
# and the parts of the complex moduli) from each centre to the face values on both sides, so a step between
# uniform layers stays a step at their face and a smooth front moves continuously with the layer values; it does not
# depend on the input layer spacing for a stepped input. Otherwise the values are interpolated between centres, with
# steps at the faces marked in `step` (`profile = :layers`: a step at every face). That profile is evaluated here at any
# radius, so a solver can place its nodes where it needs them. Its derivative jumps at the layer centres and faces
# ("knots"); only the faces where its value jumps too are breakpoints (a node on each side, no cell across them).
#
# Material classes (fluid, mush, solid) follow the criteria of `column_spec`, evaluated on the continuous profile. Their
# boundaries are located by bisection and become breakpoints as well, so a class change always falls on a node.
#
# Gravity is G M(r) / r^2 with the enclosed mass of the interpolated density, integrated exactly (Gauss-Legendre, three
# points per knot interval; r^2 rho(r) is a cubic there).

"""
    LayerProfile

Frequency-independent interior profile: layer boundaries `rb`, centres `rc`, layer values at the centres, the knots of
the interpolation (`knots` = r_C, the centres inside (r_C, R), R) and the enclosed mass at the knots (`Mk`).
"""
struct LayerProfile
    rb::Vector{Float64}     # layer boundaries (N_l + 1), r_C = rb[1], R = rb[end]
    rc::Vector{Float64}     # layer centres (N_l)
    ρ::Vector{Float64}      # density [kg m^-3]
    η::Vector{Float64}      # shear viscosity [Pa s]
    ϕ::Vector{Float64}      # porosity [-]
    k::Vector{Float64}      # permeability [m^2]
    κl::Vector{Float64}     # melt bulk modulus [Pa]
    ρl::Vector{Float64}     # intrinsic melt density [kg m^-3]
    step::Vector{Bool}      # (N_l - 1) step at the face between centres j and j + 1 instead of interpolation
    m_core::Float64         # core mass [kg]
    knots::Vector{Float64}  # r_C, layer centres, step faces (every face with lim), R (strictly increasing)
    Mk::Vector{Float64}     # enclosed mass at the knots [kg]
    lim::Bool               # limited profile (common.limited_faces) instead of interpolation
    F::NTuple{6,NTuple{2,Vector{Float64}}}  # face values (L, R) of ρ, η, ϕ, k, κl, ρl with lim
    θ::Vector{Float64}      # (N_l - 1) closure fraction of every face with lim (common.face_closure), also for the moduli
end

const GL3_X = (-sqrt(3 / 5), 0.0, sqrt(3 / 5))
const GL3_W = (5 / 9, 8 / 9, 5 / 9)

"""
    layer_profile(r, ρ, η, ϕ, k, κl, m_core; step=nothing, lim=false, ρl=ρ) -> LayerProfile

Profile of the interior layers with boundaries `r` (N_l + 1) and values per layer; `step`
(N_l - 1) marks the faces where the interpolated profile steps (none by default); `lim`: the limited profile
(`common.limited_faces`) instead, with every face a knot. `ρl`: the intrinsic melt density per layer [kg m^-3]
(equal phase densities by default), interpolated as ρ.
"""
function layer_profile(r::AbstractVector, ρ::AbstractVector, η::AbstractVector, ϕ::AbstractVector,
                       k::AbstractVector, κl::AbstractVector, m_core::Real; step = nothing,
                       lim::Bool = false, ρl::AbstractVector = ρ)
    Nl = length(ρ)
    check_arg(length(r) == Nl + 1, "layer_profile: r needs length(ρ) + 1 boundaries")
    check_arg(all(diff(r) .> 0), "layer_profile: layer boundaries must increase")
    for (name, v) in (("η", η), ("ϕ", ϕ), ("k", k), ("κl", κl), ("ρl", ρl))
        check_arg(length(v) == Nl, "layer_profile: $name needs one value per layer")
    end
    st = step === nothing ? fill(false, max(Nl - 1, 0)) : Vector{Bool}(step)
    check_arg(length(st) == max(Nl - 1, 0), "layer_profile: step needs one value per interior face")
    rb = Vector{Float64}(r); rc = 0.5 .* (rb[1:end-1] .+ rb[2:end])
    # step faces are knots (exact mass); with lim every face
    knots = sort(vcat(rb[1], rc, rb[2:end-1][lim ? fill(true, length(st)) : st], rb[end]))
    vals = (Float64.(ρ), Float64.(η), Float64.(ϕ), Float64.(k), Float64.(κl), Float64.(ρl))
    nf = max(Nl - 1, 0)
    lgs = (false, true, false, true, true, false)
    θ = lim ? face_closure(rc, vals, lgs) : zeros(nf)
    F = Tuple(lim ? limited_faces(rc, rb, v, lg, θ) : (zeros(nf), zeros(nf)) for (v, lg) in zip(vals, lgs))
    p0 = LayerProfile(rb, rc, vals..., st, Float64(m_core), knots, zeros(length(knots)), lim, F, θ)
    Mk = similar(knots); Mk[1] = p0.m_core                  # enclosed mass at the knots, shell by shell
    for j in 1:length(knots)-1
        Mk[j+1] = Mk[j] + shell_mass(p0, knots[j], knots[j+1])
    end
    return LayerProfile(rb, rc, vals..., st, Float64(m_core), knots, Mk, lim, F, θ)
end

"""Layer of radius x for the limited profile (on a face: the upper layer, or the lower one with `below`)."""
function cell_at(p::LayerProfile, x::Real; below::Bool = false)
    j = clamp(searchsortedlast(p.rb, x), 1, length(p.rc))
    return (below && j > 1 && x == p.rb[j]) ? j - 1 : j
end

"""
    bracket_at(p, x; below=false) -> (a, b, w)

Layer centres bracketing radius x and the weight of the upper one: value(x) = (1 - w) v[a] + w v[b], flat beyond the
first and last centre (a = b there); across a step face, the value of the layer x lies in (on the face: the upper
layer, or the lower one with `below`).
"""
function bracket_at(p::LayerProfile, x::Real; below::Bool = false)
    Nl = length(p.rc)
    (x <= p.rc[1] || Nl == 1) && return 1, 1, 0.0
    x >= p.rc[end] && return Nl, Nl, 0.0
    j = clamp(searchsortedlast(p.rc, x), 1, Nl - 1)
    p.step[j] && return (x < p.rb[j+1] || (below && x == p.rb[j+1])) ? (j, j, 0.0) : (j + 1, j + 1, 0.0)
    return j, j + 1, (x - p.rc[j]) / (p.rc[j+1] - p.rc[j])
end

# interpolation rules: linear, log-linear where both ends are positive, complex parts by sign
interp_lin(x, y, t) = (1 - t) * x + t * y
interp_log(x, y, t) = t == 0 ? x : t == 1 ? y : (x > 0 && y > 0) ? exp((1 - t) * log(x) + t * log(y)) : (1 - t) * x + t * y
interp_logs(x, y, t) = (x < 0 && y < 0) ? -interp_log(-x, -y, t) : interp_log(x, y, t)
interp_cplx(x, y, t) = complex(interp_logs(real(x), real(y), t), interp_logs(imag(x), imag(y), t))

"""Interpolated density at radius x (linear between centres, flat outside; on a step face the upper layer, or the
lower one with `below`)."""
density_at(p::LayerProfile, x::Real; below::Bool = false) =
    p.lim ? limited_at(p.ρ, p.F[1]..., false, p.rc, p.rb, cell_at(p, x; below = below), x) :
            ((a, b, w) = bracket_at(p, x; below = below); interp_lin(p.ρ[a], p.ρ[b], w))

# mass of the shell [a, b] (both inside one knot interval): 4 pi integral of rho(s) s^2 ds, exact for linear rho
function shell_mass(p::LayerProfile, a::Real, b::Real)
    m = 0.0; c = 0.5 * (a + b); h = 0.5 * (b - a)
    for q in 1:3
        s = c + h * GL3_X[q]
        m += GL3_W[q] * density_at(p, s) * s^2
    end
    return 4π * h * m
end

"""
    enclosed_mass(p, x) -> M(x)

Mass inside radius x (core plus the interpolated density from r_C to x), exact for the piecewise-linear density.
"""
function enclosed_mass(p::LayerProfile, x::Real)
    j = clamp(searchsortedlast(p.knots, x), 1, length(p.knots) - 1)
    return p.Mk[j] + shell_mass(p, p.knots[j], x)
end

"""Gravity G M(x) / x^2 at radius x."""
gravity_at_r(p::LayerProfile, x::Real) = G * enclosed_mass(p, x) / x^2

"""
    ColumnMaterial

The profile at one forcing frequency: `LayerProfile`, complex moduli and drag rates (tangential `σt`, radial `σr`)
per layer at ω, melt viscosity, and the class options of `column_spec` (fluid criterion, viscosity cutoff, porosity
threshold).
"""
struct ColumnMaterial
    p::LayerProfile
    ω::Float64
    μc::Vector{ComplexF64}
    κc::Vector{ComplexF64}
    κdc::Vector{ComplexF64}
    σt::Vector{Float64}
    σr::Vector{Float64}
    ηl::Float64
    porosity_thresh::Float64
    visc_fluid::Float64
    fluid_criterion::Symbol
    Fc::NTuple{3,NTuple{6,Vector{Float64}}}  # μc, κc, κdc with p.lim: real part, its (L, R), imaginary part, its (L, R)
    Fd::NTuple{2,NTuple{2,Vector{Float64}}}  # σt, σr with p.lim: their (L, R)
end
function ColumnMaterial(p, ω, μc, κc, κdc, σt, σr, ηl, porosity_thresh, visc_fluid, fluid_criterion)
    nf = max(length(p.rc) - 1, 0)
    fc(v) = p.lim ? (real.(v), limited_faces(p.rc, p.rb, real.(v), true, p.θ)..., imag.(v),
                     limited_faces(p.rc, p.rb, imag.(v), true, p.θ)...) : Tuple(zeros(i in (1, 4) ? 0 : nf) for i in 1:6)
    fd(v) = p.lim ? limited_faces(p.rc, p.rb, v, true, p.θ) : (zeros(nf), zeros(nf))
    return ColumnMaterial(p, ω, μc, κc, κdc, σt, σr, ηl, porosity_thresh, visc_fluid, fluid_criterion,
                          (fc(μc), fc(κc), fc(κdc)), (fd(σt), fd(σr)))
end

"""
    PointValues

Interpolated layer values at one radius, before any class treatment.
"""
struct PointValues
    ρ::Float64
    η::Float64
    ϕ::Float64
    k::Float64
    κl::Float64
    ρl::Float64
    μc::ComplexF64
    κc::ComplexF64
    κdc::ComplexF64
    σt::Float64
    σr::Float64
end

# drag rates between two layers: as interp_log, exact where both are equal (a uniform drag stays uniform)
interp_rate(x, y, t) = x == y ? x : interp_log(x, y, t)

"""
    values_at(m, x; below=false) -> PointValues

Interior values at radius x, interpolated between the layer centres with the rules above (`below`: on a step face, the
values of the layer below).
"""
function values_at(m::ColumnMaterial, x::Real; below::Bool = false)
    p = m.p
    if p.lim
        j = cell_at(p, x; below = below)
        at(v, F, lg) = limited_at(v, F[1], F[2], lg, p.rc, p.rb, j, x)
        atc(F) = complex(limited_at(F[1], F[2], F[3], true, p.rc, p.rb, j, x),
                         limited_at(F[4], F[5], F[6], true, p.rc, p.rb, j, x))
        return PointValues(at(p.ρ, p.F[1], false), at(p.η, p.F[2], true), at(p.ϕ, p.F[3], false),
                           at(p.k, p.F[4], true), at(p.κl, p.F[5], true), at(p.ρl, p.F[6], false),
                           atc(m.Fc[1]), atc(m.Fc[2]), atc(m.Fc[3]), at(m.σt, m.Fd[1], true), at(m.σr, m.Fd[2], true))
    end
    a, b, w = bracket_at(p, x; below = below)
    return PointValues(interp_lin(p.ρ[a], p.ρ[b], w), interp_log(p.η[a], p.η[b], w), interp_lin(p.ϕ[a], p.ϕ[b], w),
                       interp_log(p.k[a], p.k[b], w), interp_log(p.κl[a], p.κl[b], w),
                       interp_lin(p.ρl[a], p.ρl[b], w), interp_cplx(m.μc[a], m.μc[b], w),
                       interp_cplx(m.κc[a], m.κc[b], w), interp_cplx(m.κdc[a], m.κdc[b], w),
                       interp_rate(m.σt[a], m.σt[b], w), interp_rate(m.σr[a], m.σr[b], w))
end

"""
    fluid_like(m, v) -> Bool

Fluid criterion at a point: `:viscosity` η < visc_fluid; `:skeleton` no frame (Re κd <= 0 or
ϕ >= 1).
"""
function fluid_like(m::ColumnMaterial, v::PointValues)
    m.fluid_criterion === :viscosity && return v.η < m.visc_fluid
    return !(real(v.κdc) > 0 && v.ϕ < 1)
end

"""Loss criterion at a point: loss modulus above the storage modulus."""
loss_dominated(v::PointValues) = abs(real(v.μc)) < abs(imag(v.μc))

"""Porous criterion of `column_spec`: porosity at or above the threshold and positive permeability."""
porous_at(m::ColumnMaterial, v::PointValues) = v.ϕ >= m.porosity_thresh && v.ϕ > 0 && v.k > 0

"""
    transitions(f, m; nsample=16, rtol=1e-12) -> Vector{Float64}

Radii where the Boolean criterion f(values_at(m, r)) changes, located by bisection between samples (nsample per knot
interval, plus both ends of each interval). Between two layer centres every criterion of `column_spec` changes at most
once or twice (monotone pieces of linear and log-linear interpolants), so this finds every change wider than a sample.
"""
function transitions(f, m::ColumnMaterial; nsample::Int = 16, rtol::Float64 = 1e-12)
    kn = m.p.knots
    out = Float64[]
    crit(x) = f(values_at(m, x))
    xs = Float64[]
    for j in 1:length(kn)-1
        for q in 0:nsample-1
            push!(xs, kn[j] + (kn[j+1] - kn[j]) * q / nsample)
        end
    end
    push!(xs, kn[end])
    tol = rtol * kn[end]
    c0 = crit(xs[1])
    for i in 2:length(xs)
        c1 = crit(xs[i])
        if c1 != c0
            # bisect the change between the two samples
            a, b = xs[i-1], xs[i]
            while b - a > tol
                mid = 0.5 * (a + b)
                crit(mid) == c0 ? (a = mid) : (b = mid)
            end
            push!(out, 0.5 * (a + b))
        end
        c0 = c1
    end
    return out
end

"""
    top_region(f, m, tr) -> r_bottom

Base of the region connected to the surface where f holds (R if f does not hold at the surface; r_C if it holds
everywhere), given the transitions `tr` of f. The fluid is contiguous from the surface.
"""
function top_region(f, m::ColumnMaterial, tr::Vector{Float64})
    R = m.p.knots[end]
    f(values_at(m, R)) || return R
    return isempty(tr) ? m.p.knots[1] : maximum(tr)
end

"""
    MaterialAt

Material of one point after the class treatment of `column_spec`, dimensional: density, gravity, complex shear,
grain, drained moduli, Biot coefficient, melt modulus, porosity, permeability, melt density (rho phi, Obliqua's
convention), melt viscosity, tangential and radial drag rates, and whether the Coriolis force of a rotating chain acts
here (`cor`, from the piece).
"""
struct MaterialAt
    ρ::Float64
    g::Float64
    μ::ComplexF64
    Ks::ComplexF64
    Kd::ComplexF64
    α::ComplexF64
    Kl::Float64
    ϕ::Float64
    k::Float64
    ρl::Float64
    ηl::Float64
    σR::Float64
    σRr::Float64
    cor::Bool
end
# without the flag: the Coriolis force acts (pieces rotate unless `coriolis_off` names their region)
MaterialAt(ρ, g, μ, Ks, Kd, α, Kl, ϕ, k, ρl, ηl, σR, σRr) =
    MaterialAt(ρ, g, μ, Ks, Kd, α, Kl, ϕ, k, ρl, ηl, σR, σRr, true)
# the same material without the Coriolis force
no_coriolis(a::MaterialAt) = MaterialAt(a.ρ, a.g, a.μ, a.Ks, a.Kd, a.α, a.Kl, a.ϕ, a.k, a.ρl, a.ηl, a.σR, a.σRr, false)

"""
    material_at(m, x, P::ColumnPiece; inward=0.0) -> MaterialAt

Material at radius x for the piece P the point belongs to (class, drag and bulk treatment are those of the piece,
not re-evaluated at the point, so a node on a class boundary takes the limit from its own side):
- fluid: the undrained (Gassmann) modulus as grain and drained modulus, no porosity;
- inviscid: as fluid, without shear modulus;
- solid below the porosity threshold (`P.undrained`): the same undrained modulus, no porosity; a solid with ϕ above the
  threshold but no permeability keeps its grain modulus (as `column_spec`);
- mush: the interpolated moduli, Biot coefficient 1 - κd / κs.
`P.dragged` adds the drag rates of the point on the tangential (`σR`) and the radial (`σRr`) motion, and `P.cor`
whether the Coriolis force acts. A mush point with zero permeability (only at a layer centre with k = 0, the end of
its piece) takes the permeability a distance `inward` into the piece, so that the motion matrix stays finite.
"""
function material_at(m::ColumnMaterial, x::Real, P; inward::Real = 0.0)
    mt = piece_material(m, x, P, inward)
    return P.cor ? mt : no_coriolis(mt)
end

# class, drag and bulk treatment of material_at (the Coriolis flag set there)
function piece_material(m::ColumnMaterial, x::Real, P, inward::Real)
    check_option("material_at", "class", P.cls, (:fluid, :inviscid, :solid, :mush))
    v = values_at(m, x; below = x == P.hi)          # a node on a step face takes its own piece's side
    undrained() = ComplexF64(gassmann(v.κdc, v.κc, v.κl, v.ϕ))
    g = gravity_at_r(m.p, x)
    σR = P.dragged ? v.σt : 0.0
    σRr = P.dragged ? v.σr : 0.0
    cls = P.cls
    if cls === :inviscid
        Ku = undrained()
        return MaterialAt(v.ρ, g, 0.0im, Ku, Ku, 0.0im, v.κl, 0.0, 0.0, 0.0, m.ηl, σR, σRr)
    elseif cls === :fluid || (cls === :solid && P.undrained)
        Ku = undrained()
        return MaterialAt(v.ρ, g, v.μc, Ku, Ku, 0.0im, v.κl, 0.0, 0.0, 0.0, m.ηl, σR, σRr)
    elseif cls === :solid
        return MaterialAt(v.ρ, g, v.μc, v.κc, v.κdc, 1 - v.κdc / v.κc, v.κl, v.ϕ, v.k, v.ρl, m.ηl, σR, σRr)
    end
    # mush (the class is checked above)
    kk = v.k
    kk > 0 || (kk = values_at(m, x + inward).k)
    # plain throw, not check_arg: the interpolated message would be built on every call of this hot path
    (kk > 0 && v.ϕ > 0) || throw(ArgumentError("material_at: mush point at r = $x without porosity or permeability"))
    return MaterialAt(v.ρ, g, v.μc, v.κc, v.κdc, 1 - v.κdc / v.κc, v.κl, v.ϕ, kk, v.ρl, m.ηl, σR, σRr)
end

"""
    ColumnPiece

Radial interval between two breakpoints with one material class, drag status and, for a solid, the bulk treatment
(`undrained`: porosity below the threshold, solved with the undrained modulus); `step`: the profile steps at `lo`;
`buried`: a fluid-like region below a solid (liquid core, basal ocean) solved as a fluid class; `cor`: the Coriolis
force of a rotating chain acts in the piece (false where `coriolis_off` of `column_pieces` names its region).
"""
struct ColumnPiece
    lo::Float64
    hi::Float64
    cls::Symbol
    dragged::Bool
    undrained::Bool
    step::Bool
    buried::Bool
    cor::Bool
end
ColumnPiece(lo, hi, cls, dragged, undrained, step) = ColumnPiece(lo, hi, cls, dragged, undrained, step, false, true)
ColumnPiece(lo, hi, cls, dragged, undrained, step, buried) =
    ColumnPiece(lo, hi, cls, dragged, undrained, step, buried, true)

"""Pore condition of the link between pieces P (below) and Q: closed at the faces of a buried fluid (the liquid does
not enter the pores of the solid next to it), `pores` otherwise."""
link_pores(P::ColumnPiece, Q::ColumnPiece, pores::Symbol) = (P.buried || Q.buried) ? :closed : pores

"""Pieces P (below) and Q with the same treatment (class, drag, bulk, Coriolis) and no profile step between them share
their breakpoint node."""
same_treatment(P::ColumnPiece, Q::ColumnPiece) =
    P.cls === Q.cls && P.dragged == Q.dragged && P.undrained == Q.undrained && P.cor == Q.cor && !Q.step

"""Region labels of `coriolis_off`: the surface-connected fluid, a fluid below a solid (`buried_class`), mush, solid."""
const REGIONS = (:surface_fluid, :buried_fluid, :mush, :solid)

"""Region label of piece P (`REGIONS`)."""
region_label(P::ColumnPiece) = P.buried ? :buried_fluid : P.cls in (:fluid, :inviscid) ? :surface_fluid : P.cls

"""
    coriolis_regions(x) -> Vector{Symbol}

Region labels without the Coriolis force, from any collection of names in `REGIONS` (`coriolis_off`), checked.
"""
function coriolis_regions(x)
    out = Symbol[]
    for a in x
        check_option("coriolis_off", "region", Symbol(a), REGIONS)
        push!(out, Symbol(a))
    end
    return unique(out)
end

# the values on the two sides of a radius differ (a step of the profile); the drag rates count with `rates`
function stepped(a::PointValues, b::PointValues; rtol::Real = 1e-9, rates::Bool = true)
    d(x, y) = abs(x - y) > rtol * max(abs(x), abs(y))
    return d(a.ρ, b.ρ) || d(a.η, b.η) || d(a.ϕ, b.ϕ) || d(a.k, b.k) || d(a.κl, b.κl) ||
           d(a.μc, b.μc) || d(a.κc, b.κc) || d(a.κdc, b.κdc) || (rates && (d(a.σt, b.σt) || d(a.σr, b.σr)))
end

"""
    column_pieces(m; tol=1e-9, fluid_class=:fluid, buried_class=:off, coriolis_off=(), viscous=()) -> (pieces, info)

Breakpoints of the column (the faces where the profile steps, the base of the fluid, the base of the drag and the
porosity threshold crossings, also where a solid without permeability crosses the threshold) and the pieces between
them, with the class of each piece at its midpoint. The other knots of the profile are kinks inside a piece; the
adapted grid resolves them as far as its tolerance asks. Classes from the statements at the midpoint (`fluid_like`,
`porous_at`, the porosity threshold):
- fluid: above the base of the surface-connected fluid-like region, class `fluid_class` (`:fluid`, `:inviscid`
  without shear stress, or `:auto`: inviscid, or fluid where `viscous` holds a radius of the piece, `formchoice.jl`);
- buried fluid: a fluid-like region not connected to the surface (under a lid, between solids, on the core). With
  `buried_class = :off` it is classed as mush or solid below; with `:fluid`, `:inviscid` or `:auto` it is a fluid piece
  of that class, dragged, with closed pores at its faces (`link_pores`), its faces are breakpoints and porosity
  crossings inside it are not;
- dragged: above the base of the drag (the fluid, and with the skeleton criterion also the surface-connected
  loss-dominated region below it), and every buried fluid piece;
- mush: porous (`porous_at`) outside the fluid; solid otherwise.
`coriolis_off`: region labels (`REGIONS`) where the Coriolis force of a rotating chain is off (`cor = false` in
those pieces); they follow the class boundaries, so they add no breakpoints. Breakpoints closer than tol * R are merged.
`info` holds the class boundaries and `auto`, the indices of the auto pieces.
"""
function column_pieces(m::ColumnMaterial; tol::Real = 1e-9, fluid_class::Symbol = :fluid, buried_class::Symbol = :off,
                       coriolis_off = (), viscous = ())
    check_option("column_pieces", "fluid_class", fluid_class, (:fluid, :inviscid, :auto))
    check_option("column_pieces", "buried_class", buried_class, (:off, :fluid, :inviscid, :auto))
    cor_off = coriolis_regions(coriolis_off)
    p = m.p
    rC, R = p.knots[1], p.knots[end]
    # base of the fluid (contiguous from the surface)
    ffl(v) = fluid_like(m, v)
    tf = transitions(ffl, m)
    r_fluid = top_region(ffl, m, tf)
    # base of the drag: the fluid, and with :skeleton also the loss-dominated region connected to the surface
    r_drag = r_fluid
    if m.fluid_criterion === :skeleton
        r_loss = top_region(loss_dominated, m, transitions(loss_dominated, m))
        r_drag = min(r_fluid, r_loss)
    end
    # buried fluid: fluid-like below the surface-connected fluid, with buried_class on
    bfl(v) = buried_class !== :off && ffl(v)
    # porosity threshold crossings below the fluid, outside a buried fluid (no change of treatment inside it)
    fpo(v) = porous_at(m, v)
    fth(v) = v.ϕ >= m.porosity_thresh
    r_pore = filter(x -> x < r_fluid && !bfl(values_at(m, x)),
                    sort(unique(vcat(transitions(fpo, m), transitions(fth, m)))))

    # faces of buried fluid regions
    r_bur = buried_class === :off ? Float64[] : filter(x -> x < r_fluid, tf)
    # faces where the profile steps; a step of the drag rates counts where a side of the face is dragged
    function steps(x)
        lo, hi = values_at(m, x; below = true), values_at(m, x)
        return stepped(lo, hi; rates = x >= r_drag || bfl(lo) || bfl(hi))
    end
    kn = vcat(rC, filter(steps, p.rb[2:end-1]), R)
    # breakpoints, merged within tol * R; a crossing within tol of a step face is the face
    extra = vcat(r_fluid < R ? [r_fluid] : Float64[], r_drag < R ? [r_drag] : Float64[], r_pore, r_bur)
    extra = filter(x -> all(abs(x - k) > tol * R for k in kn), extra)
    bp = sort(vcat(kn, extra))
    keep = Float64[bp[1]]
    for x in bp[2:end]
        x - keep[end] > tol * R && push!(keep, x)
    end
    keep[end] = R
    pieces = ColumnPiece[]; auto = Int[]
    for j in 1:length(keep)-1
        lo, hi = keep[j], keep[j+1]
        # class, drag, bulk treatment and Coriolis force of the piece from its midpoint
        xm = 0.5 * (lo + hi)
        v = values_at(m, xm)
        bur = buried_class !== :off && xm < r_fluid && ffl(v)
        cls = xm > r_fluid ? fluid_class : bur ? buried_class : porous_at(m, v) ? :mush : :solid
        # an auto piece is inviscid unless `viscous` holds a radius in it
        cls === :auto && (push!(auto, j); cls = any(x -> lo <= x <= hi, viscous) ? :fluid : :inviscid)
        # a step of the drag rates counts where a piece next to it is dragged
        dragged = xm > r_drag || bur
        st = j > 1 && stepped(values_at(m, lo; below = true), values_at(m, lo); rates = dragged || pieces[end].dragged)
        P = ColumnPiece(lo, hi, cls, dragged, cls === :solid && v.ϕ < m.porosity_thresh, st, bur)
        push!(pieces, region_label(P) in cor_off ? ColumnPiece(lo, hi, cls, dragged, P.undrained, st, bur, false) : P)
    end
    return pieces, (r_fluid = r_fluid, r_drag = r_drag, r_pore = r_pore, auto = auto)
end
