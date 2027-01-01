# Helpers of the Veitchii column tests (included by test_veitchii.jl and test_veitchii_core.jl): the test stacks,
# the core-resolved interiors and the fitted cells, the reference rule.

using JSON

const FC = Obliqua.Veitchii                  # face-node column
const CC = Obliqua.fluid1d_relax             # centre-node column (Paper I)
const CMNF = Obliqua.Veitchii.common
# the fitted group cells, the reference rule of these tests
isdefined(FC, :FittedCell) || Base.include(FC, joinpath(@__DIR__, "veitchii_fitted.jl"))

# reference: the layer interpolation of the centre-node column model, against which the face material is checked
function ref_interpolate_layers(rs::AbstractVector, r::AbstractVector, ρ::AbstractVector, η::AbstractVector,
                            μc::AbstractVector, κc::AbstractVector, κdc::AbstractVector, κl::AbstractVector,
                            ϕ::AbstractVector, k::AbstractVector)
    Nl = length(ρ)
    rc0 = 0.5 .* (r[1:end-1] .+ r[2:end])
    rcs = 0.5 .* (rs[1:end-1] .+ rs[2:end])
    # input layer of each new layer (the one containing its centre)
    parent = [clamp(searchsortedfirst(r, x) - 1, 1, Nl) for x in rcs]

    # bracketing centres (a, b) and weight w of each sub-layer centre; flat outside [rc0[1], rc0[end]]
    a = similar(parent); b = similar(parent); w = zeros(Float64, length(rcs))

    # find the bracketing layers for each sub-layer centre
    for (s, x) in enumerate(rcs)
        j = clamp(searchsortedlast(rc0, x), 1, Nl)
        if x <= rc0[1] || Nl == 1
            a[s] = b[s] = 1
        elseif x >= rc0[end]
            a[s] = b[s] = Nl
        else
            a[s] = j; b[s] = j + 1; w[s] = (x - rc0[j]) / (rc0[j+1] - rc0[j])
        end
    end

    # linear interpolation of the input values to the sub-layer centres, with flat extrapolation beyond the first and last centre
    lin(v) = [(1 - w[s]) * v[a[s]] + w[s] * v[b[s]] for s in eachindex(rcs)]
    # log interpolation where both ends are positive, linear otherwise (a zero stays a zero at its centre)
    lg(x, y, t) = t == 0 ? x : t == 1 ? y : (x > 0 && y > 0) ? exp((1 - t) * log(x) + t * log(y)) : (1 - t) * x + t * y
    lgv(v) = [lg(v[a[s]], v[b[s]], w[s]) for s in eachindex(rcs)]
    # complex parts in log of the magnitude where both ends share a sign, so the moduli at -ω stay the conjugates
    lgs(x, y, t) = (x < 0 && y < 0) ? -lg(-x, -y, t) : lg(x, y, t)
    lgc(v) = [complex(lgs(real(v[a[s]]), real(v[b[s]]), w[s]), lgs(imag(v[a[s]]), imag(v[b[s]]), w[s]))
              for s in eachindex(rcs)]
    return (r = rs, ρ = lin(ρ), η = lgv(η), μc = lgc(μc), κc = lgc(κc), κdc = lgc(κdc), κl = lgv(κl), ϕ = lin(ϕ),
            k = lgv(k), parent = parent)
end

maxwellf(μ, η, ω) = μ * (1im * ω * η) / (μ + 1im * ω * η)
Gc_face() = Float64(Obliqua.constants.G)
orderf(h, e) = [log(e[i+1] / e[i]) / log(h[i+1] / h[i]) for i in 1:length(h)-1]
# spherical Bessel function j_n(x) in the direct form (overflows at large |Im x|)
sbj(n, x) = sqrt(π / (2x)) * CMNF.besselj(n + 0.5, x)

"""Homogeneous Maxwell sphere through face_spec: 10 uniform input layers, solid inertial core of the same material."""
function sphere_face(dr, ω; R = 6000e3, rc = 3000e3, ρ = 4000.0, μ0 = 5e10, η = 1e20, K = 1e11)
    Nl = 10
    r = collect(range(rc, R, length = Nl + 1))
    μ = maxwellf(μ0, η, ω)
    return FC.face_spec(ω, r, fill(ρ, Nl), fill(η, Nl), fill(ComplexF64(μ), Nl), fill(ComplexF64(K), Nl),
                        fill(ComplexF64(K), Nl), fill(1e9, Nl), 1.0, zeros(Nl), zeros(Nl),
                        4π / 3 * rc^3 * ρ, ρ, μ, K; core = "inertial", dr_min = round(Int, dr),
                        dr_max = round(Int, dr) + 1, profile = :interpolated)   # knots at the centres: cells of dr
end

"""Exact k of the homogeneous sphere of `sphere_face` (Obliqua's I_C of the solid inertial sphere at R)."""
function sphere_face_exact(fs; n = 2)
    Y8 = [1, 2, 5, 6, 3, 7, 4, 8]; Y6 = [1, 2, 4, 5, 3, 6]
    sc = fs.scales; mt = fs.mat[end]; R = fs.grid.r[end]
    Ic = CMNF.get_Ic(fs.σ / sc.ω0, R / sc.R0, mt.ρ / sc.ρ0, mt.g / sc.g0, mt.μ / sc.μ0, mt.Ks / sc.μ0, "inertial", n;
                     G0 = sc.G0, Y = Y6)
    std_of = [findfirst(==(s), Y8) for s in 1:8]
    Yp = [sc.Sd[std_of[s]] for s in (1, 2, 3, 5, 6, 7)] .* Ic
    c = Yp[4:6, :] \ ComplexF64[0, 0, (2n + 1) / R]
    return sum(Yp[3, :] .* c) - 1
end

"""
Layered test interior (30 input layers, 3000 to 6000 km): viscosity falling log-linearly from 1e21 to 1e-2 Pa s (fluid
above the visc_fluid crossing), porosity rising linearly from 0 at 4400 km to 0.3 at the surface (mush where it
exceeds the threshold), permeability 1e-8 (phi / 0.3)^2 m^2, drained modulus falling with porosity. Returns the input
arrays of column_spec / face_spec at frequency ω.
"""
function stack_inputs(ω; Nl = 30)
    r = collect(range(3000e3, 6000e3, length = Nl + 1)); rc = 0.5 .* (r[1:end-1] .+ r[2:end])
    x = (rc .- 3000e3) ./ 3000e3
    ρ = 4500.0 .- 1000.0 .* x
    η = 10 .^ (21 .- 23 .* x)
    ϕ = clamp.((rc .- 4400e3) ./ 1600e3 .* 0.3, 0.0, 0.3)
    k = 1e-8 .* (ϕ ./ 0.3) .^ 2
    μ = ComplexF64[maxwellf(5e10 * (1 - ϕ[j] / 0.35), η[j], ω) for j in 1:Nl]
    κc = fill(ComplexF64(1e11), Nl)
    κdc = ComplexF64.(1e11 .* (1 .- ϕ ./ 0.35))
    αB = 1 .- κdc ./ κc
    κl = fill(1e10, Nl)
    ρ_core = 10000.0
    return (r = r, ρ = ρ, η = η, μ = μ, κc = κc, κdc = κdc, αB = αB, κl = κl, ηl = 1.0, ϕ = ϕ, k = k,
            m_core = 4π / 3 * r[1]^3 * ρ_core, ρ_core = ρ_core, μ_core = 0.1 + 0im, κ_core = 5e11 + 0im)
end

stack_kw(dmin, dmax) = (σ_R = 1e-4, dr_min = dmin, dr_max = dmax, core = "liquid", porosity_thresh = 0.02,
                        slip = :freeslip, pores = :open, visc_fluid = 1e8, fluid_criterion = :viscosity)

# the discretisation tests use the smooth interpolated profile; against the centre-node solver, constant layers
face_kw(dmin, dmax; profile = :interpolated) = merge(stack_kw(dmin, dmax), (profile = profile,))

face_stack(ω, dmin, dmax; profile = :interpolated) = (s = stack_inputs(ω);
    FC.face_spec(ω, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.κl, s.ηl, s.ϕ, s.k, s.m_core, s.ρ_core, s.μ_core,
                 s.κ_core; face_kw(dmin, dmax; profile = profile)...))
"""The stack with the permeability lowered 1e4 times: mush boundary layers far thinner than the cells."""
stiff_stack(ω, dmin, dmax; kf = 1e-4) = (s = stack_inputs(ω);
    FC.face_spec(ω, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.κl, s.ηl, s.ϕ, s.k .* kf, s.m_core, s.ρ_core, s.μ_core,
                 s.κ_core; face_kw(dmin, dmax)...))
# slaved rule with no node slaved: every mush cell between full nodes takes the fitted group route
const FIT = (cell_rule = :slaved, slave_classes = (:inviscid,), tau = 200.0)
"""Fluid shell [α R, R] (η 1e3 Pa s) over a core, density linear from ρb (bottom layer) to ρt (top layer)."""
function fluid_shell(σ, γ, dr; α = 0.5, ρb = 5000.0, ρt = ρb, R = 6.371e6, K = 1e16, σr = 0.0,
                     core = "solid", cls = :inviscid, Nl = 20, viscous = ())
    μc = core == "solid" ? ComplexF64(1e20) : 0.0im; κc = core == "solid" ? ComplexF64(1e20) : ComplexF64(K)
    return FC.face_spec(σ, collect(range(α * R, R, length = Nl + 1)), collect(range(ρb, ρt, length = Nl)),
                        fill(1e3, Nl), fill(ComplexF64(1im * σ * 1e3), Nl), fill(ComplexF64(K), Nl),
                        fill(ComplexF64(K), Nl), fill(K, Nl), 1.0, zeros(Nl), zeros(Nl), 4π / 3 * (α * R)^3 * ρb, ρb,
                        μc, κc; σ_R = γ, dr_min = dr, dr_max = dr + 1, core = core, porosity_thresh = 1.0,
                        visc_fluid = 1e8, σ_Rr = σr, profile = :interpolated, fluid_class = cls, viscous = viscous)
end
centre_stack(ω, dmin, dmax) = (s = stack_inputs(ω);
    CC.column_spec(ω, s.r, s.ρ, s.ρ, s.η, s.μ, s.κc, s.κdc, s.αB, s.κl, s.ηl, s.ϕ, s.k, s.m_core, s.ρ_core,
                   s.μ_core, s.κ_core; stack_kw(dmin, dmax)...))   # no melt density given: equal phase densities

"""
Core-resolved test interior `name` (res/interior_data/core_<name>.json): layers from a seed sphere through the core to
the surface, merged from the core-resolved profiles (provenance in its "source" entry), with the orbit of the source.
"""
core_data(name) = JSON.parsefile(joinpath(RES_DIR, "interior_data", "core_$name.json"))
core_layers(d) = count(x -> x in ("inner_core", "outer_core"), d["region"])
"""Radius of the top of region `reg` ("inner_core", "outer_core") of core interior `d`; the seed radius without it."""
function core_top(d, reg)
    j = findlast(==(reg), d["region"])
    return Float64(d["radius"][j === nothing ? 1 : j + 1])
end

"""
Face specification of core interior `d` at ω: Maxwell shear from the layer shear modulus and viscosity (`visc_core`
replaces the viscosity of the outer core), elastic grain, drained and melt moduli, drag 1e-5 s^-1 wherever the column is
dragged, the seed as the core (liquid under a liquid core, the inertial solid in an inner core), no mush (porosity
threshold 1: a partly molten mantle is a solid of its undrained modulus).
"""
function core_face(d, ω; buried_class = :inviscid, fluid_class = :inviscid, profile = :limited, dr = (20_000, 100_000),
                   visc_core = nothing)
    v(k) = Float64.(d[k])
    η = v("visc")
    visc_core === nothing || (η = [d["region"][j] == "outer_core" ? visc_core : η[j] for j in eachindex(η)])
    r = v("radius"); ρs = Float64(d["core_density"]); μs = Float64(d["core_shear"])
    return FC.face_spec(ω, r, v("density"), η, ComplexF64.(maxwellf.(v("shear"), η, ω)), ComplexF64.(v("bulk")),
                        ComplexF64.(v("bulkd")), v("bulk_liq"), 1.0, v("phi"), v("perm"), 4π / 3 * r[1]^3 * ρs, ρs,
                        ComplexF64(μs), ComplexF64(Float64(d["core_bulk"])); σ_R = 1e-5, dr_min = dr[1],
                        dr_max = dr[2], core = μs > 1e3 ? "inertial" : "liquid", porosity_thresh = 1.0,
                        visc_fluid = 1e8, profile = profile, fluid_class = fluid_class, buried_class = buried_class)
end

"""
Clairaut-Radau k_n of the layers of core interior `d` as constant steps over its uniform seed: r η' = n(n+1) -
6 (ρ/ρ̄)(η+1) - η(η-1), η = n - 2 in the seed, k_n = (n+1-η(R)) / (n+η(R)); RK4 with `sub` steps per layer, the enclosed
mass from the layers. `ncore` > 0 replaces the seed and the first ncore layers by one uniform sphere of their mass.
"""
function radau_layers(d, n; sub = 64, ncore = 0)
    rb = Float64.(d["radius"]); ρ = Float64.(d["density"])
    m = 4π / 3 * rb[1]^3 * Float64(d["core_density"])
    if ncore > 0
        m += sum(4π / 3 * ρ[j] * (rb[j+1]^3 - rb[j]^3) for j in 1:ncore)
        rb, ρ = rb[ncore+1:end], ρ[ncore+1:end]
    end
    η = Float64(n - 2)
    for j in eachindex(ρ)
        a = rb[j]; h = (rb[j+1] - a) / sub; mj = m
        # ρ / ρ̄ inside layer j, with the mass mj below its base
        f(r, e) = (n * (n + 1) - 6 * ρ[j] * r^3 / (3mj / 4π + ρ[j] * (r^3 - a^3)) * (e + 1) - e * (e - 1)) / r
        for i in 1:sub
            r = a + (i - 1) * h
            k1 = f(r, η); k2 = f(r + h / 2, η + h / 2 * k1)
            k3 = f(r + h / 2, η + h / 2 * k2); k4 = f(r + h, η + h * k3)
            η += h / 6 * (k1 + 2k2 + 2k3 + k4)
        end
        m += 4π / 3 * ρ[j] * (rb[j+1]^3 - a^3)
    end
    return (n + 1 - η) / (n + η)
end

"""
The mantle of core interior `d` at ω on a uniform liquid core of the mass of the seed and the core layers: the column
that starts at the CMB, as the Paper I column (moduli and drag as `core_face`).
"""
function uniform_core_face(d, ω)
    v(k) = Float64.(d[k]); nc = core_layers(d); r = v("radius"); ρ = v("density"); s = nc+1:length(ρ)
    mc = 4π / 3 * r[1]^3 * Float64(d["core_density"]) + sum(4π / 3 * ρ[j] * (r[j+1]^3 - r[j]^3) for j in 1:nc)
    η = v("visc")[s]
    return FC.face_spec(ω, r[nc+1:end], ρ[s], η, ComplexF64.(maxwellf.(v("shear")[s], η, ω)), ComplexF64.(v("bulk")[s]),
                        ComplexF64.(v("bulkd")[s]), v("bulk_liq")[s], 1.0, v("phi")[s], v("perm")[s], mc,
                        mc / (4π / 3 * r[nc+1]^3), ComplexF64(0.1), ComplexF64(v("bulk_liq")[nc]); σ_R = 1e-5,
                        dr_min = 20_000, dr_max = 100_000, core = "liquid", porosity_thresh = 1.0, visc_fluid = 1e8)
end

"""Heating power of every cell of a column solve over 4π (W per |U_T|^2), and the cell faces."""
cell_power(c) = (H = c.heating;
    ((H.shear .+ H.bulk .+ H.darcy .+ H.drag) .* (H.r_cells[2:end] .^ 3 .- H.r_cells[1:end-1] .^ 3) ./ 3, H.r_cells))
"""The face specification `fs` with every cell of its grid split into `q` equal cells."""
split_cells(fs, q) = FC.with_nodes(fs, reduce(vcat, [collect(range(fs.grid.r[i], fs.grid.r[i+1], length = q + 1))
                                                    for i in 1:length(fs.grid.r)-1 if !fs.grid.link[i]]))

# moves every inner node of fs by 1e-12 of its radius
jittered(fs) = FC.with_nodes(fs, [i in (1, length(fs.grid.r)) ? x : x * (1 + 1e-12 * sin(7.0 * i))
                                  for (i, x) in enumerate(fs.grid.r)])
