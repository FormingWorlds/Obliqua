using Test
using LinearAlgebra
using Obliqua
using Obliqua.constants

# Tests of the Veitchii column (src/veitchii/: material as a function of radius, nodes on cell faces, block recursion
# for any node size), against
#   1. the layer interpolation of the centre-node column (same values at the same radii) and the exact enclosed mass;
#   2. class boundaries located on the continuous profile (fluid base, porosity threshold) and the grid built on them
#      (a double node at every interface and profile step; every knot a node before the adaptation);
#   3. the exact homogeneous sphere: second order with trapezoidal cells, fourth order with Hermite-Simpson cells;
#   4. a solid | mush | fluid stack: interface conditions, energy theorem, passivity, and agreement with the
#      centre-node solver of fluid1d_relax (column_spec / column_solve) on fine grids;
#   5. the slaved mush (pore-pressure pairs eliminated inside mush runs) against the fitted cells (the reference rule,
#      `tau` finite);
#   6. the static response: the equilibrium tide against the homogeneous sphere, a Clairaut-Radau integration and the
#      face solve as σ -> 0;
#   7. the inviscid fluid class: Kelvin modes of a fluid sphere, a fluid shell with drag (Ogilvie 2009), rotating
#      shells, the dynamic pressure state of its nodes and cells, and a buried liquid region;
#   8. columns that resolve the core (res/interior_data/core_*.json: a liquid core under a solid mantle and lid, PREM
#      with a solid inner core under a solid and under a molten mantle): classes of the liquid core, the static Love
#      number against Clairaut-Radau, the molten column as σ -> 0, energy closure, passivity, grid convergence and
#      rotating chains.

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
    CC.column_spec(ω, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.αB, s.κl, s.ηl, s.ϕ, s.k, s.m_core, s.ρ_core, s.μ_core,
                   s.κ_core; stack_kw(dmin, dmax)...))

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


@testset "column_face" begin

    @testset "profile at any radius: interpolation of the centre-node column, exact enclosed mass" begin
        s = stack_inputs(1e-5)
        p = FC.layer_profile(s.r, s.ρ, s.η, s.ϕ, s.k, s.κl, s.m_core)
        Nl = length(s.ρ)
        m = FC.ColumnMaterial(p, 1e-5, s.μ, s.κc, s.κdc, fill(1e-4, Nl), zeros(Nl), 1.0, 0.02, 1e8, :viscosity)
        # cell centres of a grid that is not aligned with the layers, including the flat ends below the first and
        # above the last layer centre
        rs = collect(range(s.r[1], s.r[end], length = 977))
        ref = ref_interpolate_layers(rs, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.κl, s.ϕ, s.k)
        xc = 0.5 .* (rs[1:end-1] .+ rs[2:end])
        v = [FC.values_at(m, x) for x in xc]
        @test maximum(abs.(getfield.(v, :ρ) .- ref.ρ) ./ ref.ρ) < 1e-14
        @test maximum(abs.(getfield.(v, :η) .- ref.η) ./ ref.η) < 1e-12
        @test maximum(abs.(getfield.(v, :μc) .- ref.μc) ./ abs.(ref.μc)) < 1e-12
        @test maximum(abs.(getfield.(v, :ϕ) .- ref.ϕ)) < 1e-15
        # enclosed mass of the piecewise-linear density against an independent fine midpoint sum (second order:
        # 2e5 shells give about 1e-11), and gravity G M / r^2 at the surface
        xs = collect(range(s.r[1], s.r[end], length = 200_001))
        Mref = s.m_core + sum(4π * FC.density_at(p, 0.5 * (xs[i] + xs[i+1])) * (0.5 * (xs[i] + xs[i+1]))^2 *
                              (xs[i+1] - xs[i]) for i in 1:length(xs)-1)
        @test abs(FC.enclosed_mass(p, s.r[end]) / Mref - 1) < 1e-9
        # the exact mass is not that of the stepped (layer-constant) density: the two differ by far more than the
        # tolerance, so the test discriminates
        Mstep = s.m_core + sum(4π / 3 * s.ρ[j] * (s.r[j+1]^3 - s.r[j]^3) for j in eachindex(s.ρ))
        @test abs(Mstep / Mref - 1) > 1e-5
        @test FC.gravity_at_r(p, s.r[end]) ≈ Gc_face() * FC.enclosed_mass(p, s.r[end]) / s.r[end]^2 rtol = 1e-14
        # mass is continuous and increasing across the knots
        for x in p.knots[2:end-1]
            @test FC.enclosed_mass(p, x * (1 + 1e-12)) > FC.enclosed_mass(p, x * (1 - 1e-12))
            @test abs(FC.enclosed_mass(p, x * (1 + 1e-12)) - FC.enclosed_mass(p, x * (1 - 1e-12))) /
                  FC.enclosed_mass(p, x) < 1e-9
        end
    end

    @testset "class boundaries on the continuous profile, nodes on knots and interfaces" begin
        fs = face_stack(1e-5, 3000, 30000)
        s = stack_inputs(1e-5)
        rc = 0.5 .* (s.r[1:end-1] .+ s.r[2:end])
        # fluid base: log10 eta is linear between centres, so the crossing of 1e8 Pa s is exact
        j = findlast(>=(1e8), s.η)
        t = (log(1e8) - log(s.η[j])) / (log(s.η[j+1]) - log(s.η[j]))
        @test fs.info.r_fluid ≈ rc[j] + t * (rc[j+1] - rc[j]) rtol = 1e-11
        # porosity threshold crossing: linear porosity
        q = findlast(<(0.02), s.ϕ)
        tq = (0.02 - s.ϕ[q]) / (s.ϕ[q+1] - s.ϕ[q])
        @test length(fs.info.r_pore) == 1
        @test fs.info.r_pore[1] ≈ rc[q] + tq * (rc[q+1] - rc[q]) rtol = 1e-11
        # classes: solid below the threshold, mush up to the fluid base, fluid above
        cls = [P.cls for P in fs.pieces]
        @test first(cls) === :solid && last(cls) === :fluid
        @test issorted(indexin(cls, [:solid, :mush, :fluid]))
        # every knot and every class boundary is a node; the two interfaces carry two nodes each
        g = fs.grid
        for x in vcat(rc, fs.info.r_fluid, fs.info.r_pore)
            @test minimum(abs.(g.r .- x)) < 1e-6
        end
        @test count(g.link) == 2
        @test all(g.r[i] == g.r[i+1] for i in findall(g.link))
        @test all(diff(g.r) .>= 0) && g.r[1] == s.r[1] && g.r[end] == s.r[end]
        # node types on either side of each link
        @test [(g.types[i], g.types[i+1]) for i in findall(g.link)] == [(:solid, :mush), (:mush, :fluid)]
        # mush nodes have porosity at or above the threshold; the node at the threshold crossing sits on it
        @test all(fs.mat[i].ϕ >= 0.02 * (1 - 1e-12) for i in eachindex(g.r) if g.types[i] === :mush)
        # the solid node of the threshold interface carries the treatment of its own piece (undrained modulus, no
        # porosity), i.e. the limit from below, not the treatment re-evaluated at the crossing (where phi equals the
        # threshold to round-off). The grain modulus there would differ by far more than the tolerance.
        il = findfirst(g.link)
        Pbelow = fs.pieces[g.piece[il]]
        @test Pbelow.cls === :solid && Pbelow.undrained
        below = FC.material_at(fs.material, g.r[il] * (1 - 1e-9), Pbelow)
        @test abs(fs.mat[il].Ks - below.Ks) / abs(below.Ks) < 1e-6
        @test fs.mat[il].ϕ == 0.0 && iszero(fs.mat[il].α)
        @test abs(fs.mat[il].Ks - 1e11) / 1e11 > 1e-3
        # node count: the exponential grid of the centre-node solver plus about one node per breakpoint
        cs = centre_stack(1e-5, 3000, 30000)
        @test length(cs.types) < length(g.r) <= length(cs.types) + length(rc) + 6
        # argument checks: drag law and slip conditions
        @test_throws ArgumentError FC.face_spec(1e-5, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.κl, s.ηl, s.ϕ, s.k,
                                                s.m_core, s.ρ_core, s.μ_core, s.κ_core; σ_Rr = -1.0)
        @test_throws ArgumentError FC.face_spec(1e-5, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.κl, s.ηl, s.ϕ, s.k,
                                                s.m_core, s.ρ_core, s.μ_core, s.κ_core; σ_R = [1e-5])
        @test_throws ArgumentError FC.face_spec(1e-5, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.κl, s.ηl, s.ϕ, s.k,
                                                s.m_core, s.ρ_core, s.μ_core, s.κ_core; σ_R = -1.0)
    end

    @testset "limited profile: steps stay at faces, fronts move continuously" begin
        # solid | mush | melt column with uniform classes (5000 and 5600 km on layer faces), in 100 km layers and in
        # the same layers split into halves. Measured (fitted cells, 1000/10000 m): k agrees to 1.6e-10; interpolated
        # across the faces it changes by 0.94 (output_files/veitchii_r1)
        ω = 1e-5; Rs = 6000e3; rC = 3000e3
        function steps_inputs(dr)
            r = collect(range(rC, Rs, step = dr)); x = 0.5 .* (r[1:end-1] .+ r[2:end]); N = length(x)
            ph = [xi < 5000e3 ? 0.0 : xi < 5600e3 ? 0.2 : 1.0 for xi in x]
            η = [xi < 5000e3 ? 1e20 : xi < 5600e3 ? 1e15 : 100.0 for xi in x]
            μ = ComplexF64[maxwellf(p >= 1 ? 1e10 : 5e10 * (1 - p)^2, η[j], ω) for (j, p) in enumerate(ph)]
            κdc = ComplexF64[p >= 1 ? 0 : 1e11 * (1 - p)^3 for p in ph]
            κc = fill(ComplexF64(1e11), N)
            return (r = r, ρ = 4000 .- 1000 .* ph, η = η, μ = μ, κc = κc, κdc = κdc, αB = 1 .- κdc ./ κc,
                    κl = fill(1e10, N), ϕ = ph, k = [0 < p < 1 ? 1e-9 * p^2 : 0.0 for p in ph])
        end
        fspec(s, pr; ω = ω) = FC.face_spec(ω, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.κl, 1.0, s.ϕ, s.k,
                                           4π / 3 * rC^3 * 1e4, 1e4, 0.1 + 0im, 5e11 + 0im; σ_R = 1e-4,
                                           dr_min = 1000, dr_max = 10000, porosity_thresh = 1e-5, visc_fluid = 1e8,
                                           profile = pr)
        spec(dr, pr) = fspec(steps_inputs(dr), pr)
        kk(dr, pr) = FC.face_solve_column(spec(dr, pr); n = 2, cell_rule = :slaved).k
        k1, k2 = kk(100e3, :limited), kk(50e3, :limited)
        @test abs(k2 - k1) / abs(k1) < 1e-8
        @test imag(k1) < 0
        # classes uniform in their layers: constant layers give the same column
        @test abs(kk(100e3, :layers) - k1) / abs(k1) < 1e-8

        # the class boundaries are the input faces, each side a node with its own layer's material: the mush node
        # below the fluid face keeps the mush porosity, not the melt's
        fs = spec(100e3, :limited)
        g = fs.grid
        @test fs.material.p.lim
        @test fs.info.r_fluid ≈ 5600e3 rtol = 1e-11
        links = findall(g.link)
        @test [g.r[i] for i in links] ≈ [5000e3, 5600e3] rtol = 1e-12
        @test [(g.types[i], g.types[i+1]) for i in links] == [(:solid, :mush), (:mush, :fluid)]
        @test fs.mat[links[2]].ϕ == 0.2 && fs.mat[links[2]+1].ϕ == 0.0
        @test fs.mat[links[1]+1].ϕ == 0.2

        # enclosed mass: exact for the stepped density (constant within each class here)
        s = steps_inputs(100e3)
        p = fs.material.p
        Mex = 4π / 3 * rC^3 * 1e4 + sum(4π / 3 * s.ρ[j] * (s.r[j+1]^3 - s.r[j]^3) for j in eachindex(s.ρ))
        @test FC.enclosed_mass(p, Rs) ≈ Mex rtol = 1e-12
        # discrimination: a profile interpolated across the steps moves mass across the faces
        pint = FC.layer_profile(s.r, s.ρ, s.η, s.ϕ, s.k, s.κl, 4π / 3 * rC^3 * 1e4)
        @test abs(FC.enclosed_mass(pint, Rs) / Mex - 1) > 1e-9
        @test issubset(s.r, p.knots)

        # inside a linear run the profile is the linear interpolant: porosity halfway between two mush centres
        sm = merge(s, (ϕ = [0.1 + 0.001 * j for j in eachindex(s.ϕ)] .* (s.ϕ .== 0.2) .+ s.ϕ .* (s.ϕ .!= 0.2),))
        ms = FC.ColumnMaterial(FC.layer_profile(sm.r, sm.ρ, sm.η, sm.ϕ, sm.k, sm.κl, 1e23; lim = true), ω, s.μ, s.κc,
                               s.κdc, fill(1e-4, length(s.ρ)), zeros(length(s.ρ)), 1.0, 1e-5, 1e8, :viscosity)
        j = findfirst(==(0.2), s.ϕ) + 2
        @test FC.values_at(ms, s.r[j+1]).ϕ ≈ 0.5 * (sm.ϕ[j] + sm.ϕ[j+1]) rtol = 1e-14
        # at the melt face each side keeps its own layer (`below`: the top mush layer continues its trend). Density
        # and viscosity are uniform up to the face, so the joint closure keeps the step; porosity alone would close
        # θ = (2 dL / Δ)^2 = 8.4e-6 of the gap
        jt = findlast(==(0.2), s.ϕ)
        Lt = sm.ϕ[jt] + 0.0005; θt = (2 * 0.001 / (1 - sm.ϕ[jt]))^2
        @test FC.values_at(ms, 5600e3).ϕ == 1.0
        @test FC.values_at(ms, 5600e3; below = true).ϕ ≈ Lt rtol = 1e-12
        @test ms.p.θ[jt] == 0
        Lϕ, Rϕ = CMNF.limited_faces(ms.p.rc, ms.p.rb, sm.ϕ, false)
        @test Lϕ[jt] ≈ Lt + θt * (1 - Lt) rtol = 1e-12
        @test abs(Lϕ[jt] - Lt) > 2e-6
        @test Rϕ[jt] == 1.0

        # viscosity front (mush below, melt above, 100 km wide) rising through 50 km layers: the fluid base follows
        # the front; constant layers leave it on a face 10-20 km away (output_files/front_fix)
        rF = collect(3000e3:50e3:6000e3); xF = 0.5 .* (rF[1:end-1] .+ rF[2:end]); NF = length(xF)
        function front(rf)
            v = clamp.(0.5 .+ (xF .- rf) ./ 100e3, 0, 1)
            η = 10 .^ (14 .- 12 .* v); ϕ = 0.3 .+ 0.7 .* v
            μ = ComplexF64[maxwellf(1e10 * (1 - 0.9p), e, 1e-4) for (e, p) in zip(η, ϕ)]
            κdc = ComplexF64[p >= 0.99 ? 0 : 1e11 * (1 - p)^3 for p in ϕ]; κc = fill(ComplexF64(1e11), NF)
            return (r = rF, ρ = fill(3500.0, NF), η = η, μ = μ, κc = κc, κdc = κdc, αB = 1 .- κdc ./ κc,
                    κl = fill(1e10, NF), ϕ = ϕ, k = [p < 0.99 ? 1e-9 * p^2 : 0.0 for p in ϕ])
        end
        rfs = (5630e3, 5640e3, 5660e3, 5670e3)
        @test all(abs(fspec(front(rf), :limited; ω = 1e-4).info.r_fluid - rf) < 5e3 for rf in rfs)
        @test all(abs(fspec(front(rf), :layers; ω = 1e-4).info.r_fluid - rf) > 9e3 for rf in rfs)

        # a step of the profile inside one class is a node pair joined by a link, each node with its own side: front
        # at 5615 km, permeability and drained modulus of the front layer step to the melt's zero at the 5650 km face
        # inside the fluid (a log profile keeps its step at a zero). A shared node gives the cell below the upper
        # value, a first-order error that tripled the adapted grid at this front
        ff = fspec(front(5615e3), :limited; ω = 1e-4); gf = ff.grid
        same = [i for i in findall(gf.link) if gf.types[i] === gf.types[i+1]]
        @test any(gf.r[i] ≈ 5650e3 && gf.types[i] === :fluid for i in same)
        for i in same
            x = gf.r[i]; Plo, Phi = ff.pieces[gf.piece[i]], ff.pieces[gf.piece[i+1]]
            @test FC.stepped(FC.values_at(ff.material, x; below = true), FC.values_at(ff.material, x))
            @test ff.mat[i].Kd != ff.mat[i+1].Kd
            # each node continues its own piece (1 m inside it)
            @test ff.mat[i].Kd ≈ FC.material_at(ff.material, x - 1.0, Plo).Kd rtol = 1e-5
            @test ff.mat[i+1].Kd ≈ FC.material_at(ff.material, x + 1.0, Phi).Kd rtol = 1e-5
        end
        # uniform classes: the steps are class boundaries, no extra links
        @test count(spec(100e3, :limited).grid.link) == 2
        na, _ = FC.adapt_nodes(w -> fspec(front(5615e3), :limited; ω = w), [1e-4]; tol = 1e-4, passes = 3,
                               keep = rF[2:end-1], cell_rule = :slaved)
        ni, _ = FC.adapt_nodes(w -> fspec(front(5615e3), :interpolated; ω = w), [1e-4]; tol = 1e-4, passes = 3,
                               keep = rF[2:end-1], cell_rule = :slaved)
        @test length(na) < 1.3 * length(ni)

        @test_throws ArgumentError spec(100e3, :classes)
        @test_throws ArgumentError FC.layer_profile(s.r, s.ρ, s.η, s.ϕ, s.k, s.κl, 1e23; step = [true])
    end

    @testset "homogeneous sphere: second order (trapezoidal), fourth order (Hermite-Simpson)" begin
        ω = 1e-5
        kex = sphere_face_exact(sphere_face(10e3, ω))
        hs = [300e3, 100e3, 30e3]
        et = [abs(FC.face_solve(sphere_face(h, ω), 2).k - kex) / abs(kex) for h in hs]
        es = [abs(FC.face_solve(sphere_face(h, ω), 2; cell_rule = :simpson).k - kex) / abs(kex) for h in hs]
        @test all(1.9 .< orderf(hs, et) .< 2.1)
        @test all(3.7 .< orderf(hs, es) .< 4.2)
        @test es[1] < 1e-7
        # nodes on the faces remove the half-cell extrapolations of the centre-node solver: at 100 km cells the
        # trapezoidal error is far below that solver's 3.05e-4
        @test et[2] < 3e-5
    end

    @testset "solid | mush | fluid stack: interfaces, energy theorem, passivity" begin
        for ω in (1e-7, 1e-5, 1e-3)
            fs = face_stack(ω, 300, 3000)
            sol = FC.face_solve(fs, 2)
            s = FC.face_solve_column(fs; n = 2)
            @test sol.finite
            @test abs(s.closure - 1) < 2e-3
            @test s.passive
            g = fs.grid; y = sol.y; w = sol.w
            for i in findall(g.link)
                lo, hi = g.types[i], g.types[i+1]
                scaleU = maximum(abs.(y[1, :]))
                if (lo, hi) == (:solid, :mush)
                    @test abs(w[i+1]) < 1e-10 * maximum(abs.(w))                 # closed pores above the solid
                    @test abs(y[1, i] - y[1, i+1]) < 1e-10 * scaleU               # welded matrix
                elseif (lo, hi) == (:mush, :fluid)
                    @test abs(y[1, i] + w[i] - y[1, i+1]) < 1e-10 * scaleU        # U- + W- = U+ (open pores)
                    @test abs(y[7, i] + y[3, i+1]) < 1e-10 * maximum(abs.(y[3, :])) # P- + X+ = 0
                    @test abs(y[4, i]) < 1e-10 * maximum(abs.(y[4, :]))           # free slip, mush side
                    @test abs(y[4, i+1]) < 1e-10 * maximum(abs.(y[4, :]))         # free slip, fluid side
                end
            end
        end
    end

    @testset "face nodes against the centre-node solver" begin
        # same continuous problem: the centre-node solver on a fine grid against the face-node solver on a grid ten
        # times coarser (measured 5e-7 and 2e-6 at the two frequencies)
        for ω in (1e-6, 1e-4)
            kf = FC.face_solve(face_stack(ω, 300, 3000; profile = :layers), 2).k
            kc = CC.column_solve(centre_stack(ω, 30, 300), 2).k
            @test abs(kf - kc) / abs(kc) < 2e-5
            @test sign(imag(kf)) == sign(imag(kc)) == -1
        end
    end

    @testset "layered stack without mush (solid and fluid): fourth order with Hermite-Simpson cells" begin
        # porosity threshold above every porosity: no mush; 30 input layers, so the material has 30 kinks, all on
        # nodes. Measured at 1e-4 rad/s: Hermite-Simpson changes by 7e-9 from 3000/30000 m (272 nodes) to 300/3000 m
        # (2576 nodes); the trapezoidal rule by 6e-5, converging at second order
        ω = 1e-4
        s = stack_inputs(ω)
        spec(a, b) = FC.face_spec(ω, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.κl, s.ηl, s.ϕ, s.k, s.m_core, s.ρ_core,
                                  s.μ_core, s.κ_core; merge(face_kw(a, b), (porosity_thresh = 1.0,))...)
        fss = [spec(a, b) for (a, b) in ((3000, 30000), (1000, 10000), (300, 3000))]
        @test all(fs -> !any(==(:mush), fs.grid.types), fss)
        kt = [FC.face_solve(fs, 2).k for fs in fss]
        ks = [FC.face_solve(fs, 2; cell_rule = :simpson).k for fs in fss]
        et = abs(kt[1] - kt[3]) / abs(kt[3]); es = abs(ks[1] - ks[3]) / abs(ks[3])
        @test es < 3e-8
        @test et > 1e-5
        @test et > 1000 * es
        # trapezoidal: second order (successive differences fall by about (dr ratio)^2 = 9 to 11)
        @test 5 < abs(kt[1] - kt[2]) / abs(kt[2] - kt[3]) < 20
        # both rules converge to the same k
        @test abs(kt[3] - ks[3]) / abs(ks[3]) < 1e-6
    end

    @testset "solid | mush | fluid stack with resolved poroelastic layers: fourth order" begin
        # at 1e-9 rad/s the pressure-diffusion length in the mush exceeds the cells, so the mush has no unresolved
        # fast mode and the Hermite-Simpson cells keep their order across the solid | mush | fluid interfaces
        ω = 1e-9
        fss = [face_stack(ω, a, b) for (a, b) in ((3000, 30000), (1000, 10000), (300, 3000))]
        @test all(fs -> count(==(:mush), fs.grid.types) > 10, fss)
        ks = [FC.face_solve(fs, 2; cell_rule = :simpson).k for fs in fss]
        kt = [FC.face_solve(fs, 2).k for fs in fss]
        es = abs(ks[1] - ks[3]) / abs(ks[3]); et = abs(kt[1] - kt[3]) / abs(kt[3])
        @test es < 1e-7
        @test et > 100 * es
        @test abs(kt[3] - ks[3]) / abs(ks[3]) < 1e-5
    end

    @testset "fast/slow split of a stiff node matrix" begin
        fs = stiff_stack(1e-4, 3000, 30000)
        sc = fs.scales; ωs = fs.σ / sc.ω0
        im = findfirst(==(:mush), fs.grid.types)
        A = FC.node_matrix(fs.mat[im], fs.grid.r[im], :mush, ωs, 2, sc; inertial_terms = true)
        sp = FC.schur_point(A); vals = sp.vals
        S, _ = FC.split_point(sp, zeros(ComplexF64, 8, 8), 2)
        @test abs(vals[2]) / abs(vals[3]) > 100                         # a separated fast pair
        @test opnorm(S.Π * S.Π - S.Π) < 1e-7 * opnorm(S.Π)
        @test opnorm(S.Π * A - A * S.Π) < 1e-12 * opnorm(A)
        @test opnorm(S.L * S.R - I) < 1e-12
        @test norm(A * S.R - S.R * Diagonal(S.λ)) < 1e-12 * opnorm(A)
        # one decaying each way, and the poroelastic pair lives in P and W: those slots leave the slow coordinates
        @test count(real.(S.λ) .< 0) == 1
        @test sort(FC.dropped_slots(S.R, S.L, 1, 1, 8)) == [4, 8]
    end

    @testset "block kernels: hand loops (M <= 8) and LAPACK (M > 8) solve the same systems" begin
        for M in (8, 20)                                # one size on each side of SMALL_BLOCK
            A = [1 / (a + b + 0.5) + (a == b ? 2.0 : 0.0) + 1im * sin(a - 2b) for a in 1:M, b in 1:M]
            x = ComplexF64[cos(a) + 1im * a / M for a in 1:M]
            W = copy(A); piv = zeros(Int, M)
            @test FC.lu_small!(W, piv, M)
            @test norm(FC.lu_solve!(copy(x), W, piv, M) - A \ x) < 1e-12 * norm(A \ x)
            @test norm(FC.lu_solve_t!(copy(x), W, piv, M) - transpose(A) \ x) < 1e-12 * norm(A \ x)
            Xr = hcat(x, conj.(x), x .* (1:M))                     # several right-hand sides at once
            @test norm(FC.lu_solve!(copy(Xr), W, piv, M) - A \ Xr) < 1e-12 * norm(A \ Xr)
            @test norm(FC.lu_solve_t!(copy(Xr), W, piv, M) - transpose(A) \ Xr) < 1e-12 * norm(A \ Xr)
            # a singular matrix is refused
            Ws = copy(A); Ws[:, 2] .= 0
            @test !FC.lu_small!(Ws, piv, M)
        end
    end

    @testset "continued split: same projector and derivative as the Schur form" begin
        # smooth family A(x) = V(x) diag(λ(x)) V(x)^-1 with a fast pair +-1e4 and six slow eigenvalues of order one,
        # so that A' is known exactly
        M = 8
        V0 = Matrix{ComplexF64}(I, M, M) .+ 0.3 .* [sin(1.0 + 3a + 7b) + 1im * cos(2.0 + 5a - b) for a in 1:M, b in 1:M]
        V1 = 0.2 .* [cos(0.5 + a * b) + 0.5im * sin(a - 2b) for a in 1:M, b in 1:M]
        slow = ComplexF64[3.0, -2.0, 1 + 1im, -1 + 0.5im, 0.5, -0.3 - 0.2im]
        λf(x) = ComplexF64[1e4 * (1 + 0.1x) + 50im, -1e4 * (1 + 0.1x) + 30im]
        Df(x) = Diagonal(vcat(λf(x), slow .* (1 + 0.2x)))
        Dp(x) = Diagonal(vcat(ComplexF64[1e3, -1e3], slow .* 0.2))
        Vf(x) = V0 .+ x .* V1
        Af(x) = Vf(x) * Df(x) / Vf(x)
        Apf(x) = (V1 * Df(x) + Vf(x) * Dp(x) - Af(x) * V1) / Vf(x)
        x0, x1 = 0.3, 0.32
        S0, _ = FC.split_point(FC.schur_point(Af(x0)), Apf(x0), 2)
        sp1 = FC.schur_point(Af(x1))
        S1, Πp1 = FC.split_point(sp1, Apf(x1), 2)
        pr = FC.refine_pairs(Af(x1), S0.λ, S0.R, S0.L)
        @test pr !== nothing
        λ1, R1, L1 = pr
        # the same two eigenvalues (sorted by real part) to rounding of a matrix of norm 1e4
        @test maximum(abs.(sort(λ1, by = real) .- sort(λf(x1), by = real))) < 1e-9 * 1e4
        St = FC.pairs_split(λ1, R1, L1)
        @test opnorm(L1 * R1 - I) < 1e-12
        @test opnorm(St.Π - S1.Π) < 1e-10 * opnorm(S1.Π)
        @test opnorm(St.F - S1.F) < 1e-10 * opnorm(S1.F)
        Πpt = FC.projector_derivative_pairs(Af(x1), Apf(x1), St)
        @test opnorm(Πpt - Πp1) < 1e-9 * opnorm(Πp1)
        # the derivative of a projector has no fast-fast and no slow-slow block: Π Π' Π = 0
        @test opnorm(St.Π * Πpt * St.Π) < 1e-9 * opnorm(Πpt)
        # the bound is never below the slow spectral radius and, with 2^3 powers, within a modest factor of it
        pb = FC.slow_power(Af(x1), St); Yb = similar(pb.X)
        foreach(_ -> FC.tighten!(pb, Yb), 1:3)
        g = pb.b
        ρs = maximum(abs.(slow .* (1 + 0.2x1)))
        @test ρs <= g < 10 * ρs
        @test abs(sp1.vals[3]) <= g
        # a start whose eigenvalue is far off (three times the true one) is refused, not silently moved
        @test FC.refine_pairs(Af(x1), 3 .* S0.λ, S0.R, S0.L) === nothing
        # Hermite midpoint derivative: exact for a quartic, fourth order for a quintic
        Cs = [randn_c for randn_c in (V0, V1, V0 * V1, V1 * V1, V0 .- V1, V1 * V0)]
        poly(x, deg) = sum(Cs[k+1] .* x^k for k in 0:deg)
        dpoly(x, deg) = sum(k .* Cs[k+1] .* x^(k - 1) for k in 1:deg)
        h = 0.1
        Hm = FC.hermite_mid_derivative(poly(0.0, 4), dpoly(0.0, 4), poly(h, 4), dpoly(h, 4), h)
        @test opnorm(Hm - dpoly(h / 2, 4)) < 1e-12 * opnorm(dpoly(h / 2, 4))
        e5(h) = opnorm(FC.hermite_mid_derivative(poly(0.0, 5), dpoly(0.0, 5), poly(h, 5), dpoly(h, 5), h) -
                       dpoly(h / 2, 5))
        @test 14 < e5(0.1) / e5(0.05) < 18                                # error ratio 2^4
    end

    @testset "fitted group cell: exact for constant coefficients" begin
        fs = stiff_stack(1e-4, 3000, 30000)
        sc = fs.scales; ωs = fs.σ / sc.ω0; g = fs.grid
        i = findfirst(j -> g.types[j] === :mush && g.types[j+1] === :mush && !g.link[j], 1:length(g.r)-1)
        A0 = FC.node_matrix(fs.mat[i], g.r[i], :mush, ωs, 2, sc; inertial_terms = true)
        M = size(A0, 1)
        d = FC.cell_frame(A0); Ã = FC.to_frame(A0, d)
        sp = FC.schur_point(Ã)
        # a cell in which the weaker fast mode decays by exp(-60), past the group threshold exp(-40)
        H = 60 / minimum(abs.(real.(sp.vals[1:2])))
        ca = FC.fast_candidates(sp.vals, H; tau = 2.0, gap = 4.0, M = M)
        @test !isempty(ca) && ca[1] == (2, 1)
        S, Πp = FC.split_point(sp, zeros(ComplexF64, M, M), 2)
        @test FC.group_cell(S, S, S, H, 2.0)
        @test !FC.group_cell(S, S, S, 30 / minimum(abs.(real.(sp.vals[1:2]))), 2.0)   # decay exp(-30) only
        upper = FC.block_layout(:mush, FC.Chain(2)).upper
        kept = setdiff(1:M, FC.dropped_slots(hcat(S.G.Ru, S.G.Rd), vcat(S.G.Lu, S.G.Ld), 1, 1, M; upper = upper))
        Pa = FC.point_fit(Ã, S, Πp, kept; maxcond = 1e8)
        Pm = FC.point_fit(Ã, S, Πp, kept; maxcond = 1e8, full = false)
        Cu, Du, Cl, Dl = FC.fitted_rows_group(Pa, Pm, Pa, kept, H, M; upper = upper, colscale = 1 ./ d)
        # exact states by the matrix exponential, centred so that neither end overflows
        z = ComplexF64[1 + 0.3j + 0.1im * j^2 for j in 1:M]
        ya = exp(-A0 * (H / 2)) * z; yb = exp(A0 * (H / 2)) * z
        rel(C, D) = maximum(abs.(C * ya + D * yb) ./ (vec(sum(abs.(C), dims = 2)) .* norm(ya, Inf) .+
                                                   vec(sum(abs.(D), dims = 2)) .* norm(yb, Inf)))
        rf = max(rel(Cu, Du), rel(Cl, Dl))
        C, D = FC.simpson_cell(A0, A0, A0, H)
        rs = rel(C, D)
        # the fused solver rows are the dense cell's rows, split into upper and lower
        Su = FC.simpson_rows(A0, A0, A0, H, upper, similar(A0), similar(A0)); lo = setdiff(1:M, upper)
        @test opnorm(Su[1] - C[upper, :]) + opnorm(Su[2] - D[upper, :]) + opnorm(Su[3] - C[lo, :]) +
              opnorm(Su[4] - D[lo, :]) < 1e-12 * opnorm(C)
        @test rf < 1e-9
        @test rs > 1e3 * rf
        # the fast states above (~e^30) hide the slow rows; a purely slow exact state (slow eigenvectors propagated
        # analytically) checks them alone. Rows that froze the slow state across the cell would miss by its change.
        E = eigen(A0); sl = findall(x -> abs(x) * H < 1, E.values)
        cs = ComplexF64[1 + 0.3j + 0.1im * j^2 for j in eachindex(sl)]
        Vs = E.vectors[:, sl]
        ya = Vs * (exp.(-E.values[sl] * H / 2) .* cs); yb = Vs * (exp.(E.values[sl] * H / 2) .* cs)
        @test length(sl) == M - 2 && norm(ya - yb) > 1e-4 * norm(yb)   # the slow state changes over the cell
        rsl = max(rel(Cu, Du), rel(Cl, Dl))
        @test rsl < 1e-12
        yb = ya                                                        # frozen slow state: y_b = y_a (rel reads ya, yb)
        @test max(rel(Cu, Du), rel(Cl, Dl)) > 1e3 * rsl
        # without fast modes no cell is fitted and the slaved rule is plain Hermite-Simpson (to rounding: the two
        # stages form h from differently scaled radii; measured 3e-15)
        fsph = sphere_face(100e3, 1e-5)
        sF = FC.face_solve(fsph, 2; FIT...)
        @test all(==(0), sF.nfast)
        @test abs(sF.k - FC.face_solve(fsph, 2; cell_rule = :simpson).k) < 1e-13 * abs(sF.k)
    end

    @testset "fitted group cell: layer coupling of a turning fast subspace" begin
        # A(x) = T A0 T^-1 with T = exp((x - xm) K): the fast pair (+-1e4) turns with x (Π' = [K, Π]), and the exact
        # solutions are known in closed form, y = T(x) v exp(μ (x - xm)) with (A0 - K) v = μ v
        M = 8
        V0 = Matrix{ComplexF64}(I, M, M) .+ 0.3 .* [sin(1.0 + a + 2b) + 0.4im * cos(a * b) for a in 1:M, b in 1:M]
        A0 = V0 * Diagonal(ComplexF64[1e4 + 50im, -1e4 + 30im, 3.0, -2.0, 1 + 1im, -1 + 0.5im, 0.5, -0.3 - 0.2im]) / V0
        K0 = [cos(0.7a - 1.3b) + 0.2im * sin(a + b) for a in 1:M, b in 1:M]
        H = 60 / 1e4; xm = 0.4; xs = (xm - H / 2, xm, xm + H / 2)
        upper = FC.block_layout(:mush, FC.Chain(2)).upper
        # largest residual of the rows on the slow exact states, per row relative to its own scale; and of the rows on
        # the fast states relative to the state (a far-node row of a layer sees exp(-60) of it, not O(1))
        function residuals(K; drop = false)
            T(x) = exp((x - xm) .* K)
            Af(x) = T(x) * A0 / T(x)
            d = FC.cell_frame(Af(xm)); fr(X) = FC.to_frame(X, d)
            sp = [FC.split_point(FC.schur_point(fr(Af(x))), fr(K * Af(x) - Af(x) * K), 2) for x in xs]
            S = first.(sp); Πp = drop ? [zeros(ComplexF64, M, M) for _ in 1:3] : last.(sp)
            G = S[2].G
            kept = setdiff(1:M, FC.dropped_slots(hcat(G.Ru, G.Rd), vcat(G.Lu, G.Ld), 1, 1, M; upper = upper))
            P = [FC.point_fit(fr(Af(x)), S[q], Πp[q], kept; maxcond = 1e8, full = q != 2) for (q, x) in enumerate(xs)]
            R = FC.fitted_rows_group(P..., kept, H, M; upper = upper, colscale = 1 ./ d)
            E = eigen(A0 - K)
            rs = 0.0; rf = 0.0
            for j in 1:M
                ya = T(xs[1]) * E.vectors[:, j] * exp(-E.values[j] * H / 2)
                yb = T(xs[3]) * E.vectors[:, j] * exp(E.values[j] * H / 2)
                for (C, D) in ((R[1], R[2]), (R[3], R[4]))
                    res = abs.(C * ya + D * yb)
                    if abs(E.values[j]) * H < 1
                        rs = max(rs, maximum(res ./ (vec(sum(abs.(C), dims = 2)) .* norm(ya, Inf) .+
                                                     vec(sum(abs.(D), dims = 2)) .* norm(yb, Inf))))
                    else
                        rf = max(rf, maximum(res ./ (vec(sum(abs.(C) .+ abs.(D), dims = 2)) .* max(norm(ya, Inf), norm(yb, Inf)))))
                    end
                end
            end
            return rs, rf, minimum(FC.separation(S[q], last(sp[q])) for q in 1:3)
        end
        r0 = residuals(zeros(ComplexF64, M, M))
        r1 = residuals(K0); r1d = residuals(K0; drop = true)
        r10 = residuals(10 .* K0)
        # without turning the cell is exact, the fast rows to exp(-60)
        @test r0[1] < 1e-11 && r0[2] < 1e-12
        # the layer coupling (Kmap, Dev) removes the first-order error of a turning subspace: dropping Π' leaves it
        @test r1[1] < 1e-6 && r1d[1] > 1e4 * r1[1]
        # what is left is second order in |Π'| / |λ_fast|, independent of h, and bounded through the `sep` gate:
        # ten times the turning rate gives about 10^2 times the residual (measured 3.3e-8 and 1.9e-6)
        @test 20 < r10[1] / r1[1] < 200
        @test r1[3] > 1e3 > r10[3]               # the faster turning fails the default separation gate
        # the fast rows (zero layer amplitude at the far node) neglect the coupling between the upward and downward
        # groups: first order in |Π'| / |λ_fast|, about 0.19 / separation (measured 3.6e-5 and 3.4e-4)
        @test r1[2] < 1e-4 && 5 < r10[2] / r1[2] < 20
    end

    @testset "fitted cells through thin boundary layers: order, energy closure" begin
        # permeability lowered 1e4 times: the poroelastic layers are far thinner than the cells. Every mush layer that
        # decays by more than exp(-80) per cell is fitted (tau = 80, the smallest tau at which the group test is the
        # candidate test); plain Hermite-Simpson converges about first order there
        ω = 1e-4
        fss = [stiff_stack(ω, a, b) for (a, b) in ((3000, 30000), (1000, 10000), (300, 3000))]
        sf = [FC.face_solve_column(fs; n = 2, FIT..., tau = 80.0) for fs in fss]
        ks = [FC.face_solve(fs, 2; cell_rule = :simpson).k for fs in fss]
        kf = getfield.(sf, :k)
        @test all(s -> count(>(0), s.sol.nfast) > 10, sf)
        @test all(s -> all(i -> s.sol.nfast[i] == 0 || s.sol.types[i+1] === :mush, eachindex(s.sol.nfast)), sf)
        @test abs(kf[1] - kf[3]) / abs(kf[3]) < 2e-8
        @test abs(kf[2] - kf[3]) / abs(kf[3]) < 1e-9
        @test abs(ks[2] - ks[3]) / abs(ks[3]) > 1e-9                    # plain Hermite-Simpson is not converged
        @test abs(ks[2] - ks[3]) > 5 * abs(kf[2] - kf[3])
        @test all(s -> abs(s.closure - 1) < 2e-5, sf)
        @test all(s -> s.passive, sf)
        # continued splits (default) against Schur forms at every point: the same cells, k within the truncation
        # error of the Hermite midpoint derivative; most fitted cells take the continued route
        fs = fss[2]
        kS = FC.face_solve(fs, 2; FIT..., tau = 80.0, fit_track = false)
        kH = sf[2].sol
        @test kS.nfast == kH.nfast
        @test count(c -> c isa FC.FittedCell && c.route === :tracked, kH.cellinfo) > count(>(0), kH.nfast) ÷ 2
        @test all(c -> !(c isa FC.FittedCell) || c.route === :schur, kS.cellinfo)
        @test abs(kH.k - kS.k) / abs(kS.k) < abs(kf[2] - kf[3]) / abs(kf[3]) + 1e-12
    end

    @testset "chains of degrees: uncoupled blocks reproduce the single-degree solves" begin
        @test_throws ArgumentError FC.Chain([2, 2], [2])
        @test_throws ArgumentError FC.Chain([2, 4], [3])
        lay = FC.block_layout(:mush, FC.Chain([2, 4], [2]))
        @test lay.M == 16 && lay.upper == [1, 2, 3, 4, 9, 10, 11, 12]
        fs = stiff_stack(1e-4, 3000, 30000)
        rel(a, b) = abs(a - b) / abs(b)
        # trapezoid identical; Hermite-Simpson differs by rounding amplified by the unfitted mush cells at 3 km (1.4e-10
        # in k, 2.1e-9 in the heating; its floor: eliminations of one degree differ by 1.6e-9); fitted cells in between
        for (rule, tol) in (((cell_rule = :trapezoid,), 1e-13), ((cell_rule = :simpson,), 1e-9), (FIT, 1e-11))
            s2 = FC.face_solve_column(fs; n = 2, rule...)
            s4 = FC.face_solve_column(fs; n = 4, rule...)
            c = FC.face_solve_column(fs; n = 2, rule..., degrees = [2, 4], forced = [2, 4])
            @test rel(c.sol.ks[1], s2.k) < tol
            @test rel(c.sol.ks[2], s4.k) < tol
            @test rel(c.heating.P_total, s2.heating.P_total + s4.heating.P_total) < 10tol
            @test count(>(0), c.sol.nfast) == count(>(0), s2.sol.nfast)
            # an unforced degree responds with exactly nothing, whatever the block order
            c1 = FC.face_solve(fs, 2; rule..., degrees = [4, 2], forced = [2])
            @test rel(c1.k, s2.k) < tol
            @test abs(c1.ks[1]) < 1e-14
        end
        # the fitted cells of the chain carry the pressure pairs of both degrees (nearly equal eigenvalues)
        c = FC.face_solve(fs, 2; FIT..., degrees = [2, 4], forced = [2])
        fitted = filter(x -> x isa FC.FittedCell, c.cellinfo)
        @test !isempty(fitted) && all(x -> x.nf == 4, fitted)
    end

    @testset "dropped slots and group bases for clustered fast modes" begin
        fs = stiff_stack(1e-4, 3000, 30000)
        sc = fs.scales; ωs = fs.σ / sc.ω0
        im = findfirst(==(:mush), fs.grid.types)
        ch = FC.Chain([2, 4], [2])
        A = FC.node_matrix(fs.mat[im], fs.grid.r[im], :mush, ωs, ch, sc; inertial_terms = true)
        d = FC.cell_frame(A); Ã = FC.to_frame(A, d)
        S, _ = FC.split_point(FC.schur_point(Ã), zeros(ComplexF64, 16, 16), 4)
        G = S.G
        # the four pressure modes of the two degrees: magnitudes equal to 1.2e-6 relative (measured)
        @test G.nu == 2
        λs = sort(abs.(S.λ))
        @test (λs[end] - λs[1]) / λs[end] < 1e-4
        # group bases are biorthonormal and invariant, and together give the fast projector I - Π
        Rf = hcat(G.Ru, G.Rd); Lf = vcat(G.Lu, G.Ld)
        @test opnorm(Lf * Rf - I) < 1e-10
        @test opnorm(Ã * G.Ru - G.Ru * G.Λu) < 1e-10 * opnorm(Ã) * opnorm(G.Ru)
        @test opnorm(Rf * Lf - (I - S.Π)) < 1e-9 * opnorm(I - S.Π)
        # greedy dropped slots (forced by maxcomb = 0) find the P and W slots of both blocks, as the exhaustive search
        Dg = FC.dropped_slots(Rf, Lf, 2, 2, 16; upper = FC.block_layout(:mush, ch).upper, maxcomb = 0)
        De = FC.dropped_slots(Rf, Lf, 2, 2, 16; upper = FC.block_layout(:mush, ch).upper)
        @test Dg == sort(De) == [4, 8, 12, 16]
        # large chain (M = 82, 9 + 16 fast modes): the Int64 product of the two subset counts wraps to a negative
        # number, which passed the maxcomb test and materialised ~1e19 subsets; counted exactly, the greedy rule runs
        Mb, nd, nu = 82, 9, 16
        @test binomial(41, nd) * binomial(41, nu) < 0 < 5000 < binomial(big(41), nd) * binomial(big(41), nu)
        Rb = [sin(0.7a + 1.3b) + 1im * cos(0.4a - b) for a in 1:Mb, b in 1:nd+nu]
        Lb = [cos(1.1a - 0.3b) - 1im * sin(a + 0.9b) for a in 1:nd+nu, b in 1:Mb]
        Db = FC.dropped_slots(Rb, Lb, nu, nd, Mb)
        @test Db == sort(FC.dropped_slots(Rb, Lb, nu, nd, Mb; maxcomb = 0))
        @test allunique(Db) && count(<=(41), Db) == nd && count(>(41), Db) == nu
        # for distinct eigenvalues the group form equals the pairs: F_u = R_u Λ_u^-1 L_u from either
        A1r = FC.node_matrix(fs.mat[im], fs.grid.r[im], :mush, ωs, 2, sc; inertial_terms = true)
        A1 = FC.to_frame(A1r, FC.cell_frame(A1r))
        S1, _ = FC.split_point(FC.schur_point(A1), zeros(ComplexF64, 8, 8), 2)
        Gp = FC.pair_groups(S1.λ, S1.R, S1.L)
        Fu(g) = g.Ru * (g.Λu \ g.Lu)
        @test opnorm(Fu(S1.G) - Fu(Gp)) < 1e-10 * opnorm(Fu(Gp))
    end

    @testset "continued groups: same split and derivative as the Schur form, chains on the continued route" begin
        fs = stiff_stack(1e-4, 3000, 30000)
        sc = fs.scales; ωs = fs.σ / sc.ω0; g = fs.grid
        ch = FC.Chain([2, 4], [2])
        i = findfirst(j -> g.types[j] === :mush && g.types[j+1] === :mush && !g.link[j], 1:length(g.r)-1)
        A0 = FC.node_matrix(fs.mat[i], g.r[i], :mush, ωs, ch, sc; inertial_terms = true)
        A1 = FC.node_matrix(fs.mat[i+1], g.r[i+1], :mush, ωs, ch, sc; inertial_terms = true)
        d = FC.cell_frame(A0); Ã0 = FC.to_frame(A0, d); Ã1 = FC.to_frame(A1, d)
        Ap = (Ã1 .- Ã0) ./ ((g.r[i+1] - g.r[i]) / sc.R0)          # any derivative serves to compare the two forms
        S0, _ = FC.split_point(FC.schur_point(Ã0), Ap, 4)
        S1, Πp1 = FC.split_point(FC.schur_point(Ã1), Ap, 4)
        @test FC.clustered(S0)
        St = FC.refine_groups(Ã1, S0.G)
        @test St !== nothing
        @test opnorm(St.Π - S1.Π) < 1e-10 * opnorm(S1.Π)
        @test opnorm(FC.fast_apply(St, Matrix{ComplexF64}(I, size(St.Π)...)) - S1.F) < 1e-10 * opnorm(S1.F)
        Πpg = FC.projector_derivative_groups(Ã1, Ap, St.G)
        @test opnorm(Πpg - Πp1) < 1e-8 * opnorm(Πp1)
        # a group whose mean would move by more than half is refused
        Gbad = merge(S0.G, (Λu = 3 .* S0.G.Λu,))
        @test FC.refine_groups(Ã1, Gbad) === nothing
        # for one degree the block derivative is the pair one
        B0 = FC.to_frame(FC.node_matrix(fs.mat[i+1], g.r[i+1], :mush, ωs, 2, sc; inertial_terms = true), d[1:8])
        Sp, _ = FC.split_point(FC.schur_point(B0), zeros(ComplexF64, 8, 8), 2)
        Bp = Ap[1:8, 1:8]
        @test opnorm(FC.projector_derivative_groups(B0, Bp, Sp.G) - FC.projector_derivative_pairs(B0, Bp, Sp)) <
              1e-9 * opnorm(FC.projector_derivative_pairs(B0, Bp, Sp))
        # chains: the fitted cells take the continued route and agree with Schur forms at every point
        cT = FC.face_solve(fs, 2; FIT..., degrees = [2, 4], forced = [2, 4])
        cS = FC.face_solve(fs, 2; FIT..., degrees = [2, 4], forced = [2, 4], fit_track = false)
        ci = filter(x -> x isa FC.FittedCell, cT.cellinfo)
        @test count(x -> x.route === :tracked, ci) > length(ci) ÷ 2
        @test cT.nfast == cS.nfast
        @test maximum(abs.(cT.ks .- cS.ks) ./ abs.(cS.ks)) < 1e-10
    end

    @testset "slow matrix of clustered fast modes from the group bases" begin
        fs = stiff_stack(1e-4, 3000, 30000)
        sc = fs.scales; ωs = fs.σ / sc.ω0; g = fs.grid
        i = findfirst(j -> g.types[j] === :mush && g.types[j+1] === :mush && !g.link[j], 1:length(g.r)-1)
        B0r = FC.node_matrix(fs.mat[i+1], g.r[i+1], :mush, ωs, 2, sc; inertial_terms = true)
        d = FC.cell_frame(B0r); B0 = FC.to_frame(B0r, d)
        Bp = (B0 .- FC.to_frame(FC.node_matrix(fs.mat[i], g.r[i], :mush, ωs, 2, sc; inertial_terms = true), d)) ./
             ((g.r[i+1] - g.r[i]) / sc.R0)
        # two identical, uncoupled degree-2 blocks: the fast eigenvalues come in equal pairs (the pressure layers of
        # the degrees of a chain, which agree to 1e-6 and closer)
        Z8 = zeros(ComplexF64, 8, 8)
        A2 = [B0 Z8; Z8 B0]; Ap2 = [Bp Z8; Z8 Bp]
        Sp, Πpp = FC.split_point(FC.schur_point(B0), Bp, 2)
        S2, Πp2 = FC.split_point(FC.schur_point(A2), Ap2, 4)
        @test FC.clustered(S2)
        # the eigenvector back-substitution divides by differences of the diagonal: an exact repeat gives Inf or NaN
        @test !all(isfinite, FC.eigvecs_triu(ComplexF64[2 1 0.5; 0 2 0.3; 0 0 -1]))
        # the slow matrix of the doubled block is the single-block one twice (kept slots U V Phi X Y Psi per block,
        # measured 4e-17), and it does not read the eigenvectors: with them replaced by NaN (the failure seen in
        # 20-mode clusters, where the cell then fell back to plain rows) B, Dev and Kmap are unchanged
        k1 = [1, 2, 3, 5, 6, 7]; k2 = vcat(k1, k1 .+ 8)
        P1 = FC.point_fit(B0, Sp, Πpp, k1; maxcond = 1e8)
        P2 = FC.point_fit(A2, S2, Πp2, k2; maxcond = 1e8)
        Z6 = zeros(ComplexF64, 6, 6)
        @test opnorm(P2.B - [P1.B Z6; Z6 P1.B]) < 1e-12 * opnorm(P1.B)
        # point_fit forms everything from rank-nf corrections of Π = I - R L: against the dense definitions
        # B = G^-1 E0' (Π A Π - Π Π' + Π' F Π' Π) E0, L_s = G^-1 E0' Π, Dev = I - F Π' Π, Kmap = G^-1 E0' Π'
        Π2 = S2.Π; Gk = Π2[k2, k2]
        Bd = Gk \ (Π2 * A2 * Π2 - Π2 * Πp2 + Πp2 * S2.F * Πp2 * Π2)[k2, k2]
        @test opnorm(P2.B - Bd) < 1e-11 * opnorm(Bd)
        @test opnorm(P2.Ls - Gk \ Π2[k2, :]) < 1e-11 * opnorm(P2.Ls)
        @test opnorm(P2.Dev - (I - S2.F * Πp2 * Π2)) < 1e-12
        @test opnorm(P2.Kmap - Gk \ Πp2[k2, :]) < 1e-11 * opnorm(P2.Kmap)
        # a kept set whose G is singular (all four fast slots kept, slow slots dropped) is refused
        @test FC.point_fit(A2, S2, Πp2, [4, 8, 12, 16, 1, 2, 3, 5, 6, 7, 9, 10]; maxcond = 1e8) === nothing
        Snan = FC.FastSplit(S2.λ, fill(NaN + 0im, size(S2.R)), fill(NaN + 0im, size(S2.L)), S2.Π, S2.F, S2.G)
        Pn = FC.point_fit(A2, Snan, Πp2, k2; maxcond = 1e8)
        @test Pn !== nothing && all(isfinite, Pn.B) && all(isfinite, Pn.Dev)
        @test Pn.B == P2.B && Pn.Dev == P2.Dev && Pn.Kmap == P2.Kmap
        # blocks B and 3B: each group holds two modes with eigenvalues λ and 3λ. Its basis mixed by a non-unitary X
        # (same subspaces, Λ_u = X^-1 Λ_u X no longer diagonal, as for the degree-coupled groups of a rotating chain):
        # F Π' from the groups equals F Π' of the split, the per-mode form R (L ./ λ) Π' used before does not
        A3 = [B0 Z8; Z8 3 .* B0]; Ap3 = [Bp Z8; Z8 3 .* Bp]
        S3, Πp3 = FC.split_point(FC.schur_point(A3), Ap3, 4)
        X = ComplexF64[1 0.7; 0.2 1.3]
        G = S3.G
        @test G.nu == 2
        Gx = merge(G, (Ru = G.Ru * X, Lu = X \ G.Lu, Λu = X \ G.Λu * X))
        Sx = FC.group_split(Gx)
        ref = S3.F * Πp3
        Rg, Lg = FC.fast_factors(Sx, Πp3)
        @test opnorm(Rg * Lg - ref) < 1e-10 * opnorm(ref)
        @test opnorm(Sx.R * ((Sx.L ./ Sx.λ) * Πp3) - ref) > 0.1 * opnorm(ref)
        # for distinct eigenvalues (pairs) the group form is the per-mode one (measured 2e-16)
        Rp, Lp = FC.fast_factors(Sp, Πpp)
        @test opnorm(Rp * Lp - Sp.R * ((Sp.L ./ Sp.λ) * Πpp)) < 1e-12 * opnorm(Sp.F * Πpp)
        # projector derivative from the groups (one factorisation per group, refinement per mode) against the
        # Sylvester form of the Schur split, for a cluster of equal pairs and for a spread group (λ and 3λ, where the
        # refinement does not contract); measured 8e-10 and 1.3e-9
        @test opnorm(FC.projector_derivative_groups(A2, Ap2, S2.G) - Πp2) < 1e-8 * opnorm(Πp2)
        @test opnorm(FC.projector_derivative_groups(A3, Ap3, S3.G) - Πp3) < 1e-8 * opnorm(Πp3)
        # the shifted solve against a direct one: a shift next to the factorised one (refinement) and the two
        # eigenvalues of the spread group (half and 1.5 times the factorised shift), both orientations
        μ = tr(G.Λu) / 2
        Kf = μ .* (G.Ru * G.Lu) .- A3 + μ * I; piv = zeros(Int, 16)
        @test FC.lu_small!(Kf, piv, 16)
        b = ComplexF64[sin(1.3j) + 1im * cos(0.7j) for j in 1:16]
        for t in (μ * (1 + 1e-7), G.Λu[1, 1], G.Λu[2, 2]), tr in (false, true)
            Kt = t .* (I + G.Ru * G.Lu) .- A3
            xr = tr ? transpose(Kt) \ b : Kt \ b
            @test norm(FC.shifted_solve(A3, G.Ru, G.Lu, t, b, Kf, piv, tr) - xr) < 1e-12 * norm(xr)
        end
    end

    @testset "power bound of the spectral radius (gate and slow bound)" begin
        # non-normal bidiagonal matrix: eigenvalues 4 to 9, infinity norm 58; bounds 58, 57.4, 56.3, 39.2, 21.4, 14.2,
        # 11.3 for 0 to 6 squarings (measured)
        Ab = ComplexF64[(a == b ? 3.0 + a : 0.0) + (b == a + 1 ? 50.0 : 0.0) for a in 1:6, b in 1:6]
        ρ = maximum(abs, eigvals(Ab))
        p = FC.PowerBound(Ab); Y = similar(Ab); bs = [p.b]
        for _ in 1:6
            FC.tighten!(p, Y); push!(bs, p.b)
        end
        # never below the spectral radius, never growing, and much tighter than the norm after a few squarings
        @test all(>=(ρ * (1 - 1e-12)), bs) && issorted(bs; rev = true)
        @test bs[1] ≈ 58 && bs[end] < 0.5 * bs[1]
        # independent three-squaring bound: ||A^8||^(1/8)
        @test bs[4] ≈ opnorm(Ab^8, Inf)^(1 / 8) rtol = 1e-12
        # lazy test: the outcome of the full three-squaring bound, with fewer squarings when the target is loose
        q = FC.PowerBound(Ab); @test FC.bound_below!(q, 2 * bs[1], Y) && q.s == 0
        q = FC.PowerBound(Ab); @test FC.bound_below!(q, bs[4] * (1 + 1e-9), Y) && q.s == 3
        q = FC.PowerBound(Ab); @test !FC.bound_below!(q, 0.99 * bs[4], Y) && q.s == 3
        # a zero matrix has the bound zero
        @test FC.PowerBound(zeros(ComplexF64, 3, 3)).b == 0
    end
    @testset "goal-oriented error estimate and adapted node spacing" begin
        rel(a, b) = abs(a - b) / abs(b)
        fs = stiff_stack(1e-4, 3000, 30000)
        # the same radii give the same grid and the same solution
        f1 = FC.with_nodes(fs, fs.grid.r)
        @test f1.grid.r == fs.grid.r && f1.grid.link == fs.grid.link
        @test FC.face_solve(f1, 2; cell_rule = :slaved).k == FC.face_solve(fs, 2; cell_rule = :slaved).k
        # the halved grid keeps every node and link and adds one node per cell
        g2, parent = FC.halved_grid(fs)
        ncell = count(!, fs.grid.link)
        @test length(g2.r) == length(fs.grid.r) + ncell && count(g2.link) == count(fs.grid.link)
        @test all(x -> x in g2.r, fs.grid.r) && length(parent) == length(g2.r) - 1
        est = FC.face_error_estimate(fs)
        # the cell shares add up to k - k2 (the problem is linear), and the banded solve on the halved grid equals the
        # block recursion there to rounding
        @test abs(est.total - (est.k - est.k2)) < 1e-12 * abs(est.k)
        @test rel(est.k2, FC.face_solve(est.fs2, 2; cell_rule = :slaved).k) < 1e-11
        @test abs(sum(est.hshare) - (est.P - est.P2)) < 1e-10 * abs(est.P)
        # k - k2 predicts the error of k and of Im k against a fine grid (ratio within a factor 2)
        ref = FC.face_solve_column(stiff_stack(1e-4, 30, 300); n = 2, cell_rule = :slaved)
        @test 0.5 < abs(est.k - est.k2) / abs(est.k - ref.k) < 2
        @test 0.5 < abs(imag(est.k - est.k2)) / abs(imag(est.k - ref.k)) < 2
        # an adapted grid meets the tolerance in Im k and the total heating with far fewer nodes than the fixed grid
        # (solid | mush | fluid stack at 1e-5 rad/s, against the fixed 1000/10000 m grid)
        mk(a, b) = face_stack(1e-5, a, b)
        reff = FC.face_solve_column(mk(30, 300); n = 2, cell_rule = :slaved)
        for tol in (1e-5, 1e-6)
            radii, _ = FC.adapt_nodes(ω -> mk(3000, 30000), (1e-5,); tol = tol, passes = 4)
            sa = FC.face_solve_column(FC.with_nodes(mk(3000, 30000), radii); n = 2, cell_rule = :slaved)
            @test abs(imag(sa.k - reff.k)) / abs(imag(reff.k)) < tol
            @test abs(sa.heating.P_total - reff.heating.P_total) / reff.heating.P_total < tol
            @test length(radii) < length(mk(1000, 10000).grid.r) ÷ 2
        end
        # a final check estimates the returned grid again and refines it (never coarsens) while a goal is above tol:
        # one pass from the 3 / 30 km grid leaves 6.3e-5 at tol 1e-5, with the checks 1.8e-6 (measured)
        r1, _ = FC.adapt_nodes(ω -> mk(3000, 30000), (1e-5,); tol = 1e-5, passes = 1)
        rc, ec, err = FC.adapt_nodes(ω -> mk(3000, 30000), (1e-5,); tol = 1e-5, passes = 1, checks = 2)
        s1, sc = (FC.face_solve_column(FC.with_nodes(mk(3000, 30000), x); n = 2, cell_rule = :slaved) for x in (r1, rc))
        @test rel(imag(s1.k), imag(reff.k)) > 1e-5 && rel(imag(sc.k), imag(reff.k)) < 1e-5 && length(rc) > length(r1)
        @test err <= 1e-5 && err == FC.grid_error(ec) && ec[1].sol.r == FC.with_nodes(mk(3000, 30000), rc).grid.r
        @test isnan(FC.adapt_nodes(ω -> mk(3000, 30000), (1e-5,); tol = 1e-5, passes = 1)[3])
        @test_throws ArgumentError FC.target_sizes(est; tol = 1e-4, goal = :other)
        @test_throws ArgumentError FC.target_sizes(est; tol = 1e-4, goal = :layers)
        # heating per interior layer: the layers add up to the total for any edges, and with the edges kept as nodes
        # no cell straddles one (the layer heating is then the sum of its cells)
        st = FC.face_solve_column(mk(3000, 30000); n = 2, cell_rule = :slaved)
        edges = collect(range(st.sol.r[1], st.sol.r[end], length = 13))
        Ll = FC.layer_heating(st.heating, edges)
        @test abs(sum(Ll) - st.heating.P_total) < 1e-12 * st.heating.P_total
        @test all(>=(0), Ll)
        radii, _ = FC.adapt_nodes(ω -> mk(3000, 30000), (1e-5,); tol = 1e-5, passes = 2, keep = edges[2:end-1],
                                  goal = (:imk, :heat, :layers), edges = edges, layer_tol = 1e-4)
        fk = FC.with_nodes(mk(3000, 30000), radii)
        @test all(e -> any(x -> abs(x - e) <= 1.0, fk.grid.r), edges)
        # the spec built on the nodes directly is the same as the default spec moved to them
        si = stack_inputs(1e-5)
        fn = FC.face_spec(1e-5, si.r, si.ρ, si.η, si.μ, si.κc, si.κdc, si.κl, si.ηl, si.ϕ, si.k, si.m_core, si.ρ_core,
                          si.μ_core, si.κ_core; face_kw(3000, 30000)..., nodes = radii)
        @test fn.grid.r == fk.grid.r && fn.grid.link == fk.grid.link && fn.grid.types == fk.grid.types
        @test fn.mat == fk.mat && fn.grid.r != mk(3000, 30000).grid.r
        sk = FC.face_solve_column(fk; n = 2, cell_rule = :slaved)
        Lk = FC.layer_heating(sk.heating, edges); Lr = FC.layer_heating(reff.heating, edges)
        @test maximum(abs.(Lk .- Lr)) < 1e-5 * reff.heating.P_total
    end

    @testset "inertial liquid core: scaled Bessel functions at large imaginary argument" begin
        # 1 / j_n and j_{n+1} / j_n from exponentially scaled Bessel functions: equal to the direct formula where
        # that does not overflow (measured 6e-16), equal to the modified-Bessel ratio for x = i y, and 1 / j_n -> 0
        # where j_n overflows (|Im x| > ~700: degrees >= 6 of a self-gravitating core at tidal frequencies)
        md = 0.0
        for n in (2, 6, 12, 20), x in (3.0 + 0.5im, 0.2 + 40im, 1.0 + 300im, 5.0 + 650im)
            inv, rat = CMNF.sbessel_inv_ratio(n, x)
            jn = sbj(n, x); jn1 = sbj(n + 1, x)
            md = max(md, abs(inv - 1 / jn) * abs(jn), abs(rat - jn1 / jn) / abs(jn1 / jn))
        end
        @test md < 1e-13
        for n in (6, 20), y in (800.0, 2500.0)
            inv, rat = CMNF.sbessel_inv_ratio(n, complex(0.0, y))
            @test rat ≈ 1im * CMNF.besselix(n + 1.5, y) / CMNF.besselix(n + 0.5, y) rtol = 1e-12
            @test isfinite(inv) && abs(inv) < 1e-300
        end
        # whole solves on the test stack at low frequency: a liquid core is solved as "inertial-liquid" where that is
        # finite (the default route), and that tends to the static liquid core (forced interface route) as σ -> 0
        rel = Float64[]
        for σ in (1e-5, 3e-6)
            s = stack_inputs(σ)
            fs = FC.face_spec(σ, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.κl, s.ηl, s.ϕ, s.k, s.m_core, s.ρ_core,
                              s.μ_core, s.κ_core; merge(face_kw(3000, 30000), (porosity_thresh = 1.0,))...)
            @test fs.core == "liquid"
            ki = FC.face_solve(fs, 2; cell_rule = :simpson).k
            ks = FC.face_solve(fs, 2; cell_rule = :simpson, core_route = :interface).k
            @test isfinite(ki)
            push!(rel, abs(ki - ks) / abs(ks))
        end
        @test 0 < rel[1] < 2e-4 && rel[2] < rel[1] / 2
    end

    @testset "small liquid core at high degree: core rows of full rank, block sizes checked" begin
        # rigid mantle (1e20 Pa) over a static liquid core of radius 0.16 R, 4 km ocean at 1 % of the sea-water density:
        # the two regular core solutions differ in norm by about (r_C / R)^n, below the rank tolerance of an unscaled
        # null space from degree 20 on, which then gives the core one row too many (written past the elimination
        # buffers before the size check); with unit columns 3 rows at every degree
        R = 6.378e6; H = 4000.0; rc = 1.0e6; Nm = 6; No = 4; Nl = Nm + No; σ = 2e-4
        M = 9.81 * R^2 / Gc_face(); ρo = 10.22
        ρi = (M - 4π / 3 * (R^3 - (R - H)^3) * ρo) / (4π / 3 * (R - H)^3)
        r = vcat(collect(range(rc, R - H, length = Nm + 1)), collect(range(R - H, R, length = No + 1))[2:end])
        Kv = vcat(fill(ComplexF64(1e20), Nm), fill(ComplexF64(1e16), No))
        fs = FC.face_spec(σ, r, vcat(fill(ρi, Nm), fill(ρo, No)), vcat(fill(1e30, Nm), fill(1e-6, No)),
                          vcat(fill(ComplexF64(1e20), Nm), fill(1e-6im * σ, No)), Kv, Kv,
                          fill(1e16, Nl), 1.0, zeros(Nl), zeros(Nl), 4π / 3 * rc^3 * ρi, ρi, ComplexF64(0.0),
                          ComplexF64(1e20); σ_R = 1e-5, dr_min = 250, dr_max = 200000, core = "liquid",
                          porosity_thresh = 1.0, visc_fluid = 1e8)
        for n in (2, 12, 20, 30)
            B, info = FC.face_core_rows(fs, fs.σ / fs.scales.ω0, n, fs.grid.types[1]; core_route = :interface)
            @test size(B, 1) == 3
            Js = info.J ./ transpose(norm.(eachcol(info.J)))
            @test opnorm(FC.left_null_rows(info.J) * Js) < 1e-12
            # the unscaled null space loses the rank from degree 20 on (the failure this guards against)
            @test size(nullspace(permutedims(info.J)), 2) == (n >= 20 ? 4 : 3)
        end
        # block rows that are not square raise instead of writing out of bounds
        ch = FC.Chain(2)
        A = FC.face_node_matrices(fs, ch)
        Cu, Du, Cl, Dl, _, _ = FC.face_gap_rows(fs, A, ch; cell_rule = :simpson)
        B1, _, Bt, bt = FC.face_boundary_rows(fs, ch)
        N = length(fs.grid.r)
        z = FC.henyey_pivot!(FC.PivotWork(6), B1, Cu, Du, Cl, Dl, Bt, bt)
        @test z[N][FC.node_slots(fs.grid.types[N]) .== FC.SΨ][1] * fs.scales.Sd[6] ≈ 5 / fs.grid.r[N] rtol = 1e-10
        @test_throws DimensionMismatch FC.henyey_pivot!(FC.PivotWork(6), vcat(B1, B1[1:1, :]), Cu, Du, Cl, Dl, Bt, bt)
        @test_throws DimensionMismatch FC.henyey_pivot!(FC.PivotWork(4), B1, Cu, Du, Cl, Dl, Bt, bt)
        # a block row that leaves a state of node 3 free raises with that node instead of returning Inf or NaN states
        j = 3; Cz, Dz, Lz, Ez = map(x -> copy.(x), (Cu, Du, Cl, Dl))
        foreach(X -> X[:, 2] .= 0, (Cz[j], Lz[j], Dz[j-1], Ez[j-1]))
        @test z[j][2] != 0
        e = try FC.henyey_pivot!(FC.PivotWork(6), B1, Cz, Dz, Lz, Ez, Bt, bt); nothing catch err; err end
        @test e isa FC.SingularPivot && (e.node, e.state) == (j, 2)
        @test_throws ErrorException FC.left_null_rows(ComplexF64[1 2; 2 4; 3 6])
    end

    @testset "inertial liquid core of lost rank: static core instead" begin
        # core solutions (regular, Bessel, slip column): with the Bessel column zero or parallel to the regular one the
        # inertial route gives no rows, and face_core_rows takes the static core; on the static route lost rank raises
        fl = (core = "liquid",)
        reg = ComplexF64[1, 0.5, 0, 0, 2, 3]; bes = ComplexF64[0.3, 0.1, 0.2, 0, 1, -1]
        slip = ComplexF64[0, 1, 0, 0, 0, 0]
        good = hcat(reg, bes, slip)
        B, info = FC.core_solution_rows(fl, good, :inviscid, :ic; inertial = true)
        @test size(B, 1) == 2 && info === nothing && opnorm(B * good[[1, 3, 4, 6], 1:2]) < 1e-12
        B3, _ = FC.core_solution_rows(fl, good, :solid, :ic; inertial = true)
        @test size(B3, 1) == 3 && opnorm(B3 * good) < 1e-12
        under = hcat(reg, zeros(ComplexF64, 6), slip)
        par = hcat(reg, 1e3 .* reg, slip)
        for Ic in (under, par)
            @test FC.core_solution_rows(fl, Ic, :inviscid, :ic; inertial = true) === nothing
        end
        @test FC.core_solution_rows(fl, par, :solid, :ic; inertial = true) === nothing
        @test FC.core_solution_rows(fl, par, :mush, :ic; inertial = true) === nothing
        @test_throws ErrorException FC.core_solution_rows(fl, par, :solid, :ic)
        @test FC.left_null_rows(par; strict = false) === nothing
        @test size(FC.left_null_rows(good; strict = false), 1) == 3
        # the test stack at 1e-9 rad/s: the Bessel column, normalised before its cast to Float64, keeps the inertial
        # core at degree 52 (cast first, it underflowed to zero from degree 49 on); its k is the static core's to 1e-12
        stack(σ) = (s = stack_inputs(σ); FC.face_spec(σ, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.κl, s.ηl, s.ϕ, s.k,
                                                       s.m_core, s.ρ_core, s.μ_core, s.κ_core; face_kw(3000, 30000)...))
        fs = stack(1e-9)
        ωs = fs.σ / fs.scales.ω0; t1 = fs.grid.types[1]
        @test t1 === :solid && fs.core == "liquid"
        for n in (40, 52)
            Bi, ii = FC.face_core_rows(fs, ωs, n, t1)
            @test size(Bi, 1) == 3 && ii === nothing
        end
        ka = FC.face_solve(fs, 52; cell_rule = :slaved).k
        kf = FC.face_solve(fs, 52; cell_rule = :slaved, core_route = :interface).k
        @test abs(ka - kf) < 1e-12 * abs(kf)
        # at 1e-12 rad/s the Bessel functions raise an AmosException (argument beyond their Float64 range): the static
        # core (interface rows); any other error of the inertial core is raised (degree -1 has no double factorial)
        fl = stack(1e-12)
        Bs, is = FC.face_core_rows(fl, fl.σ / fl.scales.ω0, 2, t1)
        Bf, _ = FC.face_core_rows(fl, fl.σ / fl.scales.ω0, 2, t1; core_route = :interface)
        @test size(Bs, 1) == 3 && is !== nothing
        @test Bs ≈ Bf rtol = 1e-14
        @test_throws ErrorException FC.face_core_rows(fs, ωs, -1, t1)
    end

    @testset "heating inside cells: fluid cells of fourth order, layers across cells" begin
        # solid | fluid stack: heating of the fluid cells against a 30 m grid. The quadratic rule falls with the fourth
        # power of the cell size (measured 3.0e-9, 3.4e-11 at 1000, 300 m), midpoint values and node differences on the
        # same solution with the second (6.9e-6, 7.5e-7)
        s = stack_inputs(1e-4)
        mk(a) = FC.face_spec(1e-4, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.κl, s.ηl, s.ϕ, s.k, s.m_core, s.ρ_core, s.μ_core,
                             s.κ_core; merge(face_kw(a, 10a), (porosity_thresh = 1.0,))...)
        ch = FC.Chain(2)
        fluidcells(fs) = [i for i in eachindex(fs.grid.link) if !fs.grid.link[i] && fs.grid.types[i+1] === :fluid]
        heat(rule, fs, sol) = sum(sum(rule(fs, sol, i, ch, fs.σ)) for i in fluidcells(fs))
        fr = mk(30); ref = heat(FC.fluid_cell_heating, fr, FC.face_solve(fr, 2; cell_rule = :slaved))
        errs = map((1000, 300)) do a
            fs = mk(a); sol = FC.face_solve(fs, 2; cell_rule = :slaved)
            (abs(heat(FC.fluid_cell_heating, fs, sol) / ref - 1), abs(heat(FC.midpoint_cell_heating, fs, sol) / ref - 1))
        end
        @test errs[1][1] < 1e-8 && errs[1][1] / errs[2][1] > 40
        @test errs[1][2] > 1e-6 && errs[1][2] / errs[2][2] < 20
        # layers whose edges are not nodes (solid | mush | fluid stack): a cell across an edge is split by its densities
        # (measured 6.8e-6 of the total), much closer than by volume (2.9e-4); the parts add up to the total
        c = FC.face_solve_column(face_stack(1e-5, 3000, 30000); n = 2, cell_rule = :slaved)
        cr = FC.face_solve_column(face_stack(1e-5, 100, 1000); n = 2, cell_rule = :slaved)
        edges = collect(range(c.sol.r[1], c.sol.r[end], length = 38))
        L, Lr = FC.layer_heating(c.heating, edges), FC.layer_heating(cr.heating, edges)
        byvol = merge(c.heating, (T = fill(NaN, size(c.heating.T)),))
        err(x) = maximum(abs.(x .- Lr)) / sum(Lr)
        @test err(L) < 2e-5 && err(FC.layer_heating(byvol, edges)) > 1e-4
        @test sum(L) ≈ c.heating.P_total rtol = 1e-12
        @test sum(FC.face_channel_powers(c.heating, edges)) ≈ c.heating.P_total rtol = 1e-12
        # the densities of a cell integrate to its channels, end layers included
        rc = c.heating.r_cells; T = c.heating.T; q = [i for i in axes(T, 3) if !isnan(T[1, 1, i])]
        P4 = [(rc[i+1] - rc[i]) / 6 * (T[1, 1, i] + 4T[1, 2, i] + T[1, 3, i]) + T[1, 4, i] + T[1, 5, i] for i in q]
        vol = 4π / 3 .* (rc[2:end] .^ 3 .- rc[1:end-1] .^ 3)
        @test length(q) == size(T, 3)
        @test P4 ≈ c.heating.shear .* vol rtol = 1e-12
        # a steep cell: the quadratic through densities (1, 0.1, 0.01) dips below zero near its upper end, where it would
        # give the upper part a negative heating (-0.0108 of a unit cell); that cell is split by volume. A milder one
        # (1, 0.5, 0.25) keeps the quadratic. Either way no part is negative and the parts add up to the cell
        @test FC.quadratic_part(1.0, 0.1, 0.01, 1.0) - FC.quadratic_part(1.0, 0.1, 0.01, 0.7) ≈ -0.01077 rtol = 1e-3
        @test !FC.densities_nonneg([1.0, 0.1, 0.01, 0.0, 0.0]) && FC.densities_nonneg([1.0, 0.5, 0.25, 0.0, 0.0])
        @test !FC.densities_nonneg([1.0, 0.5, 0.25, -0.1, 0.0])
        for t in ([1.0, 0.1, 0.01], [1.0, 0.5, 0.25])
            Tc = zeros(4, 5); Tc[1, 1:3] .= t
            Pc = (2.0 - 1.0) / 6 * (t[1] + 4t[2] + t[3])
            parts = [FC.cell_part(Pc, Tc, 0, 1.0, 2.0, lo, hi) for (lo, hi) in ((1.0, 1.7), (1.7, 2.0))]
            @test all(>=(0), parts)
            @test sum(parts) ≈ Pc rtol = 1e-14
        end
    end

    @testset "nodes at profile steps and class boundaries, not at kinks" begin
        # breakpoints: the steps of the profile and the class boundaries only; the start grid still has every knot
        fi, fl, fy = (face_stack(1e-5, 3000, 30000; profile = p) for p in (:interpolated, :limited, :layers))
        @test [P.cls for P in fi.pieces] == [:solid, :mush, :fluid]
        @test count(P -> P.step, fl.pieces) == 1 && length(fl.pieces) == 4
        @test length(fy.pieces) == length(fy.material.p.ρ) && all(P -> P.step, fy.pieces[2:end])
        @test all(x -> minimum(abs.(fi.grid.r .- x)) < 1e-6, fi.material.p.knots)
        # the grid needs no node on the kinks: as in a run (two passes cold, then one pass and the checks per call) it
        # meets its tolerance on every call (measured at most 0.36, 0.74 and 0.85 of it at 1e-3, 1e-4 and 1e-5 over
        # four calls; 1.31 at 1e-5 with two checks), with fewer nodes than knots at 1e-3
        mk(a, b) = face_stack(1e-5, a, b; profile = :limited)
        ref = FC.face_solve_column(mk(15, 150); n = 2, cell_rule = :slaved)
        function missed(r, tol)
            c = FC.face_solve_column(FC.with_nodes(mk(3000, 30000), r); n = 2, cell_rule = :slaved)
            return max(abs(imag(c.k) / imag(ref.k) - 1), abs(c.heating.P_total / ref.heating.P_total - 1)) / tol
        end
        for tol in (1e-3, 1e-4, 1e-5)
            radii, _ = FC.adapt_nodes(ω -> mk(3000, 30000), (1e-5,); tol = tol, passes = 2)
            e = Float64[]
            for _ in 1:4
                radii, _ = FC.adapt_nodes(ω -> mk(3000, 30000), (1e-5,); tol = tol, passes = 1, start = radii,
                                          checks = FC.GRID_CHECKS)
                push!(e, missed(radii, tol))
            end
            @test all(<(1), e)
            @test tol < 1e-3 || length(FC.with_nodes(mk(3000, 30000), radii).grid.r) < length(mk(3000, 30000).material.p.knots)
        end
        # chains of the grid goal: the degree alone without rotation, else also m = 2 (both spins) and m = 0, short
        @test FC.grid_chains(0.0, 20) == (nothing,) && FC.grid_chains(1e-4, 0) == (nothing,)
        cs = FC.grid_chains(1e-4, 20)
        @test cs[1] === nothing && [c.m for c in cs[2:end]] == [2, 2, 0] && [sign(c.Ω) for c in cs[2:end]] == [1, -1, 1]
        @test all(c -> maximum(c.degrees) == 6, cs[2:end]) && maximum(FC.grid_chains(1e-4, 4)[2].degrees) == 4
    end

    @testset "grid goal: spread frequencies and the peaks of the latest call" begin
        # one frequency per decade over the forcing band (static frequencies left out), the peaks inside the band added
        # unless within 2 % of another
        σs = vcat(0.0, -1e-3, collect(exp10.(range(-7, -3, length = 17))))
        g = FC.goal_frequencies(σs)
        @test length(g) == 5 && g[1] ≈ 1e-7 && g[end] ≈ 1e-3 && g[3] ≈ 1e-5
        gp = FC.goal_frequencies(σs, [5e-5, 1.01e-5, 5e-3])
        @test length(gp) == 6 && any(≈(5e-5), gp) && !any(≈(1.01e-5), gp) && maximum(gp) ≈ 1e-3
        @test FC.goal_frequencies([0.0, 3e-6]) ≈ [3e-6] && FC.goal_frequencies([0.0]) ≈ [1e-6]
        # down to the lowest dynamic frequency, with no fixed lower limit
        @test FC.goal_frequencies([1e-14, 1e-10]) ≈ exp10.(-14:-10) && FC.goal_frequencies([3e-15]) ≈ [3e-15]
        # each call records, per kind of chain, the frequency of the largest |Im k|; options without an output folder
        # record nothing
        key = "veitchii_peaks_test"; delete!(FC.PEAKS, key)
        o = (outpath = key,)
        cp, cm = FC.rotating_chain(2, 2, 4; Ω = 1e-4), FC.rotating_chain(2, 2, 4; Ω = -1e-4)
        for (σ, k) in ((1e-4, 0.3 - 0.01im), (2e-4, 0.3 - 0.05im), (3e-4, 0.3 + 0.02im))
            FC.record_peak!(o, σ, nothing, k); FC.record_peak!(o, σ, cp, k / 2)
        end
        FC.record_peak!(o, 5e-4, cm, 0.3 - 0.001im); FC.record_peak!((;), 7e-4, nothing, 10.0im)
        d = FC.PEAKS[key]
        @test d[(-1, 0)] == (2e-4, 0.05) && d[(2, 1)][1] == 2e-4 && d[(2, -1)] == (5e-4, 0.001) && length(d) == 3
        delete!(FC.PEAKS, key)
    end

    @testset "drag rates per layer: carried like the moduli, applied where dragged" begin
        s = stack_inputs(1e-5); Nl = length(s.ρ)
        spec(kw) = FC.face_spec(1e-5, s.r, s.ρ, s.η, s.μ, s.κc, s.κdc, s.κl, s.ηl, s.ϕ, s.k, s.m_core, s.ρ_core,
                                s.μ_core, s.κ_core; kw...)
        # uniform rates stay exactly uniform on the limited and the interpolated profile (no rounding of the faces or
        # the interpolation), and the scalar is the same as one rate per layer
        for pr in (:limited, :interpolated)
            kw = face_kw(3000, 30000; profile = pr)
            f1, f2 = spec(kw), spec(merge(kw, (σ_R = fill(1e-4, Nl),)))
            @test f2.grid.r == f1.grid.r && f2.mat == f1.mat
            @test all(mt -> mt.σR in (0.0, 1e-4) && mt.σRr == 0, f1.mat) && count(mt -> mt.σR == 1e-4, f1.mat) > 10
        end
        # rates rising 1.5x per layer to 1e-4 at the top, the radial half of them: the dragged nodes (the fluid from
        # the top down) lie between the rates of the neighbouring layers (to rounding of the log faces, 1e-12), the
        # other nodes have none
        kw = face_kw(3000, 30000; profile = :limited)
        rt = 1e-4 .* 1.5 .^ ((1:Nl) .- Nl)
        fv = spec(merge(kw, (σ_R = rt, σ_Rr = 0.5 .* rt)))
        dr = [fv.pieces[fv.grid.piece[i]].dragged for i in eachindex(fv.mat)]
        @test 0 < count(dr) < length(dr)
        @test all(i -> dr[i] || (fv.mat[i].σR == 0 && fv.mat[i].σRr == 0), eachindex(dr))
        jl(x) = clamp(searchsortedlast(s.r, x), 1, Nl)
        inside(i) = (1 - 1e-12) * rt[max(jl(fv.grid.r[i]) - 1, 1)] <= fv.mat[i].σR <=
                    (1 + 1e-12) * rt[min(jl(fv.grid.r[i]) + 1, Nl)]
        @test all(i -> !dr[i] || inside(i), eachindex(dr))
        @test all(i -> fv.mat[i].σRr ≈ 0.5 * fv.mat[i].σR, eachindex(dr))
        # only the rates of the dragged layers enter: rates changed four layers and more below them (beyond the reach
        # of the limited faces) leave the solve unchanged, rates doubled in the dragged layers change it
        jd = jl(minimum(fv.grid.r[dr]))
        k0 = FC.face_solve(fv, 2).k
        lo = copy(rt); lo[1:jd-4] .= 1.0
        @test jd > 8 && FC.face_solve(spec(merge(kw, (σ_R = lo, σ_Rr = 0.5 .* lo))), 2).k == k0
        hi = copy(rt); hi[jd:end] .*= 2
        k2 = FC.face_solve(spec(merge(kw, (σ_R = hi, σ_Rr = 0.5 .* hi))), 2).k
        @info "drag rates per layer: relative change of k with doubled rates" abs(k2 / k0 - 1)
        @test abs(k2 / k0 - 1) > 1e-4
    end

    @testset "isotropic drag: frictional dissipation of a fluid shell (Ogilvie 2009 eqs. 35 to 39)" begin
        # homogeneous incompressible fluid shell over a rigid core of radius α R of the same density, friction γ, no
        # rotation, σ << (GM/R^3)^(1/2) (surface at the equilibrium tide h = 5/2): Q = -Im k / (ε^2 σ/Ω) =
        # (15/4)(γ/Ω) D / (1 - α^5)^2, D the volume integral of |u|^2 / |A|^2 of the frictional solution: the whole
        # velocity (1 - α^5)(1/2 + α^5/3) with drag = :isotropic, the tangential part
        # 6 [(1 - α^5)/20 + (α^5/3) ln(1/α) + α^10 (α^-5 - 1)/45] with drag = :horizontal (0.6835 of the whole at
        # α = 0.5). Measured at 10 km cells: -1.5e-3 (horizontal), -3.0e-4 (isotropic)
        α = 0.5; ρ = 5000.0; R = 6.371e6; Nl = 20
        Ωd = sqrt(4π / 3 * Gc_face() * ρ); Ω = 0.05 * Ωd; γ = 1e-2 * Ω; σ = 0.5 * Ω
        a5 = α^5
        Dfull = (1 - a5) * (1 / 2 + a5 / 3)
        Dhor = 6 * ((1 - a5) / 20 + a5 / 3 * log(1 / α) + a5^2 * (1 / a5 - 1) / 45)
        Qa(D) = 15 / 4 * (γ / Ω) * D / (1 - a5)^2
        shell(σr, dr) = FC.face_spec(σ, collect(range(α * R, R, length = Nl + 1)), fill(ρ, Nl), fill(1e3, Nl),
            fill(ComplexF64(1im * σ * 1e3), Nl), fill(ComplexF64(1e16), Nl), fill(ComplexF64(1e16), Nl),
            fill(1e16, Nl), 1.0, zeros(Nl), zeros(Nl), 4π / 3 * (α * R)^3 * ρ, ρ,
            ComplexF64(1e20), ComplexF64(1e20); σ_R = γ, dr_min = dr, dr_max = dr + 1, core = "solid",
            porosity_thresh = 1.0, visc_fluid = 1e8, σ_Rr = σr)
        Q(fs) = -imag(FC.face_solve(fs, 2; cell_rule = :simpson).k) / (Ω / Ωd)^2 / (σ / Ω)
        fh = shell(0.0, 10000); fi = shell(γ, 10000)
        @test Q(fh) ≈ Qa(Dhor) rtol = 5e-3
        @test Q(fi) ≈ Qa(Dfull) rtol = 5e-3
        # discrimination: the two drag geometries differ by 32 %, far above the tolerance
        @test abs(Qa(Dhor) / Qa(Dfull) - 1) > 0.3
        @test abs(Q(fi) / Q(fh) - Qa(Dfull) / Qa(Dhor)) < 0.01
        # the heating profile includes the radial drag: closure within 1e-2 (without the radial term the closure
        # would be off by 32 %)
        for ch in (FC.Chain(2),)
            @test abs(FC.face_solve_column(fi; n = 2, cell_rule = :simpson, chain = ch).closure - 1) < 1e-2
            @test abs(FC.face_solve_column(fh; n = 2, cell_rule = :simpson, chain = ch).closure - 1) < 1e-2
        end
        @test all(==(γ), fi.material.σr) && all(iszero, fh.material.σr)
        @test all(mt -> mt.σRr == mt.σR, fi.mat) && all(mt -> mt.σRr == 0, fh.mat)
        @test_throws ArgumentError shell(-γ, 10000)
    end

    @testset "slaved mush: pore-pressure pairs eliminated inside mush runs" begin
        # constant matrix with a fast 2 x 2 block per degree (eigenvalues +-2.8e3 against a slow spectrum of order 1):
        # the fixed point of the slaving map is the invariant subspace, and every order gains |slow| / |fast| ~ 1.4e-3
        # in the slow eigenvalues of the reduced matrix (measured 9.9e-7, 1.4e-9, 1.7e-12 for orders 0, 1, 2)
        ch = FC.Chain([2, 4], [2])
        ss = FC.SlaveSpec(:mush, ch); slow, fast = ss.slow, ss.fast
        @test fast == [4, 8, 12, 16] && slow == setdiff(1:16, fast)
        # irregular but deterministic entries of unit variance (Weyl sequences, as in test_profile_coupling.jl); many
        # constant pairs give a near-singular matrix (k a mod 1 is linear in k between wraps), (√2, √3) gives |λ| >= 0.6
        weyl(n, a) = mod.((1:n) .* a, 1.0)
        A = reshape(sqrt(6) .* complex.(weyl(256, sqrt(2)) .- 0.5, weyl(256, sqrt(3)) .- 0.5), 16, 16)
        A[fast, fast] .= 0
        for b in 0:1
            A[fast[2b+1:2b+2], fast[2b+1:2b+2]] .= [0.3 4e3; 2e3 -0.2]
        end
        λA = eigvals(A)
        λs = λA[sortperm(abs.(λA))[1:12]]
        eigerr(B) = maximum(minimum(abs.(eigvals(B) .- l)) / abs(l) for l in λs)
        # fixed-point steps of the production map (no derivative for a constant matrix) and its reduced matrix
        p = FC.GPoint(A, ss); Z = zeros(ComplexF64, length(fast), length(slow))
        Hs = accumulate((H, _) -> FC.gstep(p, H, Z), 1:2; init = p.H0)
        errs = [eigerr(FC.greduced(p, ss, H)) for H in (p.H0, Hs...)]
        @test 1e-7 < errs[1] < 1e-5
        @test errs[2] < 1e-2 * errs[1] && errs[3] < 1e-10
        H0 = p.H0
        @test H0 ≈ -(A[fast, fast] \ A[fast, slow])
        E = FC.embedding(H0, slow, fast)
        @test E[slow, :] == Matrix{ComplexF64}(I, 12, 12) && E[fast, :] == H0
        @test_throws ArgumentError FC.face_solve(stiff_stack(1e-4, 3000, 30000), 2; cell_rule = :slaving)
        @test_throws ArgumentError FC.face_solve(stiff_stack(1e-4, 3000, 30000), 2; cell_rule = :fitted)

        # stiff stack (compaction layers far thinner than the cells): the slaved runs against fitted group cells at
        # tau = 80 on every mush cell (no node slaved; converged through the layers, test above)
        fs = stiff_stack(1e-4, 1000, 10000)
        cF = FC.face_solve_column(fs; n = 2, FIT..., tau = 80.0)
        cS = FC.face_solve_column(fs; n = 2, cell_rule = :slaved, slave_classes = (:mush,))
        nm = count(==(:mush), fs.grid.types)
        @test count(cS.sol.slaving.slaved) >= nm - 2
        @test all(i -> !cS.sol.slaving.slaved[i] || fs.grid.types[i] === :mush, eachindex(fs.grid.r))
        @test abs(cS.k - cF.k) / abs(cF.k) < 1e-10
        @test abs(imag(cS.k) - imag(cF.k)) / abs(imag(cF.k)) < 1e-9
        @test abs(cS.heating.P_total / cF.heating.P_total - 1) < 1e-9
        @test abs(cS.closure - cF.closure) < 1e-9 && cS.passive
        # plain Hermite-Simpson cells on the same grid miss k by far more (not converged through the layers)
        kH = FC.face_solve(fs, 2; cell_rule = :simpson).k
        @test abs(kH - cF.k) > 100 * abs(cS.k - cF.k)
        # the two ends of the slaved run are decoupled cells; no fitted cell is left in the run
        @test count(>(0), cS.sol.nfast) == 0
        @test count(c -> c isa FC.EndCell, cS.sol.cellinfo) == 2
        # the layer neglected at the far node of an end cell decays by exp(-end_decay) or more: raising the threshold
        # to 30 keeps the same cells and gives the same k (measured identical)
        c30 = FC.face_solve(fs, 2; cell_rule = :slaved, slave_classes = (:mush,), end_decay = 30.0)
        @test count(c30.slaving.slaved) == count(cS.sol.slaving.slaved)
        @test abs(c30.k - cS.k) < 1e-13 * abs(cS.k)
        # without mush slaving every mush cell with a fast set is a fitted group cell
        c0 = FC.face_solve(fs, 2; FIT...)
        @test !any(c0.slaving.slaved)
        @test count(>(0), c0.nfast) > nm ÷ 2
        @test all(i -> c0.nfast[i] == 0 || fs.grid.types[i+1] === :mush, eachindex(c0.nfast))

        # fluid runs (optional) are slaved too, here on one stretch. The four states converge at 54 of 537 inner nodes
        # only, so the shear pairs are eliminated, above a lower margin of 117 full nodes (478 km) whose cells are too
        # narrow for the layer to decay by exp(-15) (exp(-0.3) across the lowest): measured 420 of 539 fluid nodes
        # slaved, k 4.5e-11 and heating 2.0e-10 off the fitted rule, closure -5.075e-9 against -5.162e-9
        cB = FC.face_solve_column(fs; n = 2, cell_rule = :slaved, slave_classes = (:mush, :fluid))
        sl = cB.sol.slaving
        @test sl.shear_sets == [:pair] && sl.shear_spans == [368:787]
        @test count(i -> sl.slaved[i] && fs.grid.types[i] === :fluid, eachindex(fs.grid.r)) == 420
        @test abs(cB.k - cF.k) / abs(cF.k) < 1e-9
        @test abs(cB.heating.P_total / cF.heating.P_total - 1) < 1e-8
        @test abs(cB.closure - cF.closure) < 1e-9 && cB.passive
        @test count(c -> c isa FC.EndCell && c.cls === :fluid, cB.sol.cellinfo) == 2
        @test_throws ArgumentError FC.face_solve(fs, 2; cell_rule = :slaved, slave_classes = (:core,))
    end

    @testset "slaved soft fluid: the four shear and buoyancy states eliminated" begin
        # the stack at 1e-14 rad/s (|mu~| = σ η at most 1e-6 Pa in its fluid), with equal fluid cells
        rel(a, b) = abs(a - b) / abs(b)
        σ = 1e-14
        fs0 = face_stack(σ, 20_000, 100_000)
        fl = findall(==(:fluid), fs0.grid.types); rlo, rhi = fs0.grid.r[first(fl)], fs0.grid.r[last(fl)]
        radii(n) = sort(unique(vcat(filter(r -> r < rlo || r > rhi, fs0.grid.r),
                                    collect(range(rlo, rhi, length = n + 1)))))
        cells(n) = FC.with_nodes(fs0, radii(n))
        fs = cells(80); x = fs.grid.r ./ fs.scales.R0; ch = FC.Chain(2)
        A = FC.face_node_matrices(fs, ch); i = findall(==(:fluid), fs.grid.types)[40]
        q, pr = (FC.SlaveSpec(:fluid, ch; set = s) for s in (:quartet, :pair))
        @test q.fast == [1, 2, 4, 5] && pr.fast == [2, 5]
        # six steps at a node, the derivative through its neighbours
        function steps(step, sp)
            P = [FC.GPoint(A[j], sp) for j in i-1:i+1]
            Hp = FC.d3(P[1].H0, P[2].H0, P[3].H0, x[i-1], x[i], x[i+1])
            H = copy(P[2].H0); c = Float64[]
            for _ in 1:6
                Hn = step(P[2], H, Hp); push!(c, opnorm(Hn - H, Inf) / opnorm(P[2].H0, Inf)); H = Hn
            end
            return (c = c, H = H, p = P[2], Hp = Hp)
        end
        # the step through the fast block of the map converges in three steps (measured 1.7e-12), the step through A22
        # alone by half a step at a time (1.3e-2 at the sixth); the reduced matrix keeps the slow modes only (measured
        # 4.5 per R, the eliminated ones 6.9e5)
        f6, g6 = steps(FC.fstep, q), steps(FC.gstep, q)
        @test f6.c[3] < 1e-10 && g6.c[6] > 1e-3
        @test maximum(abs, eigvals(FC.greduced(f6.p, q, f6.H))) < 10
        @test minimum(abs, eigvals(f6.p.A22 - f6.H * f6.p.A12)) > 1e5
        # the map of the shear pair flips between two here (changes 1.3e-8, 1.0, 6e-12, 3.7e-3, 6e-14, 9e-5): a small
        # step alone is no test, and the node test (two small steps in a row) fails it within four steps
        fp = steps(FC.fstep, pr)
        @test fp.c[1] < 1e-6 && fp.c[2] > 0.1
        @test FC.node_convergence!(FC.fstep(fp.p, fp.p.H0, fp.Hp), fp.p, fp.Hp, 3, 1e-4; c0 = fp.c[1]) > 1e-4
        # the run slaved with the four states, every inner node (79, two end cells): Im k within 2e-4 of the full run on
        # 40 cells (measured 1.0e-4) and the heating closed within 1e-4 (4.8e-5); on 160 cells both close within 1e-4
        # (full: 5.7e-5 on 40, 80 and 160 cells)
        full(f) = FC.face_solve_column(f; n = 2, cell_rule = :slaved, slave_classes = (:mush,))
        slaved(f; kw...) = FC.face_solve_column(f; n = 2, cell_rule = :slaved, slave_classes = (:mush, :fluid), kw...)
        u40 = full(cells(40)); c80 = slaved(fs)
        sl = c80.sol.slaving
        @test count(j -> sl.slaved[j] && fs.grid.types[j] === :fluid, eachindex(fs.grid.r)) == 79
        @test sl.shear_sets == [:quartet] && count(c -> c isa FC.EndCell, c80.sol.cellinfo) == 2
        @test all(i -> sl.sconvs[i] <= 1e-4, findall(c -> c isa FC.EndCell, c80.sol.cellinfo))
        @test rel(imag(c80.k), imag(u40.k)) < 2e-4 && abs(c80.closure - 1) < 1e-4
        f160 = cells(160)
        @test abs(slaved(f160).closure - 1) < 1e-4 && abs(full(f160).closure - 1) < 1e-4
        # every cell of a stretch converges: with six steps per cell the cells do not (measured 3e-3 to 1e-5 at the
        # sixth), and the run is the full one, bit for bit
        c6 = slaved(fs; slaving = FC.slave_options(cell_order = 6))
        @test c6.sol.slaving.shear_sets == [:none] && c6.k == full(fs).k
        # and only with its kept modes resolved: |eig B| h is about 1e-2 here (4.5 per R, cells of 2.7e-3 R), and a
        # bound of 1e-4 leaves the run full
        cr = slaved(fs; slaving = FC.slave_options(resolve = 1e-4))
        @test cr.sol.slaving.shear_sets == [:none] && cr.k == full(fs).k
        # a narrow end cell becomes a full margin and the rest of the run stays slaved: with a node 50 m above the floor
        # of the fluid (its layer decays by exp(-0.2) across that cell) nodes 39 to 117 are slaved and Im k moves by
        # 6.9e-7 (measured; the full rule on that grid 4.0e-4, closure -4.4e-4)
        cm = slaved(FC.with_nodes(fs0, sort(vcat(radii(80), rlo + 50.0))))
        @test cm.sol.slaving.shear_spans == [39:117]
        @test rel(imag(cm.k), imag(c80.k)) < 1e-5 && abs(cm.closure - 1) < 1e-4
        # rotating chain, the profile knot at 5950 km inside a cell: the estimate gives the error against the cells cut
        # in four (|k|: 1.35e-6 for 1.54e-6; Im k: 4.5e-5 for 4.8e-5); with one map per cell 1.5e-5 for 4.2e-5 in |k|
        chr = FC.rotating_chain(2, 2, 6; Ω = 1e-4)
        est = FC.face_error_estimate(fs, 2; chain = chr, cell_rule = :slaved, slave_classes = (:mush, :fluid))
        xr = sort(unique(fs.grid.r))
        x4 = sort(unique(vcat(xr, [xr[j] + (xr[j+1] - xr[j]) * f for j in 1:length(xr)-1 for f in (0.25, 0.5, 0.75)])))
        ref = slaved(FC.with_nodes(fs0, x4); chain = chr).k
        ek, ei = abs(est.k - ref) / abs(ref), rel(imag(est.k), imag(ref))
        @test ek < 1e-5
        @test 0.5 < abs(est.k - est.k2) / abs(est.k) / ek < 2 && 0.5 < rel(imag(est.k), imag(est.k2)) / ei < 2
    end

    @testset "slaved solid: the end cells of a stretch converge" begin
        # the inner core of prem_solid at 1e-12 rad/s (5e14 Pa s) with two cells of 0.035 R above the seed and of
        # 0.008 R above them: the decay margins leave node 2 alone, the maps of both its cells do not converge (change
        # 1.8), and slaving it put the heating closure off by 1.9 (measured; Im k 8.5e-5). The margins grow past it
        d = core_data("prem_solid"); fs0 = core_face(d, 1e-12)
        ri = core_top(d, "inner_core"); R = fs0.grid.r[end]; r0 = fs0.grid.r[1]
        fs = FC.with_nodes(fs0, sort(unique(vcat(filter(r -> r > ri || r <= r0, fs0.grid.r), r0 .+ [0.035, 0.07] .* R,
                                                 collect(range(r0 + 0.07R, ri, step = 0.008R)), ri))))
        s = FC.face_solve_column(fs; n = 2, cell_rule = :slaved, slave_classes = (:mush, :inviscid, :fluid, :solid))
        u = FC.face_solve_column(fs; n = 2, cell_rule = :slaved)
        sl = s.sol.slaving
        @test first(first(sl.shear_runs)) == 1 && fs.grid.r[last(first(sl.shear_runs))] == ri
        @test isempty(first(sl.shear_spans))
        @test all(i -> sl.sconvs[i] <= 1e-4, findall(c -> c isa FC.EndCell && c.cls !== :inviscid, s.sol.cellinfo))
        @test s.k == u.k && abs(s.closure - 1) < 1e-6
    end

    @testset "slaved fluid shell: end cells from the node pass carry the identity change of variables" begin
        # stratified viscous shell at 1e-6 rad/s: its decoupled end cells take their slaving data from the node pass;
        # the same shell without slaving on a 4x finer grid is the reference (measured 9.8e-5 apart, closure 1.6e-4)
        fs = fluid_shell(1e-6, 1e-5, 5_000; ρb = 5500.0, ρt = 4500.0, cls = :fluid)
        s = FC.face_solve_column(fs; n = 2, cell_rule = :slaved, slave_classes = (:mush, :inviscid, :fluid, :solid))
        f = FC.face_solve_column(fluid_shell(1e-6, 1e-5, 1_250; ρb = 5500.0, ρt = 4500.0, cls = :fluid); n = 2,
                                 cell_rule = :slaved)
        @test count(c -> c isa FC.EndCell, s.sol.cellinfo) == 2 && abs(s.closure - 1) < 1e-3
        @test abs(imag(s.k) - imag(f.k)) / abs(imag(f.k)) < 1e-3
    end

    @testset "auto fluid class: the shear share of a piece and its form" begin
        # the auto piece is inviscid unless a viscous radius lies in it
        fa = fluid_shell(1e-3, 1e-7, 5_000; cls = :auto)
        @test fa.info.auto == [1] && [P.cls for P in fa.pieces] == [:inviscid]
        @test fluid_shell(1e-3, 1e-7, 5_000; cls = :auto, viscous = [4.8e6]).pieces[1].cls === :fluid
        @test fluid_shell(1e-3, 1e-7, 5_000; cls = :auto, viscous = [1e6]).pieces[1].cls === :inviscid
        # the share against the change of Im k from the inviscid to the viscous form (references converged in dr to
        # 1e-11): 1.2e-2 and 3.1e-6, 1e4 apart in drag; the layer that welds the fluid to the solid core carries it
        US = (:mush, :inviscid, :fluid, :solid)
        for γ in (1e-7, 1e-3)
            fs = fluid_shell(1e-3, γ, 5_000; cls = :auto)
            c = FC.face_solve_column(fs; n = 2, cell_rule = :slaved)
            cv = FC.face_solve_column(fluid_shell(1e-3, γ, 1_250; cls = :fluid); n = 2, cell_rule = :slaved,
                                      slave_classes = US)
            obs = abs(imag(c.k) - imag(cv.k)) / abs(imag(cv.k))
            sh = FC.shear_shares(fs, c.sol, c.heating.P_total)[1]
            @test 0.5 < sh / obs < 2
            # the piece goes viscous where its share is above MODEL_SHARE * grid_tol
            @test FC.viscous_pieces(fs, c.sol, c.heating.P_total, 3sh / FC.MODEL_SHARE) == Float64[]
            @test length(FC.viscous_pieces(fs, c.sol, c.heating.P_total, sh / (3FC.MODEL_SHARE))) == 1
        end
    end

    @testset "auto fluid class: each degree's end layer has its own decay" begin
        # a jump of V of degree 2 at the surface of the shell: in the chain of degrees 2, 4, 6 it takes the decay of
        # degree 2's layer, as with degree 2 alone; the decay of the chain's fastest layer (degree 6, d6 per unit of
        # l(l+1) |J|^2) would give 2.7 to 3.2 times that here
        for (σ, γ) in ((1e-3, 1e-3), (1e-6, 1e-5))
            fs = fluid_shell(σ, γ, 5_000; cls = :auto)
            N = length(fs.grid.r); mt = FC.fluid_material(fs, fs.grid.r[N], fs.pieces[1])
            ch3 = FC.Chain([2, 4, 6], [2])
            d1 = FC.end_layer_drag(fs, N, 1, (ComplexF64[1], ComplexF64[]), mt, FC.Chain(2), [6], Int[])
            d3 = FC.end_layer_drag(fs, N, 1, (ComplexF64[1, 0, 0], ComplexF64[]), mt, ch3, [6, 20, 42], Int[])
            d6 = FC.end_layer_drag(fs, N, 1, (ComplexF64[0, 0, 1], ComplexF64[]), mt, ch3, [6, 20, 42], Int[])
            @test d1 > 0
            @test d3 ≈ d1 rtol = 1e-12
            @test abs(6d6 / (42d1) - 1) > 0.5
        end
    end

    @testset "auto fluid class: the grid's error carries the model share, and a promotion is estimated again" begin
        # drag 1e-3: the piece stays inviscid, and its share (2.9e-6, against a grid error of 3.2e-7) is in the error
        mk3(ω; viscous = ()) = fluid_shell(ω, 1e-3, 50_000; cls = :auto, viscous = viscous)
        forms = Dict{Float64,Vector{Float64}}()
        _, ests, err = FC.adapt_nodes(mk3, [1e-3]; tol = 1e-3, passes = 1, checks = 1, forms = forms)
        e = ests[1]; ms = FC.model_share(e.fs, e.sol, e.P, Float64[])
        @test isempty(forms) && ms > 1e-6 && err ≈ FC.grid_error(ests) + ms
        @test FC.model_share(e.fs, e.sol, e.P, [4.8e6]) == 0.0
        # drag 1e-7: the first check makes the piece viscous, so its estimates (of the inviscid form, error 2e-8)
        # do not end the checks; the returned estimate is of the viscous form
        mk7(ω; viscous = ()) = fluid_shell(ω, 1e-7, 50_000; cls = :auto, viscous = viscous)
        forms = Dict{Float64,Vector{Float64}}()
        _, ests, err = FC.adapt_nodes(mk7, [1e-3]; tol = 0.1, passes = 0, checks = 1, forms = forms)
        @test length(forms[1e-3]) == 1 && ests[1].fs.pieces[1].cls === :fluid
        @test err ≈ FC.grid_error(ests)
        # without auto pieces `forms` changes nothing (here a check that does not stop at the tolerance gives 33 nodes)
        mki(ω; viscous = ()) = fluid_shell(ω, 1e-5, 50_000; ρb = 5500.0, ρt = 4500.0)
        a1 = FC.adapt_nodes(mki, [1e-6]; tol = 1e-3, passes = 1, checks = 2)
        a2 = FC.adapt_nodes(mki, [1e-6]; tol = 1e-3, passes = 1, checks = 2, forms = Dict{Float64,Vector{Float64}}())
        @test a1[1] == a2[1] && a1[3] == a2[3]
    end

    @testset "static response: equilibrium tide of a fluid column" begin
        # Clairaut-Radau on the same profile, a different equation: r η' = n(n+1) - 6 (ρ/ρ̄)(η+1) - η(η-1), η = n - 2
        # in the uniform core, k = (n+1-η(R)) / (n+η(R)); RK4 with 64 steps per knot interval (converged to 1e-14)
        function radau_k(p, n; sub = 64)
            ρbar(r) = 3 * FC.enclosed_mass(p, r) / (4π * r^3)
            f(r, η, below) = (n * (n + 1) - 6 * FC.density_at(p, r; below = below) / ρbar(r) * (η + 1) - η * (η - 1)) / r
            η = Float64(n - 2)
            for j in 1:length(p.knots)-1
                a = p.knots[j]; h = (p.knots[j+1] - a) / sub
                for i in 1:sub
                    r = a + (i - 1) * h; re = i == sub ? p.knots[j+1] : r + h
                    k1 = f(r, η, false); k2 = f(r + h / 2, η + h / 2 * k1, false)
                    k3 = f(r + h / 2, η + h / 2 * k2, false); k4 = f(re, η + h * k3, i == sub)
                    η += h / 6 * (k1 + 2k2 + 2k3 + k4)
                end
            end
            return (n + 1 - η) / (n + η)
        end
        # homogeneous fluid sphere (liquid core of the mantle density): k_n = 3 / (2(n-1)); fourth order in the steps
        # per knot interval (measured, n = 2: 2.1e-8 and 1.3e-9 at 4 and 8 steps)
        Nl = 10; ρh = 4000.0; rh = collect(range(3000e3, 6000e3, length = Nl + 1))
        ph = FC.face_spec(1e-6, rh, fill(ρh, Nl), fill(1e20, Nl), fill(0.0im, Nl), fill(ComplexF64(1e11), Nl),
                          fill(ComplexF64(1e11), Nl), fill(1e9, Nl), 1.0, zeros(Nl), zeros(Nl), 4π / 3 * rh[1]^3 * ρh,
                          ρh, 0.0im, 1e11 + 0im; core = "liquid", profile = :interpolated).material.p
        for n in (2, 3, 4)
            e4 = FC.equilibrium_k(ph, ρh, n) - 3 / (2(n - 1)); e8 = FC.equilibrium_k(ph, ρh, n; sub = 8) - 3 / (2(n - 1))
            @test abs(e4) < 1e-7 && 12 < e4 / e8 < 20
        end
        @test_throws ArgumentError FC.equilibrium_k(ph, ρh, 1)
        # layered stack, smooth and limited, and with a 600 kg m^-3 density step at 4500 km as constant layers:
        # Saito against Radau (measured 2.3e-10, 1.5e-11, 2.1e-11 at 4 steps); the step moves k by 1.8e-2
        s = stack_inputs(1e-6)
        ρs = s.ρ .+ 600.0 .* (0.5 .* (s.r[1:end-1] .+ s.r[2:end]) .< 4500e3)
        mk(ρ, prof) = FC.face_spec(1e-6, s.r, ρ, s.η, s.μ, s.κc, s.κdc, s.κl, s.ηl, s.ϕ, s.k, s.m_core, s.ρ_core,
                                   s.μ_core, s.κ_core; face_kw(3000, 30000; profile = prof)...).material.p
        ks = Float64[]
        for (ρ, prof, tol) in ((s.ρ, :interpolated, 1e-9), (s.ρ, :limited, 1e-10), (ρs, :layers, 1e-10))
            p = mk(ρ, prof)
            kr = radau_k(p, 2)
            push!(ks, kr)
            @test abs(FC.equilibrium_k(p, s.ρ_core, 2) - kr) < tol
            @test abs(FC.equilibrium_k(p, s.ρ_core, 2; sub = 16) - kr) < 2e-12
        end
        @test abs(ks[3] - ks[1]) > 1e-2
        # the face solve tends to it as σ -> 0 (measured 2.3e-5, 6.1e-7, 4.0e-8 at 1e-12, 1e-13, 1e-15 rad/s)
        ke = FC.equilibrium_k(mk(s.ρ, :interpolated), s.ρ_core, 2)
        dk = [abs(real(FC.face_solve(face_stack(σ, 3000, 30000), 2; cell_rule = :slaved).k) - ke)
              for σ in (1e-12, 1e-13, 1e-15)]
        @test dk[1] < 5e-5 && dk[2] < 2e-6 && dk[3] < 2e-7 && dk[1] > 10 * dk[2] > 10 * dk[3]
        # forced_response at σ = 0: the equilibrium tide where the column relaxes over a liquid core, else the face
        # solve at 1e-14 rad/s with a warning (an elastic mantle: k 0.83 against 1.03)
        p = (r = s.r, ρ = s.ρ, η = s.η, ϕ = s.ϕ, K = s.k, κl = s.κl, m_core = s.m_core, ρ_core = s.ρ_core, R = s.r[end],
             dv = 4π / 3 .* (s.r[2:end] .^ 3 .- s.r[1:end-1] .^ 3))
        Nl = length(s.ρ)
        mods(ω; μ = nothing) = (x = stack_inputs(ω); (μc = μ === nothing ? x.μ : μ, κc = x.κc, κdc = x.κdc,
                                μ_core = x.μ_core, κ_core = x.κ_core, σt = fill(1e-4, Nl), σr = zeros(Nl)))
        o = (moduli = mods, visc_l = 1.0, cell_rule = :slaved, grid_tol = 1e-3,
             kw = Base.structdiff(face_kw(3000, 30000), (σ_R = 0,)))
        @test FC.relaxes_static(o)
        r0 = FC.forced_response(0.0, p, o, 2, nothing)
        @test isapprox(real(r0.k), ke; rtol = 1e-14) && imag(r0.k) == 0 && r0.closure == 1.0 && all(iszero, r0.prf)
        μel = fill(ComplexF64(5e10), length(s.ρ))
        oel = merge(o, (moduli = ω -> mods(ω; μ = μel),))
        osc = merge(o, (kw = merge(o.kw, (core = "solid",)),))
        @test !FC.relaxes_static(oel) && !FC.relaxes_static(osc)
        rf = @test_logs (:warn, r"face solve at 1e-14") match_mode = :any FC.forced_response(0.0, p, oel, 2, nothing)
        @test 0.7 < real(rf.k) < 0.9 && imag(rf.k) == 0 && all(iszero, rf.prf)
        # a dynamic response records its |Im k| for the grid of the next call of its output folder, the static one not
        key = "veitchii_forced_peak"; delete!(FC.PEAKS, key); op = merge(o, (outpath = key,))
        FC.forced_response(0.0, p, op, 2, nothing)
        @test !haskey(FC.PEAKS, key)
        ra, rb = FC.forced_response(1e-5, p, op, 2, nothing), FC.forced_response(3e-5, p, op, 2, nothing)
        big = abs(imag(ra.k)) >= abs(imag(rb.k)) ? (1e-5, abs(imag(ra.k))) : (3e-5, abs(imag(rb.k)))
        @test FC.PEAKS[key][(-1, 0)] == big && abs(imag(ra.k)) != abs(imag(rb.k))
        # the slaving settings follow grid_tol (`slave_options(grid_tol)`), the defaults bit for bit at 1e-3; on the
        # stiff stack (4 slaved nodes) a grid_tol of 10 accepts the maps at a change of 1 and moves k by rounding only
        @test FC.slave_options(1e-3) == FC.slave_options()
        s5 = FC.slave_options(1e-5)
        @test s5.tol == FC.MODEL_SHARE * 1e-5 && s5.stop == s5.inner == s5.tol / 100
        @test s5.order == FC.slave_options().order
        ps = merge(p, (K = s.k .* 1e-4,))
        rs = first(FC.adapt_nodes(_ -> stiff_stack(1e-6, 3000, 30000), (1e-6,); tol = 1e-3, passes = 2))
        fsp = FC.face_spec_at(1e-6, ps, op; nodes = rs)
        kd = FC.face_solve_column(fsp; n = 2, cell_rule = :slaved).k
        kl = FC.face_solve_column(fsp; n = 2, cell_rule = :slaved, slaving = FC.slave_options(10.0)).k
        @test kl != kd
        @test FC.forced_response(1e-6, ps, op, 2, rs).k == kd
        @test FC.forced_response(1e-6, ps, merge(op, (grid_tol = 10.0,)), 2, rs).k == kl
        delete!(FC.PEAKS, key)
    end

    @testset "rotating chains: Coriolis coupling, energy closure, mirror symmetry" begin
        rel(a, b) = abs(a - b) / abs(b)
        # the stack without mush (threshold 1, drained = undrained modulus) and with it
        fstack(ω, a, b) = (s = stack_inputs(ω);
            FC.face_spec(ω, s.r, s.ρ, s.η, s.μ, s.κc, s.κc, s.κl, s.ηl, s.ϕ, s.k, s.m_core, s.ρ_core, s.μ_core,
                         s.κ_core; merge(face_kw(a, b), (porosity_thresh = 1.0,))...))
        ch(Ω; nmax = 6, kw...) = FC.rotating_chain(2, 2, nmax; Ω = Ω, kw...)
        c6 = ch(1e-4)
        @test c6.degrees == [2, 4, 6] && c6.tdeg == [3, 5]
        @test FC.block_layout(:fluid, c6).M == 3 * 6 + 2 * 2
        @test FC.block_layout(:mush, c6).toffs == [24, 26]
        @test_throws ArgumentError FC.Chain([2], [2]; tdeg = [1], m = 2)
        @test_throws ArgumentError FC.rotating_chain(4, 2, 3; Ω = 1e-4)
        fs = fstack(1e-5, 1000, 10000)
        s0 = FC.face_solve_column(fs; n = 2, cell_rule = :slaved)
        # Ω = 0: the toroidal blocks and the other degrees decouple (measured 1.7e-12 in k, 3e-11 in the heating)
        c0 = FC.face_solve_column(fs; n = 2, cell_rule = :slaved, chain = FC.rotating_chain(2, 2, 5; Ω = 0.0))
        @test rel(c0.k, s0.k) < 1e-10 && rel(c0.heating.P_total, s0.heating.P_total) < 1e-9
        @test abs(c0.sol.ks[2]) < 1e-14 && all(iszero, c0.sol.ts[1])
        # 2Ω/σ = 20: the Coriolis force does no work, so the heating equals the tidal work; the closure error falls
        # at fourth order with the cell size (measured -3.5e-5, -4.1e-6, -4.0e-7 at 3000, 1000, 300 m)
        clo = [FC.face_solve_column(fstack(1e-5, a, 10a); n = 2, cell_rule = :slaved, chain = c6).closure - 1
               for a in (3000, 1000, 300)]
        @test abs(clo[3]) < 1e-6 && abs(clo[1]) / abs(clo[3]) > 30
        c = FC.face_solve_column(fs; n = 2, cell_rule = :slaved, chain = c6)
        @test rel(c.k, s0.k) > 1e-3 && c.passive                   # rotation matters here (measured 2.2e-3)
        @test maximum(abs, c.sol.ts[1][1, :]) > 1e-3 * maximum(abs, c.sol.y[2, :])   # toroidal flow excited
        # a coupling block with the wrong sign breaks the anti-Hermitian form: closure off by order one (measured 0.51)
        FC.CORIOLIS_TV_SIGN[] = -1.0
        cbad = try
            FC.face_solve_column(fs; n = 2, cell_rule = :slaved, chain = c6)
        finally
            FC.CORIOLIS_TV_SIGN[] = 1.0
        end
        @test abs(cbad.closure - 1) > 0.1
        # mirror symmetry k(σ; Ω) = conj k(-σ; -Ω)
        cm = FC.face_solve(fstack(-1e-5, 1000, 10000), 2; cell_rule = :slaved, chain = ch(-1e-4))
        @test rel(cm.k, conj(c.k)) < 1e-10
        # the Simpson rule gives the same k (both fourth order, no slaved node in this stack)
        @test rel(FC.face_solve(fs, 2; cell_rule = :simpson, chain = c6).k, c.k) < 1e-8
        # truncation: n_max 8 against 12 (measured 2.1e-5 in Im k)
        c8 = FC.face_solve(fs, 2; cell_rule = :slaved, chain = ch(1e-4; nmax = 8))
        c12 = FC.face_solve(fs, 2; cell_rule = :slaved, chain = ch(1e-4; nmax = 12))
        @test rel(imag(c8.k), imag(c12.k)) < 1e-4
        # traditional approximation: a different k (measured 1.1e-3), still no work done
        ct = FC.face_solve_column(fs; n = 2, cell_rule = :slaved, chain = ch(1e-4; full = false))
        @test rel(ct.k, c.k) > 1e-4 && abs(ct.closure - 1) < 1e-5
        # Coriolis terms only in the listed node classes; listing every class present changes nothing
        chf = ch(1e-4; cor_classes = [:fluid]); ch0 = ch(0.0)
        ωs = fs.σ / fs.scales.ω0
        for i in (1, length(fs.grid.r))
            cls = fs.grid.types[i]
            Af = FC.node_matrix(fs.mat[i], fs.grid.r[i], cls, ωs, chf, fs.scales; inertial_terms = true)
            ref = FC.node_matrix(fs.mat[i], fs.grid.r[i], cls, ωs, cls === :fluid ? c6 : ch0, fs.scales;
                                 inertial_terms = true)
            @test Af == ref
        end
        @test any(!=(:fluid), fs.grid.types) && any(==(:fluid), fs.grid.types)
        call = ch(1e-4; cor_classes = unique(fs.grid.types))
        @test rel(FC.face_solve(fs, 2; cell_rule = :slaved, chain = call).k, c.k) < 1e-12
        # with the mush (the Coriolis force acts on the mixture, not on the relative melt flow): no work either,
        # closure error measured 1.6e-3, 1.7e-4, 4.2e-6, 6.2e-8 at 3000, 1000, 300, 100 m (σ = 5e-5)
        mstack(ω, a, b) = face_stack(ω, a, b)
        @test count(==(:mush), mstack(5e-5, 1000, 10000).grid.types) > 30
        cmu = [FC.face_solve_column(mstack(5e-5, a, 10a); n = 2, cell_rule = :slaved, chain = c6).closure - 1
               for a in (1000, 300)]
        @test abs(cmu[2]) < 6e-6 && abs(cmu[1]) / abs(cmu[2]) > 30
        # fitted group cells (stiff mush, no node slaved): Ω = 0 heats as the spheroidal degrees (measured 4e-14);
        # rotating, the closure error falls with the cell size (measured -9.2e-5, -1.06e-5 at 3000, 1000 m)
        f0 = FC.face_solve_column(stiff_stack(5e-5, 1000, 10000); n = 2, FIT..., chain = ch(0.0))
        f1 = FC.face_solve_column(stiff_stack(5e-5, 1000, 10000); n = 2, FIT..., degrees = [2, 4, 6], forced = [2])
        @test count(x -> x isa FC.FittedCell && x.nf > 0, f0.sol.cellinfo) > 10
        @test rel(f0.heating.P_total, f1.heating.P_total) < 1e-10
        cf = [FC.face_solve_column(stiff_stack(2e-4, a, 10a); n = 2, FIT..., chain = ch(3.5e-4)).closure - 1
              for a in (3000, 1000)]
        @test abs(cf[2]) < 5e-5 && abs(cf[1]) / abs(cf[2]) > 4
        # slaved fluid runs carry the toroidal pairs as fast slots, with U, V, X, Y of each spheroidal degree: Phi and
        # Psi are left (the shear pair alone leaves U and X as well)
        ss = FC.SlaveSpec(:fluid, c6); sp = FC.SlaveSpec(:fluid, c6; set = :pair)
        @test all(in(ss.fast), 19:22)                      # W, T of degrees 3 and 5 after 3 x 6 spheroidal slots
        @test ss.slow == [3, 6, 9, 12, 15, 18] && sp.slow == [1, 3, 4, 6, 7, 9, 10, 12, 13, 15, 16, 18]
        # σ = 1e-9 (2Ω/σ = 2e5), m = 1: closure measured 3.3e-9; with z_i = R_i z_{i+1} in the back substitution
        # it was 1.3e-5
        clow = FC.face_solve_column(face_stack(1e-9, 3000, 30000); n = 2, cell_rule = :slaved,
                                    chain = FC.rotating_chain(2, 1, 12; Ω = 1e-4))
        @test abs(clow.closure - 1) < 1e-7
    end

    @testset "column workspace: reused matrices, unchanged solves" begin
        # slaved mush with end cells, rotating chain (28 states, pivoted elimination): every matrix of the solve comes
        # from the workspace (measured 36 slaved and 2 end cells)
        ch6 = FC.rotating_chain(2, 2, 6; Ω = 1e-4)
        solve(ω; kw...) = FC.face_solve_column(stiff_stack(ω, 1000, 10000); n = 2, cell_rule = :slaved,
                                               slave_classes = (:mush,), chain = ch6, kw...)
        nfree(w) = sum(length, values(w.free); init = 0)
        ref = solve(1e-4)
        @test count(c -> c isa FC.SlavedCell, ref.sol.cellinfo) > 10
        @test count(c -> c isa FC.EndCell, ref.sol.cellinfo) == 2 && maximum(size(a, 1) for a in ref.sol.A) > 8
        w = FC.ColumnWork()
        a = solve(1e-4; work = w)
        n1 = length(w.used); X = w.used[1]
        @test n1 > 100 && w.pivot !== nothing
        # same values with and without the workspace (same kernels on matrices of the same size)
        @test a.k == ref.k && a.heating.P_total == ref.heating.P_total
        FC.reset!(w)
        @test isempty(w.used) && nfree(w) == n1
        # the same solve again takes the same matrices, nothing new
        solve(1e-4; work = w)
        @test nfree(w) == 0 && length(w.used) == n1 && any(Y -> Y === X, w.used)
        FC.reset!(w)
        # another frequency overwrites the matrices; the first again gives the same values (no stale contents used)
        b = solve(5e-5; work = w); FC.reset!(w)
        @test b.k != ref.k
        c = solve(1e-4; work = w)
        @test c.k == ref.k && c.heating.P_total == ref.heating.P_total
        # a smaller chain: the elimination storage is replaced, sizes this solve did not use are dropped at the reset
        FC.reset!(w); pw = w.pivot; big = maximum(maximum, keys(w.free))
        solve(1e-4; work = w, chain = FC.rotating_chain(2, 2, 4; Ω = 1e-4))
        @test w.pivot !== pw
        FC.reset!(w)
        @test maximum(maximum, keys(w.free)) < big
        # the pool: one workspace per concurrent call, kept until freed
        FC.free_work!(); w1 = FC.take_work(); w2 = FC.take_work()
        @test w1 !== w2
        FC.give_work(w1); FC.give_work(w2)
        @test length(FC.WORKS) == 2
        FC.free_work!()
        @test isempty(FC.WORKS)
    end

    @testset "inviscid fluid: Kelvin modes, drag shell, rotating shell" begin
        rel(a, b) = abs(a - b) / abs(b)
        ρ = 5000.0; R = 6.371e6
        # homogeneous, nearly incompressible fluid sphere without drag (liquid core of 0.02 R): k_n = k_n(0) / (1 - x^2)
        # with k_n(0) = 3 / (2(n - 1)), x = ω / ω_n and the Kelvin mode ω_n^2 = 2n(n - 1) / (2n + 1) g / R; below,
        # between and above the resonance (measured below 1e-14 on 41 nodes)
        g = 4π / 3 * Gc_face() * ρ * R
        for n in (2, 3), x in (0.5, 1.3, 3.0)
            ωn = sqrt(2n * (n - 1) / (2n + 1) * g / R)
            fs = fluid_shell(x * ωn, 0.0, 200000; α = 0.02, core = "liquid")
            @test all(==(:inviscid), fs.grid.types) && length(fs.grid.r) == 41
            c = FC.face_solve_column(fs; n = n, cell_rule = :simpson)
            @test rel(c.k, 3 / (2(n - 1)) / (1 - x^2)) < 1e-12 && abs(c.closure - 1) < 1e-12
            # the static Love number k_n(0) misses by x^2 / (1 - x^2) (a third at x = 0.5)
            @test rel(c.k, 3 / (2(n - 1))) > 0.3
        end
        # fluid shell with drag over a rigid core (Ogilvie 2009, as the isotropic-drag testset): without shear layers
        # 41 nodes reach the offset of the σ -> 0 closed form (measured +1.28e-3 horizontal, +1.65e-3 isotropic, the
        # same on 121 nodes) and close the energy to rounding; the viscous class on these nodes misses by 97 %
        α = 0.5; a5 = α^5
        Ωd = sqrt(4π / 3 * Gc_face() * ρ); Ω = 0.05 * Ωd; γ = 1e-2 * Ω; σ = 0.5 * Ω
        Dfull = (1 - a5) * (1 / 2 + a5 / 3)
        Dhor = 6 * ((1 - a5) / 20 + a5 / 3 * log(1 / α) + a5^2 * (1 / a5 - 1) / 45)
        Qa(D) = 15 / 4 * (γ / Ω) * D / (1 - a5)^2
        Q(c) = -imag(c.k) / (Ω / Ωd)^2 / (σ / Ω)
        for (σr, D) in ((0.0, Dhor), (γ, Dfull))
            c1, c3 = (FC.face_solve_column(fluid_shell(σ, γ, dr; σr = σr); n = 2, cell_rule = :simpson)
                      for dr in (100000, 30000))
            @test rel(Q(c1), Qa(D)) < 3e-3 && rel(Q(c1), Q(c3)) < 1e-5
            @test abs(c1.closure - 1) < 1e-12 && abs(c3.closure - 1) < 1e-12
        end
        cv = FC.face_solve_column(fluid_shell(σ, γ, 100000; cls = :fluid); n = 2, cell_rule = :simpson)
        @test rel(Q(cv), Qa(Dhor)) > 0.5
        # rotating shell, m = 2 and m = 0 chains to n_max 8, 2Ω/σ from 1.8 to 2000: the Coriolis force does no work, so
        # the face fluxes close the energy (measured at most 8e-10); 41 nodes give Im k to 1.4e-5 of 321 nodes
        Ω = 0.2 * Ωd; γ = 1e-2 * Ω
        for s in (0.3, 1.1, 1e-3), m in (2, 0)
            ch = FC.rotating_chain(2, m, 8; Ω = Ω)
            c1, c3 = (FC.face_solve_column(fluid_shell(s * Ω, γ, dr); n = 2, cell_rule = :simpson, chain = ch)
                      for dr in (100000, 10000))
            @test abs(c1.closure - 1) < 1e-8 && abs(c3.closure - 1) < 1e-8
            @test rel(imag(c1.k), imag(c3.k)) < 5e-5
            @test c3.passive && imag(c3.k) < 0
        end
        # the tangential motion is rebuilt at the nodes: toroidal flow of the m = 2 chain at σ = 0.3 Ω
        c = FC.face_solve_column(fluid_shell(0.3Ω, γ, 30000); n = 2, cell_rule = :simpson,
                                 chain = FC.rotating_chain(2, 2, 8; Ω = Ω))
        @test maximum(abs, c.sol.ts[1][1, :]) > 1e-3 * maximum(abs, c.sol.y[2, :])
        @test all(iszero, c.sol.ts[1][2, :])                     # no toroidal traction in an inviscid fluid
        @test all(iszero, c.sol.y[4, :])                         # nor spheroidal shear traction (Y)
    end

    @testset "inviscid fluid: dynamic pressure state" begin
        rel(a, b) = abs(a - b) / abs(b)
        # stratified shells (K = 1e12 Pa) at σ = 1e-6 rad/s with σ_R = 1e-5 s^-1: density 6000 -> 4000 (stable),
        # 4000 -> 6000 (unstable) and 5270 -> 4730 kg m^-3 (close to adiabatic)
        σ = 1e-6; γ = 1e-5; ch = FC.Chain(2)
        for (lab, ρb, ρt) in (("stable", 6000.0, 4000.0), ("unstable", 4000.0, 6000.0), ("adiabatic", 5270.0, 4730.0))
            fs = fluid_shell(σ, γ, 100000; ρb = ρb, ρt = ρt, K = 1e12)
            fg = fs.grid; sc = fs.scales; m = fs.material
            j = cld(length(fg.r), 2); P = fs.pieces[fg.piece[j]]; mt = fs.mat[j]; r = fg.r[j]
            δ = 1e-5 * sc.R0
            dρ = (FC.material_at(m, r + δ, P).ρ - FC.material_at(m, r - δ, P).ρ) / 2δ
            # the cell matrix in (U, Phi, D, Psi~) is the fluid matrix with V eliminated (in U, Phi, X, Psi), in the
            # variables X = a U - ρ Phi - D, Psi = Psi~ - c U: W^-1 A W - W^-1 W' (a = ρg, c = 4πGρ, non-dimensional)
            ρs = mt.ρ / sc.ρ0; g = mt.g / sc.g0; rs = r / sc.R0; G4 = 4π * FC.G / sc.G0
            ρp = dρ * sc.R0 / sc.ρ0; gp = G4 * ρs - 2g / rs
            kept, el, al = FC.inviscid_index(ch)
            F = FC.node_matrix(mt, r, :fluid, σ / sc.ω0, 2, sc; inertial_terms = true)
            Aold = F[kept, kept] - F[kept, el] * (F[al, el] \ F[al, kept])
            W = ComplexF64[1 0 0 0; 0 1 0 0; ρs*g -ρs -1 0; -G4*ρs 0 0 1]
            Wp = zeros(ComplexF64, 4, 4); Wp[3, 1] = ρp * g + ρs * gp; Wp[3, 2] = -ρp; Wp[4, 1] = -G4 * ρp
            A = FC.add_density_slope!(FC.node_matrix(mt, r, :inviscid, σ / sc.ω0, ch, sc; inertial_terms = true), ρp,
                                      mt, ch, sc)
            @test opnorm(A - W \ (Aold * W - Wp)) < 1e-9 * opnorm(A)
            # its fast pair is the drag-limited buoyancy wave of the profile, R0 k_h |N| / (σ |σ + i σ_R|)^1/2 with
            # N^2 = -g (ρ'/ρ + ρ g / K) (measured to 2e-6, for N^2 of either sign)
            N2 = -mt.g * (dρ / mt.ρ + mt.ρ * mt.g / real(mt.Ks))
            ev = sort(eigvals(A), by = abs)
            @test rel(sqrt(abs(ev[3] * ev[4])), sc.R0 * sqrt(6) / r * sqrt(abs(N2)) / sqrt(σ * abs(σ + im * γ))) < 1e-4
            @test lab == "unstable" ? N2 < 0 : lab == "stable" ? N2 > 5e-7 : abs(N2) < 3e-8
        end
        # cells converge at third to fourth order (stable shell, Im k at 25, 12.5, 6.25 km: steps 1.1e-8, 1.4e-9),
        # and the face fluxes close the energy to rounding
        cs = [FC.face_solve_column(fluid_shell(σ, γ, dr; ρb = 6000.0, ρt = 4000.0, K = 1e12); n = 2,
                                   cell_rule = :slaved) for dr in (25000, 12500, 6250)]
        d = abs.(diff(imag.(getfield.(cs, :k))))
        @test d[1] / d[2] > 5 && d[2] < 1e-4 * abs(imag(cs[3].k))
        @test all(c -> abs(c.closure - 1) < 1e-12, cs)
        # the grid error estimate (stage values in the cell variables) predicts the error against 3 km cells
        mk(dr) = fluid_shell(σ, γ, dr; ρb = 6000.0, ρt = 4000.0, K = 1e12)
        ref = FC.face_solve_column(mk(3125); n = 2, cell_rule = :slaved)
        est = FC.face_error_estimate(mk(50000))
        @test 0.3 < abs(imag(est.k - est.k2)) / abs(imag(est.k - ref.k)) < 3
        radii, _ = FC.adapt_nodes(ω -> mk(50000), (σ,); tol = 1e-5, passes = 3)
        sa = FC.face_solve_column(FC.with_nodes(mk(50000), radii); n = 2, cell_rule = :slaved)
        @test rel(imag(sa.k), imag(ref.k)) < 1e-5 && length(radii) < length(mk(6250).grid.r)
        # rounding at 1e-9 rad/s: moving every node by 1e-12 of its radius moved Im k by 2.3e-9 (D a state), against
        # 7.6e-3 with D recovered from U, Phi, X (B D of order one, |B| about 1e8 here)
        fl = fluid_shell(1e-9, γ, 50000; ρb = 6000.0, ρt = 4000.0, K = 1e12)
        rj = [i in (1, length(fl.grid.r)) ? x : x * (1 + 1e-12 * sin(7.0 * i)) for (i, x) in enumerate(fl.grid.r)]
        k0, k1 = (FC.face_solve_column(FC.with_nodes(fl, x); n = 2, cell_rule = :slaved, slave_classes = (:mush,)).k
                  for x in (fl.grid.r, rj))
        @test rel(imag(k1), imag(k0)) < 1e-7
    end

    # moves every inner node of fs by 1e-12 of its radius
    jittered(fs) = FC.with_nodes(fs, [i in (1, length(fs.grid.r)) ? x : x * (1 + 1e-12 * sin(7.0 * i))
                                      for (i, x) in enumerate(fs.grid.r)])

    @testset "inviscid fluid: slaved buoyancy pairs at low frequency" begin
        rel(a, b) = abs(a - b) / abs(b)
        γ = 1e-5
        shell(σ, dr) = fluid_shell(σ, γ, dr; ρb = 6000.0, ρt = 4000.0, K = 1e12)
        # at 1e-6 rad/s the buoyancy pair is not slaved anywhere, and the rows are those of the plain inviscid cells
        hi = shell(1e-6, 50000)
        sh = FC.face_solve_column(hi; n = 2, cell_rule = :slaved)
        @test !any(sh.sol.slaving.slaved)
        @test sh.k == FC.face_solve_column(hi; n = 2, cell_rule = :slaved, slave_classes = (:mush,)).k
        # from about 1e-9 rad/s the pair decays within a cell and every inner node is slaved. Im k converges with the
        # grid (50 and 25 km cells agree to 3e-9; without the slaving they differ by a factor of 2 at 1e-14 rad/s)
        imk = Dict{Float64,Float64}()
        for σ in (1e-12, 1e-14)
            s1, s2 = (FC.face_solve_column(shell(σ, dr); n = 2, cell_rule = :slaved) for dr in (50000, 25000))
            @test count(s1.sol.slaving.slaved) == length(s1.sol.r) - 2
            @test rel(imag(s2.k), imag(s1.k)) < 1e-7
            @test abs(s1.closure - 1) < 1e-8 && abs(s2.closure - 1) < 1e-8
            imk[σ] = imag(s1.k)
        end
        # Im k falls as σ^(1/2) (measured ratio 10.002 over two decades; 66 without the slaving), as a layer of width
        # ∝ (σ σ_R)^(1/2) at each end of the shell would give
        @test abs(imk[1e-12] / imk[1e-14] - 10) < 1e-2
        # rounding: the node jitter moves Im k by 9e-16 (0.18 without the slaving)
        lo = shell(1e-14, 50000)
        k0, k1 = (FC.face_solve_column(f; n = 2, cell_rule = :slaved).k for f in (lo, jittered(lo)))
        @test rel(imag(k1), imag(k0)) < 1e-10
        u0, u1 = (FC.face_solve_column(f; n = 2, cell_rule = :slaved, slave_classes = (:mush,)).k
                  for f in (lo, jittered(lo)))
        @test rel(imag(u1), imag(u0)) > 1e-3
        # the slaving check of a cell: a change of Im B below `cfloor` ulp of Re B is rounding (45 ulp here)
        Y = fill(complex(26.0, 3e-11), 1, 1)
        @test FC.reduced_change(Y .+ 26e-14im, Y, 100.0) == 0
        @test rel(FC.reduced_change(Y .+ 26e-14im, Y, 0.0), 26e-14 / 3e-11) < 1e-2
        @test rel(FC.reduced_change(Y .+ 26e-12im, Y, 100.0), 26e-12 / 3e-11) < 1e-4
    end

    @testset "inviscid fluid: a zero of N² inside a knot interval" begin
        rel(a, b) = abs(a - b) / abs(b)
        γ = 1e-5
        shell(σ, dr) = fluid_shell(σ, γ, dr; ρb = 5270.0, ρt = 4730.0, K = 1e12)
        # the near-adiabatic shell has one zero of N² between two knots, where the buoyancy pair stops decaying
        fs = shell(1e-12, 50000); sc = fs.scales
        zs = FC.inviscid_zeros(fs)
        @test length(zs) == 1 && zs[1].lo < zs[1].r0 < zs[1].hi
        z = zs[1]; P = fs.pieces[z.piece]
        Q(r) = (mt = FC.material_at(fs.material, r, P);
                z.slope + (mt.ρ / sc.ρ0)^2 * (mt.g / sc.g0) / real(mt.Ks / sc.μ0))
        @test Q(z.r0 - 1e3) * Q(z.r0 + 1e3) < 0 && abs(Q(z.r0)) < 1e-6 * abs(Q(z.r0 - 1e5))
        # a chain's width is that of its widest branch, without rotation the degree-2 one (1167 m); squaring the
        # eigenvalues without the shift by their mean would carry the trace into it (1343 m)
        ch = FC.rotating_chain(2, 2, 6; Ω = 1e-20); c2 = FC.Chain(2)
        wc = FC.zero_width(fs, z, ch, FC.SlaveSpec(:inviscid, ch))
        w2 = FC.zero_width(fs, z, c2, FC.SlaveSpec(:inviscid, c2))
        @test rel(wc, w2) < 1e-6 && rel(w2, 1167.0) < 1e-3
        # at 1e-9 rad/s the zero is not bridged and the cells near it do not converge: the run splits into two stretches
        # (nodes 2 to 37 and 64 to 80, the zero before node 49); at 1e-12 and 1e-14 the zero is bridged. Im k converges
        # with the grid, falls as σ^(1/2) and carries no rounding of the cancellation
        for σ in (1e-9, 1e-12, 1e-14)
            s1, s2 = (FC.face_solve_column(shell(σ, dr); n = 2, cell_rule = :slaved) for dr in (50000, 25000))
            @test rel(imag(s2.k), imag(s1.k)) < 1e-6
            sl = s1.sol.slaving
            @test σ == 1e-9 ? sl.ntreated == 0 && length(sl.stretch_spans) == 2 : sl.ntreated == 1
        end
        lo = shell(1e-14, 50000)
        k0, k1 = (FC.face_solve_column(f; n = 2, cell_rule = :slaved).k for f in (lo, jittered(lo)))
        @test rel(imag(k1), imag(k0)) < 1e-10
        @test abs(imag(FC.face_solve_column(fs; n = 2, cell_rule = :slaved).k) / imag(k0) - 10) < 1e-2
    end

    @testset "inviscid fluid: buried liquid region" begin
        rel(a, b) = abs(a - b) / abs(b)
        # liquid region from 1000 to 3000 km (1e4 kg m^-3, K 1e14 Pa, η 1e-2 Pa s) on a solid inner core, under a
        # solid mantle; constant layers, so the liquid faces are steps
        function buried(ω, dr; kw...)
            Nl = 30; R = 6.0e6; ri = 1.0e6
            r = collect(range(ri, R, length = Nl + 1))
            liq = 0.5 .* (r[1:end-1] .+ r[2:end]) .< 3.0e6
            ρ = [l ? 1e4 : 4500.0 - 30.0 * j for (j, l) in enumerate(liq)]
            η = [l ? 1e-2 : 1e20 for l in liq]
            μ = [l ? ComplexF64(1im * ω * e) : ComplexF64(maxwellf(5e10, e, ω)) for (l, e) in zip(liq, η)]
            K = [l ? 1e14 : 2e11 for l in liq]
            return FC.face_spec(ω, r, ρ, η, μ, ComplexF64.(K), ComplexF64.(K), K, 1e-2, zeros(Nl), zeros(Nl),
                                4π / 3 * ri^3 * 12000.0, 12000.0, ComplexF64(1.5e11), ComplexF64(1.3e12);
                                merge((σ_R = 1e-5, dr_min = dr, dr_max = dr + 1, core = "solid", porosity_thresh = 1.0,
                                       visc_fluid = 1e8, profile = :layers), kw)...)
        end
        f0 = buried(1e-5, 50000); fo = buried(1e-5, 50000; buried_class = :off)
        fi = buried(1e-5, 50000; buried_class = :inviscid); ff = buried(1e-5, 50000; buried_class = :fluid)
        # default: the liquid is classed as the interior around it (here solid), as before
        @test !any(P -> P.buried || P.cls in (:fluid, :inviscid), f0.pieces)
        @test FC.face_solve(f0, 2; cell_rule = :slaved).k == FC.face_solve(fo, 2; cell_rule = :slaved).k
        # buried: fluid pieces of the given class from 1000 to 3000 km, dragged, closed pores at the face above
        for (fs, cls) in ((fi, :inviscid), (ff, :fluid))
            bur = filter(P -> P.buried, fs.pieces)
            @test all(P -> P.cls === cls && P.dragged, bur) && !isempty(bur)
            @test minimum(P -> P.lo, bur) ≈ 1.0e6 && maximum(P -> P.hi, bur) ≈ 3.0e6
            @test count(==(cls), fs.grid.types) > 10
            top = findlast(P -> P.buried, fs.pieces)
            @test FC.link_pores(fs.pieces[top], fs.pieces[top+1], :open) === :closed
        end
        @test FC.link_pores(f0.pieces[1], f0.pieces[2], :open) === :open
        # inviscid: energy closure, convergence with the cell size, heating in the liquid
        ci = [FC.face_solve_column(buried(1e-5, dr; buried_class = :inviscid); n = 2, cell_rule = :slaved)
              for dr in (50000, 25000)]
        @test all(c -> abs(c.closure - 1) < 1e-5, ci) && rel(imag(ci[1].k), imag(ci[2].k)) < 1e-3
        H = ci[2].heating
        E = (H.shear .+ H.bulk .+ H.darcy .+ H.drag) .* (H.r_cells[2:end] .^ 3 .- H.r_cells[1:end-1] .^ 3) ./ 3
        @test minimum(E) > -1e-10 * maximum(E) && sum(E[H.r_cells[2:end] .<= 3.0e6 + 1]) > 0
        cr = FC.face_solve_column(buried(1e-5, 50000; buried_class = :inviscid); n = 2, cell_rule = :slaved,
                                  chain = FC.rotating_chain(2, 2, 6; Ω = 7.27e-5))
        @test abs(cr.closure - 1) < 1e-5 && cr.passive
        # options and the tangential rows without inertia or drag
        @test_throws ArgumentError buried(1e-5, 50000; buried_class = :mush)
        @test_throws ArgumentError buried(1e-5, 50000; fluid_class = :off)
        @test_throws ArgumentError FC.face_solve(buried(1e-5, 50000; buried_class = :inviscid, σ_R = 0.0,
                                                        inertial_terms = false), 2; cell_rule = :slaved)
    end

    @testset "buried fluid below a solid: lid over an ocean, ocean between solids, liquid outer core" begin
        rel(a, b) = abs(a - b) / abs(b)
        # uniform regions (r_top, ρ, μ0, K, η) over a seed core, each face a step; μ0 = 0 marks a fluid (μ = i ω η)
        function regions(ω, regs; rC = 3.0e6, ρc = 9000.0, Kc = 1e11, core = "liquid", μc = 0.1, dr = 50000, kw...)
            Nl = length(regs); r = vcat(rC, [g[1] for g in regs])
            ρ = [g[2] for g in regs]; K = [g[4] for g in regs]; η = [g[5] for g in regs]
            μ = [g[3] == 0 ? ComplexF64(1im * ω * g[5]) : ComplexF64(maxwellf(g[3], g[5], ω)) for g in regs]
            return FC.face_spec(ω, r, ρ, η, μ, ComplexF64.(K), ComplexF64.(K), K, 1.0, zeros(Nl), zeros(Nl),
                                4π / 3 * rC^3 * ρc, ρc, ComplexF64(μc), ComplexF64(Kc);
                                merge((σ_R = 1e-5, dr_min = dr, dr_max = dr + 1, core = core, porosity_thresh = 1.0,
                                       visc_fluid = 1e8, profile = :layers), kw)...)
        end
        # lid over an ocean that reaches the core; ocean between a mantle and a lid; liquid outer core under a mantle
        lid(μ; ηf = 1e3) = [(5.8e6, 4000.0, 0.0, 1e11, ηf), (6.0e6, 3000.0, μ, 1e11, 1e24)]
        mid(μ; ηf = 1e3) = [(5.0e6, 4500.0, μ, 1e11, 1e24), (5.8e6, 3500.0, 0.0, 1e11, ηf),
                            (6.0e6, 3000.0, μ, 1e11, 1e24)]
        core(; cut = false) = cut ? [(6.371e6, 4500.0, 7e10, 2e11, 1e21)] :
                                    [(3.48e6, 1.1e4, 0.0, 1e16, 1e3), (6.371e6, 4500.0, 7e10, 2e11, 1e21)]
        ckw(cut) = (rC = cut ? 3.48e6 : 1.221e6, ρc = 1.1e4, Kc = 1e16)

        # classes from the local statements: the buried ocean is fluid with buried_class on, solid by default
        f2 = regions(1e-5, mid(5e10); buried_class = :fluid)
        @test [P.cls for P in f2.pieces] == [:solid, :fluid, :solid]
        @test [P.buried for P in f2.pieces] == [false, true, false]
        @test [P.dragged for P in f2.pieces] == [false, true, false]
        @test all(P -> P.cor, f2.pieces)
        @test all(P -> P.cls === :solid && !P.buried, regions(1e-5, mid(5e10)).pieces)
        @test [P.cls for P in regions(1e-5, lid(5e10); buried_class = :inviscid).pieces] == [:inviscid, :solid]
        # without the lid the ocean is the surface fluid (fluid_class), not buried
        fs_open = regions(1e-5, lid(5e10)[1:1]; buried_class = :inviscid)
        @test only(fs_open.pieces).cls === :fluid && !only(fs_open.pieces).buried
        # closed pores at both faces of the buried ocean
        @test FC.link_pores(f2.pieces[1], f2.pieces[2], :open) === :closed
        @test FC.link_pores(f2.pieces[2], f2.pieces[3], :open) === :closed

        # free slip at both faces (solid below and solid above the fluid): no shear traction on either side, V jumps
        for cls in (:fluid, :inviscid)
            fs = regions(1e-5, mid(5e10); buried_class = cls)
            sol = FC.face_solve(fs, 2; cell_rule = :slaved)
            Ym = maximum(abs, sol.y[4, :]); Vm = maximum(abs, sol.y[2, :])
            links = findall(fs.grid.link)
            @test length(links) == 2
            for i in links
                @test abs(sol.y[4, i]) < 1e-10 * Ym && abs(sol.y[4, i+1]) < 1e-10 * Ym
                @test abs(sol.y[2, i] - sol.y[2, i+1]) > 1e-2 * Vm
            end
        end

        # static limit: a weak lid over the ocean gives the equilibrium tide of the density profile (Saito), and a
        # homogeneous body with a rigid shell under the ocean gives 3/2
        ke = FC.equilibrium_k(regions(1e-8, lid(1e4)).material.p, 9000.0, 2; sub = 256)
        for cls in (:fluid, :inviscid)
            k = FC.face_solve(regions(1e-8, lid(1e4); buried_class = cls, dr = 20000), 2; cell_rule = :slaved).k
            @test abs(k - ke) < 1e-6                     # measured 2.6e-7 (fluid), 1.7e-7 (inviscid): the lid rigidity
        end
        hom = [(5.0e6, 4000.0, 1e15, 1e16, 1e24), (5.8e6, 4000.0, 0.0, 1e16, 1e3), (6.0e6, 4000.0, 1e4, 1e16, 1e24)]
        kh = FC.face_solve(regions(1e-8, hom; ρc = 4000.0, Kc = 1e16, buried_class = :inviscid, dr = 20000), 2;
                           cell_rule = :slaved).k
        @test abs(kh - 1.5) < 1e-5                       # measured 2.8e-6: the shell compressibility (9e-9 at K = 1e18)

        # dynamic (σ = 1e-5, viscous ocean 1e9 Pa s): no work lost, closure error at fourth order, passive, no negative
        # heating in a cell
        for cls in (:fluid, :inviscid)
            cs = [FC.face_solve_column(regions(1e-5, mid(5e10; ηf = 1e9); buried_class = cls, dr = dr,
                                               visc_fluid = 1e12); n = 2, cell_rule = :slaved) for dr in (40000, 20000)]
            # measured 1.5e-5 (fluid) and 6.1e-10 (inviscid) at 20 km, ratios 15 and 16
            H = cs[2].heating
            E = (H.shear .+ H.bulk .+ H.darcy .+ H.drag) .* (H.r_cells[2:end] .^ 3 .- H.r_cells[1:end-1] .^ 3) ./ 3
            @test abs(cs[2].closure - 1) < 3e-5 && abs(cs[1].closure - 1) / abs(cs[2].closure - 1) > 10
            @test all(c -> c.passive, cs) && minimum(E) >= 0
        end

        # liquid outer core without drag against the analytic liquid core at the CMB (the same mass and density)
        for σ in (1e-6, 1e-4)
            kr = FC.face_solve(regions(σ, core(cut = true); ckw(true)..., core = "inertial-liquid", σ_R = 0.0), 2;
                               cell_rule = :slaved).k
            for cls in (:fluid, :inviscid)
                k = FC.face_solve(regions(σ, core(); ckw(false)..., buried_class = cls, σ_R = 0.0), 2;
                                  cell_rule = :slaved).k
                @test rel(k, kr) < 1e-5                  # measured 2.3e-7 (fluid), 7e-11 (inviscid)
            end
        end
        # with the drag the core heats (measured share 0.7 of the heating at σ = 1e-5) and Re k stays
        c = FC.face_solve_column(regions(1e-5, core(); ckw(false)..., buried_class = :inviscid); n = 2,
                                 cell_rule = :slaved)
        kr = FC.face_solve(regions(1e-5, core(cut = true); ckw(true)..., core = "inertial-liquid"), 2;
                           cell_rule = :slaved).k
        # measured: Im k 3.5 times the analytic core's, Re k within 9.6e-7
        @test imag(c.k) / imag(kr) > 2 && rel(real(c.k), real(kr)) < 1e-5 && abs(c.closure - 1) < 1e-5

        # the ocean classed as a solid (old rule: μ = i σ η, welded faces) against the buried classes (free slip),
        # without drag: a nearly incompressible ocean has no shear strength either way, so k agrees (measured 1.3e-9 on
        # adapted grids). A compressible ocean of uniform density is unstably stratified (N^2 = -g^2 ρ / K) and the two
        # differ there by up to 9e-5 (K = 5e10), so the check uses K = 1e16. The fluid class with no slip is the old
        # rule.
        stiff = [(5.0e6, 4500.0, 7e10, 2e11, 1e22), (5.8e6, 3500.0, 0.0, 1e16, 1e3), (6.0e6, 3000.0, 5e10, 1e11, 1e24)]
        ko = FC.face_solve(regions(1e-6, stiff; σ_R = 0.0, dr = 10000), 2; cell_rule = :slaved).k
        for cls in (:fluid, :inviscid)
            k = FC.face_solve(regions(1e-6, stiff; buried_class = cls, σ_R = 0.0, dr = 10000), 2; cell_rule = :slaved).k
            @test rel(real(k), real(ko)) < 1e-7          # measured 3.2e-10 (fluid), 3.7e-10 (inviscid)
        end
        kn = FC.face_solve(regions(1e-6, stiff; buried_class = :fluid, slip = :noslip, σ_R = 0.0, dr = 10000), 2;
                           cell_rule = :slaved).k
        @test rel(kn, ko) < 1e-12

        # porosity crossings inside a buried fluid are no breakpoints (interpolated profile, porosity 0 to 0.3)
        function ramp(bc)
            Nl = 20; r = collect(range(3.0e6, 6.0e6, length = Nl + 1)); ω = 1e-5
            fl = 6 .<= (1:Nl) .<= 14
            ϕ = [f ? 0.3 * (j - 6) / 8 : 0.0 for (j, f) in enumerate(fl)]
            η = [f ? 1e3 : 1e22 for f in fl]
            μ = [f ? ComplexF64(1im * ω * e) : ComplexF64(maxwellf(5e10, e, ω)) for (f, e) in zip(fl, η)]
            K = fill(1e11, Nl)
            return FC.face_spec(ω, r, fill(4000.0, Nl), η, μ, ComplexF64.(K), ComplexF64.(K), K, 1.0, ϕ, fill(1e-9, Nl),
                                4π / 3 * 3e6^3 * 9000.0, 9000.0, ComplexF64(0.1), ComplexF64(1e11);
                                σ_R = 1e-5, dr_min = 50000, dr_max = 50001, porosity_thresh = 0.1, visc_fluid = 1e8,
                                profile = :interpolated, buried_class = bc)
        end
        po, pf = ramp(:off), ramp(:fluid)
        bur = filter(P -> P.buried, pf.pieces)
        @test length(bur) == 1 && only(bur).cls === :fluid
        @test any(P -> only(bur).lo < P.lo < only(bur).hi, po.pieces)        # the crossing splits the region by default
        @test !any(P -> only(bur).lo < P.lo < only(bur).hi, pf.pieces)
    end

    @testset "Coriolis per region" begin
        rel(a, b) = abs(a - b) / abs(b)
        # liquid outer core (1221 to 3480 km), mantle and an ocean (5800 to 6300 km) under a lid (both fluids buried) or
        # with a fluid top layer (the ocean is then the surface fluid); inviscid fluids
        function g4(ω; lid = true, dr = 100000, kw...)
            r = [1.221e6, 3.48e6, 5.8e6, 6.3e6, 6.371e6]; ρ = [1.1e4, 4500.0, 3000.0, 3000.0]
            η = [1e3, 1e21, 1e3, lid ? 1e24 : 1e3]; K = [1e16, 2e11, 2e10, 1e11]
            μ = ComplexF64[1im * ω * η[1], maxwellf(7e10, η[2], ω), 1im * ω * η[3],
                           lid ? maxwellf(5e10, η[4], ω) : 1im * ω * η[4]]
            return FC.face_spec(ω, r, ρ, η, μ, ComplexF64.(K), ComplexF64.(K), K, 1.0, zeros(4), zeros(4),
                                4π / 3 * r[1]^3 * 1.1e4, 1.1e4, ComplexF64(0.1), ComplexF64(1e16);
                                merge((σ_R = 1e-5, dr_min = dr, dr_max = dr + 1, porosity_thresh = 1.0,
                                       visc_fluid = 1e8, profile = :layers, fluid_class = :inviscid,
                                       buried_class = :inviscid), kw)...)
        end
        σ, Ω = 1e-5, 7.29e-5
        ch, ch0 = FC.rotating_chain(2, 2, 4; Ω = Ω), FC.rotating_chain(2, 2, 4; Ω = 0.0)
        # labels: checked, a repeated one counted once
        @test FC.coriolis_regions(()) == Symbol[]
        @test FC.coriolis_regions(["solid", :buried_fluid, "solid"]) == [:solid, :buried_fluid]
        for bad in (["core"], [:fluid], ["inviscid"])
            @test_throws ArgumentError FC.coriolis_regions(bad)
        end
        @test_throws ArgumentError g4(σ; coriolis_off = ["outer_core"])
        fa = g4(σ); fb = g4(σ; coriolis_off = ["buried_fluid"]); fx = g4(σ; coriolis_off = collect(FC.REGIONS))
        @test [FC.region_label(P) for P in fa.pieces] == [:buried_fluid, :solid, :buried_fluid, :solid]
        @test [FC.region_label(P) for P in g4(σ; lid = false).pieces] ==
              [:buried_fluid, :solid, :surface_fluid, :surface_fluid]
        # the same pieces and nodes, only the flag differs; a label without pieces switches nothing off
        fields(P) = (P.lo, P.hi, P.cls, P.dragged, P.undrained, P.step, P.buried)
        @test map(fields, fa.pieces) == map(fields, fb.pieces) == map(fields, fx.pieces)
        @test fa.grid.r == fb.grid.r && fa.grid.types == fb.grid.types
        @test all(P -> P.cor, fa.pieces) && [P.cor for P in fb.pieces] == [false, true, false, true]
        @test all(P -> P.cor, g4(σ; coriolis_off = ["mush", "surface_fluid"]).pieces)
        # node matrices: those of the non-rotating chain where the force is off
        ωs = fb.σ / fb.scales.ω0
        for i in eachindex(fb.grid.r)
            P = fb.pieces[fb.grid.piece[i]]
            A = FC.node_matrix(fb.mat[i], fb.grid.r[i], fb.grid.types[i], ωs, ch, fb.scales; inertial_terms = true)
            @test A == FC.node_matrix(fb.mat[i], fb.grid.r[i], fb.grid.types[i], ωs, P.cor ? ch : ch0, fb.scales;
                                      inertial_terms = true)
        end
        sol(fs, c) = FC.face_solve_column(fs; n = 2, cell_rule = :slaved, chain = c)
        sa, sb, sx, s0 = sol(fa, ch), sol(fb, ch), sol(fx, ch), sol(fa, ch0)
        # everything off is the non-rotating solve; the buried fluids carry most of the rotational change of k
        # (7.4e-3; 9.1e-5 left without them); the Coriolis force does no work with any choice
        @test rel(sx.k, s0.k) < 1e-13 && rel(sb.k, s0.k) < 0.05 * rel(sa.k, s0.k)
        @test all(s -> abs(s.closure - 1) < 1e-4 && s.passive, (sa, sb, sx))
        # with a fluid top layer: the surface ocean carries most of the change, the core little
        ga, gs, gc, g0 = sol(g4(σ; lid = false), ch), sol(g4(σ; lid = false, coriolis_off = ["surface_fluid"]), ch),
                         sol(g4(σ; lid = false, coriolis_off = ["buried_fluid"]), ch), sol(g4(σ; lid = false), ch0)
        @test rel(gs.k, g0.k) < 0.1 * rel(ga.k, g0.k) && 1e-7 < rel(gc.k, ga.k) < 0.02 * rel(ga.k, g0.k)
        @test all(s -> abs(s.closure - 1) < 1e-4 && s.passive, (ga, gs, gc))
        # toroidal flow: none inside a non-rotating piece, some inside a rotating one
        fc = g4(σ; lid = false, coriolis_off = ["buried_fluid"])
        inpc(fs, j) = [i for i in eachindex(fs.grid.r) if fs.grid.piece[i] == j]
        W(s, idx) = maximum(maximum(abs, t[1, idx]) for t in s.sol.ts)
        @test W(gc, inpc(fc, 1)) < 1e-12 * W(gc, inpc(fc, 3)) && W(ga, inpc(fc, 1)) > 1e-6 * W(ga, inpc(fc, 3))
        # mirror symmetry k(σ; Ω) = conj k(-σ; -Ω) with the core off
        cm = FC.face_solve(g4(-σ; lid = false, coriolis_off = ["buried_fluid"]), 2; cell_rule = :slaved,
                           chain = FC.rotating_chain(2, 2, 4; Ω = -Ω))
        @test rel(cm.k, conj(gc.k)) < 1e-10
        # with cor_classes: the force acts where both allow it (here only in the surface ocean)
        chs = FC.rotating_chain(2, 2, 4; Ω = Ω, cor_classes = [:inviscid]); ωs = fc.σ / fc.scales.ω0
        for i in eachindex(fc.grid.r)
            P = fc.pieces[fc.grid.piece[i]]; t = fc.grid.types[i]
            A = FC.node_matrix(fc.mat[i], fc.grid.r[i], t, ωs, chs, fc.scales; inertial_terms = true)
            @test A == FC.node_matrix(fc.mat[i], fc.grid.r[i], t, ωs, P.cor && t === :inviscid ? ch : ch0, fc.scales;
                                      inertial_terms = true)
        end
    end

    @testset "chain length per frequency: classes, rungs, probes, estimate, rung state" begin
        # classes: slow at |σ| <= σ_R / 10, fast at |σ| >= 1.2 x 2Ω (both edges inclusive), the inertial band between
        Ω, σR = 1e-4, 1e-5
        se, fe = FC.SLOW_FACTOR * σR, FC.FAST_FACTOR * 2Ω
        @test FC.degree_class(se, Ω, σR) === :slow && FC.degree_class(nextfloat(se), Ω, σR) === :band
        @test FC.degree_class(prevfloat(fe), Ω, σR) === :band && FC.degree_class(fe, Ω, σR) === :fast
        # the edge values themselves: 1e-6 and 2.4e-4 rad/s here (a factor 1 or 2 on either side would move them)
        @test [FC.degree_class(x, Ω, σR) for x in (0.9e-6, 1.1e-6, 2.3e-4, 2.5e-4)] == [:slow, :band, :band, :fast]
        # odd in nothing: the sign of σ and of the spin do not change the class; σ = 0 is slow
        @test FC.degree_class(-1.5e-4, -Ω, σR) === :band && FC.degree_class(0.0, Ω, σR) === :slow
        # slow wins where the edges cross (strong drag, slow spin); without spin, all above the slow edge is fast
        @test FC.degree_class(5e-4, Ω, 1e-2) === :slow && FC.degree_class(1e-5, 0.0, σR) === :fast
        # rungs: 8 below the first, the last above itself, any other length refused
        @test FC.L_LOW == 12 && FC.rung_below(12) == 8 && FC.rung_below(40) == 30
        @test FC.rung_above(12) == 20 && FC.rung_above(60) == 60
        @test_throws ArgumentError FC.rung_below(25)
        @test_throws ArgumentError FC.rung_above(8)

        # probes: largest shares until 90 % of the band share (here two frequencies), plus the highest frequency
        a = [1.0, 2.0, 3.0, 4.0, 5.0]
        @test FC.band_probes(a, reshape([0.6, 0.35, 0.03, 0.01, 0.01], :, 1)) == [1, 2, 5]
        # at most three by share (0.8 < 0.9 after three), the highest added as a fourth
        @test FC.band_probes(a, reshape([0.31, 0.29, 0.2, 0.1, 0.1], :, 1)) == [1, 2, 3, 5]
        # the highest frequency already a share probe: not added twice
        @test FC.band_probes([1.0, 2.0, 3.0], reshape([0.05, 0.05, 0.9], :, 1)) == [3]
        # power on one low frequency, the plain mean (second column) spread evenly: the top probe carries the latter
        w = [0.97 0.25; 0.01 0.25; 0.01 0.25; 0.01 0.25]
        @test FC.band_probes([1.0, 2.0, 3.0, 4.0], w) == [1, 4]
        @test FC.band_probes(Float64[], zeros(0, 5)) == Int[]

        # estimate: a small share with a large change passes 1e-3, a full share with a change of 2e-3 does not
        @test FC.band_estimate([0.5], fill(1e-4, 1, 1), [1e-4]) ≈ 5e-5
        @test FC.band_estimate([2e-3], fill(1.0, 1, 1), [1.0]) > 1e-3
        # share-weighted mean (1.09e-3), not the largest change (1e-2) or the plain mean (5.05e-3)
        e = [1e-2, 1e-4]
        @test FC.band_estimate(e, reshape([0.1, 0.9], :, 1), [1.0]) ≈ 1.09e-3 rtol = 1e-12
        # largest over the sums, each scaled by the band share; a sum without probe share adds nothing
        @test FC.band_estimate(e, [0.1 0.5; 0.9 0.5], [1.0, 0.4]) ≈ 0.4 * 5.05e-3 rtol = 1e-12
        @test FC.band_estimate(e, [0.1 0.0; 0.9 0.0], [1.0, 0.0]) ≈ 1.09e-3 rtol = 1e-12

        # rung state: a 1 / L^2 change climbs from 12 to the first rung within the tolerance (3.5e-3, 1.3e-3, 5.6e-4)
        tol = 1e-3
        st = FC.DegreeState()
        L, est = FC.choose_rung!(st, L -> 0.5 / L^2, tol)
        @test (L, st.L) == (30, 30) && est ≈ 0.5 / 900
        # the next call starts there and stays (5.6e-4 is not quiet)
        @test FC.choose_rung!(st, L -> 0.5 / L^2, tol)[1] == 30 && st.quiet == 0
        # never within the tolerance: the last rung
        @test FC.choose_rung!(FC.DegreeState(), L -> 1.0, tol) == (60, 1.0)
        # quiet: after two calls the rung descends one, and the call after starts there
        st = FC.DegreeState(40, 0, 0, false)
        @test [FC.choose_rung!(st, L -> 1e-5, tol)[1] for _ in 1:3] == [40, 40, 30]
        # a descent that has to climb back (30 is not within the tolerance) is held: the start rung of the next call
        # stays 40 for ten calls before the next try; every call uses 40
        st = FC.DegreeState(40, 0, 0, false)
        bounce(L) = L >= 40 ? 1e-5 : 2e-3
        used = Int[]; start = Int[]
        for _ in 1:15
            push!(used, FC.choose_rung!(st, bounce, tol)[1]); push!(start, st.L)
        end
        @test all(==(40), used)
        @test start == vcat([40, 30], fill(40, 10), [30, 40, 40])
        # failed solves: a failed longer rung ends the climb below it; a failed start falls back to the first rung
        st = FC.DegreeState(30, 0, 0, false)
        @test FC.choose_rung!(st, L -> L >= 40 ? NaN : 2e-3, tol) == (30, 2e-3)
        st = FC.DegreeState(40, 0, 0, false)
        @test FC.choose_rung!(st, L -> L >= 40 ? NaN : 1e-4, tol) == (12, 1e-4)
    end

    @testset "chain length per frequency: inviscid shell with drag and spin" begin
        # Coriolis coupling across degrees on a fluid shell over a rigid core (41 nodes), spin 0.2 Ωd, drag 0.04 Ω
        rel(a, b) = abs(a - b) / abs(b)
        ρ = 5000.0; Ωd = sqrt(4π / 3 * Gc_face() * ρ); Ω = 0.2 * Ωd; γ = 0.04 * Ω
        imk(σ, m, L) = imag(FC.face_solve_column(fluid_shell(σ, γ, 100000); n = 2, cell_rule = :simpson,
                                                 chain = FC.rotating_chain(2, m, L; Ω = Ω)).k)
        @test FC.degree_class(1.25 * 2Ω, Ω, γ) === :fast && FC.degree_class(2Ω, Ω, γ) === :band
        @test FC.degree_class(γ / 30, Ω, γ) === :slow
        for m in (2, 0)
            # fast class: chain length 12 within 1e-6 of 40 (measured 9.3e-8 for m = 2, 1.4e-7 for m = 0 at 1.2 x 2Ω)
            @test rel(imk(1.25 * 2Ω, m, 12), imk(1.25 * 2Ω, m, 40)) < 1e-6
            # band at 2Ω: 12 misses by 2e-3 (measured 2.0e-3, 2.2e-3), 30 is within 1e-5 (9.3e-7, 6.3e-7)
            k40 = imk(2Ω, m, 40)
            @test rel(imk(2Ω, m, 12), k40) > 1e-3 && rel(imk(2Ω, m, 30), k40) < 1e-5
        end
        # slow class: below the drag rate the coupling is set by 2Ω / γ = 50, not by σ: m = 2 at γ / 30 is off by a
        # fifth at 12 (measured 0.20), why the slow class takes its length from the sums as the band does
        @test rel(imk(γ / 30, 2, 12), imk(γ / 30, 2, 40)) > 0.05
    end

    # Columns that resolve the core (core_face): azd_lid, an Aragog mantle under a cold lid over a Zalmoxis liquid-iron
    # core down to the seed; prem_solid and prem_molten, PREM with a solid inner core (5e14 Pa s) and a liquid outer
    # core under a solid or a molten mantle. Drag 1e-5 s^-1, also in the core.

    @testset "resolved core: classes of the liquid core for each buried_class" begin
        for name in ("azd_lid", "prem_solid")
            d = core_data(name)
            ri, rc = core_top(d, "inner_core"), core_top(d, "outer_core")
            for bc in (:off, :fluid, :inviscid)
                fs = core_face(d, 1e-5; buried_class = bc)
                liq = filter(P -> ri < 0.5 * (P.lo + P.hi) < rc, fs.pieces)
                above = filter(P -> P.lo >= rc, fs.pieces); below = filter(P -> P.hi <= ri, fs.pieces)
                @test length(liq) + length(above) + length(below) == length(fs.pieces)
                @test length(below) == (name == "prem_solid" ? 1 : 0) && !isempty(above)
                # mantle, lid and inner core: solids of their undrained modulus, not dragged
                @test all(P -> P.cls === :solid && P.undrained && !P.dragged && !P.buried, vcat(above, below))
                if bc === :off
                    # no buried class: porosity 1 reaches the threshold, so a mush, not dragged, pores open to the
                    # mantle
                    @test all(P -> P.cls === :mush && !P.dragged && !P.buried, liq)
                    @test FC.link_pores(liq[end], above[1], :open) === :open
                else
                    # one dragged fluid piece of that class from the ICB (or the seed) to the CMB, pores closed at both
                    @test length(liq) == 1 && liq[1].cls === bc && liq[1].dragged && liq[1].buried
                    @test isapprox(liq[1].lo, ri; rtol = 1e-9) && isapprox(liq[1].hi, rc; rtol = 1e-9)
                    @test FC.link_pores(liq[1], above[1], :open) === :closed
                    @test isempty(below) || FC.link_pores(below[end], liq[1], :open) === :closed
                    @test count(==(bc), fs.grid.types) > 10
                end
            end
        end
        # molten mantle: the outer core joins the magma ocean, one surface-connected fluid of fluid_class, dragged down
        # to the inner core; buried_class changes nothing
        d = core_data("prem_molten"); ri = core_top(d, "inner_core")
        key(fs) = [(P.lo, P.hi, P.cls, P.dragged, P.buried) for P in fs.pieces]
        f0 = core_face(d, 1e-5; buried_class = :off)
        @test all(bc -> key(core_face(d, 1e-5; buried_class = bc)) == key(f0), (:fluid, :inviscid))
        @test all(P -> P.hi <= ri ? (P.cls === :solid && !P.dragged) : (P.cls === :inviscid && P.dragged), f0.pieces)
        @test !any(P -> P.buried, f0.pieces) && isapprox(f0.info.r_fluid, ri; rtol = 1e-9)
        @test count(P -> P.cls === :fluid, core_face(d, 1e-5; fluid_class = :fluid).pieces) == length(f0.pieces) - 1
    end

    @testset "resolved core: static Love number against Clairaut-Radau" begin
        # Saito's static system (equilibrium_k) on the layers as constant steps, against Clairaut's equation in Radau's
        # form on the same steps (radau_layers, 64 RK4 steps per layer: converged to 1e-13) and against a scipy LSODA
        # integration of it at rtol 1e-12 (pinned k2, k3, and k2 on a uniform core of the core's mass). Measured: Saito
        # with 4 steps per knot 1.6e-10 and 2.1e-10 from Radau, the two Radau integrations 5e-12 apart
        ref = (azd_lid = (0.898042206695, 0.455902044512, 0.903872733),
               prem_molten = (0.934295603726, 0.466566302737, 0.941922759))
        for (name, (k2r, k3r, kur)) in pairs(ref)
            d = core_data(String(name)); ρs = Float64(d["core_density"])
            pl = core_face(d, 1e-6; profile = :layers).material.p
            k2, k3 = radau_layers(d, 2), radau_layers(d, 3)
            @test abs(k2 - k2r) < 1e-10 && abs(k3 - k3r) < 1e-10
            @test abs(FC.equilibrium_k(pl, ρs, 2) - k2) < 1e-9 && abs(FC.equilibrium_k(pl, ρs, 3) - k3) < 1e-9
            @test abs(FC.equilibrium_k(pl, ρs, 2; sub = 16) - k2) < 2e-12
            # the limited profile of the column (its default) moves k by measured -4.9e-5 and -7.0e-5
            @test abs(FC.equilibrium_k(core_face(d, 1e-6).material.p, ρs, 2) - k2) < 1e-4
            # discrimination: the column that starts at the CMB on a uniform core of the same mass is 5.8e-3 and
            # 7.6e-3 higher, far outside every tolerance above
            ku = radau_layers(d, 2; ncore = core_layers(d))
            @test abs(ku - kur) < 1e-8 && ku - k2 > 5e-3
        end
    end

    @testset "grid goal at the lowest forcing frequency: molten column at 1e-14 rad/s" begin
        # the boundary layers thin as σ falls: a grid adapted to 1e-3 at 1e-12 rad/s misses that at 1e-14 (measured Im
        # k 2.7e-3, closure 1.1e-2 off against cells cut in three), one adapted at 1e-14 holds (4.3e-5, 2.7e-5)
        d = core_data("prem_molten"); σ = 1e-14
        mk(ω) = core_face(d, ω)
        cut3(g) = sort(vcat(g, [g[i] + (g[i+1] - g[i]) * f for i in 1:length(g)-1 for f in (1 / 3, 2 / 3)]))
        keep = sort(FC.singular_points(mk(σ)))
        err = map((FC.goal_frequencies([σ]), [1e-12])) do band
            r, _ = FC.adapt_nodes(mk, band; tol = 1e-3, passes = 3, keep = keep, cell_rule = :slaved)
            c1, c3 = (FC.face_solve_column(FC.with_nodes(mk(σ), g); n = 2, cell_rule = :slaved) for g in (r, cut3(r)))
            (imk = abs(imag(c1.k) / imag(c3.k) - 1), closure = abs(c1.closure - 1))
        end
        @test err[1].imk < 1e-4 && err[1].closure < 1e-3
        @test err[2].imk > 1e-3 && err[2].closure > 1e-3
    end

    @testset "coarse start: the molten column at 3e-11 rad/s" begin
        # the start radii: every piece end, equal steps of at most (R - rC) / START_CELLS
        d = core_data("prem_molten"); σ = 3e-11
        mk(ω) = core_face(d, ω; dr = (300, 3000))
        fs = mk(σ); x = FC.coarse_start(fs.pieces)
        L = (maximum(P.hi for P in fs.pieces) - minimum(P.lo for P in fs.pieces)) / FC.START_CELLS
        @test issorted(x) && all(P -> P.lo in x && P.hi in x, fs.pieces)
        @test maximum(diff(unique(x))) <= L * (1 + 1e-12) && length(unique(x)) < FC.START_CELLS + 2length(fs.pieces)
        # three passes at tolerance 1e-4 (measured: 480 nodes, Im k 9.2e-6 and closure 9.7e-6 off against cells cut in
        # three); from the 300 m / 3 km grid 2198 nodes, whose mantle cells at |λ| h near 13 are partly slaved
        cut3(g) = sort(vcat(g, [g[i] + (g[i+1] - g[i]) * f for i in 1:length(g)-1 for f in (1 / 3, 2 / 3)]))
        keep = sort(FC.singular_points(fs))
        ad(st) = first(FC.adapt_nodes(mk, [σ]; tol = 1e-4, passes = 3, start = st, keep = keep, cell_rule = :slaved))
        rc = ad(x)
        c1, c3 = (FC.face_solve_column(FC.with_nodes(fs, g); n = 2, cell_rule = :slaved) for g in (rc, cut3(rc)))
        @test abs(imag(c1.k) / imag(c3.k) - 1) < 1e-4 && abs(c1.closure - 1) < 1e-4
        @test length(ad(nothing)) > 3 * length(rc)
    end

    @testset "resolved core: molten column tends to the equilibrium tide" begin
        # PREM with a molten mantle (inviscid magma ocean and outer core, viscous solid inner core): as σ -> 0 the face
        # solve tends to the equilibrium tide of its own profile, about as σ^2 (measured -2.0e-5 and -2.6e-7 at 1e-6
        # and 1e-7 rad/s; the adapted grids keep the knots of the inviscid profile, where Re k errs most)
        d = core_data("prem_molten"); ρs = Float64(d["core_density"])
        ke = FC.equilibrium_k(core_face(d, 1e-6).material.p, ρs, 2)
        cs = map((1e-6, 1e-7)) do σ
            mk(ω) = core_face(d, ω)
            radii, _ = FC.adapt_nodes(mk, (σ,); tol = 1e-4, passes = 3, cell_rule = :slaved)
            FC.face_solve_column(FC.with_nodes(mk(σ), radii); n = 2, cell_rule = :slaved)
        end
        dk = [real(c.k) - ke for c in cs]
        @test abs(dk[2]) < 2e-6 && abs(dk[1]) > 10 * abs(dk[2])
        @test all(c -> c.passive && imag(c.k) < 0 && abs(c.closure - 1) < 1e-5, cs)
        # the dissipation falls with σ below the drag rate (Im k -3.7e-5 and -5.0e-6, measured)
        @test abs(imag(cs[2].k)) < abs(imag(cs[1].k)) / 3
        # against the Clairaut-Radau value of the layers: within the difference of the two profiles (measured 7.0e-5)
        @test abs(real(cs[2].k) - 0.934295603726) < 2e-4
        # discrimination: on a uniform core (Clairaut-Radau 0.941922759) and with the solid mantle (prem_solid,
        # 0.2983 at 1e-7 rad/s) k lies 7.6e-3 and 0.64 away
        csol = FC.face_solve_column(core_face(core_data("prem_solid"), 1e-7); n = 2, cell_rule = :slaved)
        @test 0.941922759 - real(cs[2].k) > 5e-3 && real(cs[2].k) - real(csol.k) > 0.5
    end

    @testset "resolved core: energy closure, passivity, grid convergence" begin
        for name in ("azd_lid", "prem_solid", "prem_molten")
            d = core_data(name); Ω, no = Float64(d["axial"]), Float64(d["omega"])
            ri, rc = core_top(d, "inner_core"), core_top(d, "outer_core")
            # orbital and semidiurnal frequency of the source orbit; cells of 20 to 100 km (174 to 186 nodes) split in
            # 2 and 4
            for σ in (no, 2 * (Ω - no))
                fs = core_face(d, σ)
                cs = [FC.face_solve_column(split_cells(fs, q); n = 2, cell_rule = :slaved) for q in (1, 2, 4)]
                # fourth-order cells: the change of Im k falls 9 to 16 times per halving (measured), to below 3e-5 of
                # Im k from x2 to x4
                e = abs.(diff(imag.(getfield.(cs, :k))))
                @test e[1] > 6 * e[2] && e[2] < 1e-4 * abs(imag(cs[3].k))
                # the heating is the tidal work, the closure error falling at fourth order too (measured at most
                # 9.4e-4 on x1 and 2.9e-6 on x4 in the PREM columns, below 4e-9 on x1 in azd_lid)
                @test abs(cs[1].closure - 1) > 8 * abs(cs[2].closure - 1) && abs(cs[3].closure - 1) < 1e-5
                # passive, and no cell heats negatively (the smallest cell at least 7e-10 of the largest, measured)
                for c in cs
                    E, _ = cell_power(c)
                    @test c.passive && imag(c.k) < 0 && minimum(E) > -1e-8 * maximum(E)
                end
                # channels by class: the liquid core heats only by drag (no shear stress, elastic bulk), the inner core
                # only by shear (viscous, not dragged), the mantle by drag only where molten
                H = cs[2].heating; rm = 0.5 .* (H.r_cells[1:end-1] .+ H.r_cells[2:end])
                oc = ri .< rm .< rc; ic = rm .< ri; ma = rm .> rc
                @test all(iszero, H.shear[oc]) && all(iszero, H.bulk[oc]) && all(iszero, H.darcy[oc])
                @test sum(H.drag[oc]) > 0 && all(iszero, H.drag[ic]) && (count(ic) == 0 || sum(H.shear[ic]) > 0)
                @test name == "prem_molten" ? sum(H.drag[ma]) > 0 : all(iszero, H.drag[ma])
            end
        end
    end

    @testset "seed sphere: its heating is the work flowing into it" begin
        rel(a, b) = abs(a - b) / abs(b)
        # a uniform Maxwell solid (ωτ = 0.2) to 6000 km on a seed of radius r0; the seed dissipates the flux through r0
        function uni(r0; dr = 25000)
            ω = 1e-5; μ = ComplexF64(maxwellf(5e10, 1e15, ω)); K = 1e11; ρ = 4000.0
            return FC.face_spec(ω, [r0, 6.0e6], [ρ], [1e15], [μ], ComplexF64[K], ComplexF64[K], [K], 1.0, zeros(1),
                                zeros(1), 4π / 3 * r0^3 * ρ, ρ, ComplexF64(0.1), ComplexF64(K); σ_R = 1e-5,
                                dr_min = dr, dr_max = dr + 1, porosity_thresh = 1.0, visc_fluid = 1e8,
                                profile = :layers, seed = true)
        end
        fa = uni(1.5e6); fa = FC.with_nodes(fa, sort(unique(vcat(fa.grid.r, 3.0e6))))
        a, b = (FC.face_solve_column(f; n = 2, cell_rule = :slaved) for f in (fa, uni(3.0e6)))
        # the seeds hold 4.6 % and 31 % of the tidal work (measured): without them the closure is that far off
        @test sum(a.heating.seed) > 0.04 * a.P_tide && sum(b.heating.seed) > 0.3 * b.P_tide
        @test abs(a.closure - 1) < 1e-9 && abs(b.closure - 1) < 1e-9          # measured 1.5e-10
        # elastic bulk modulus: all of it shear; the first layer holds it
        @test b.heating.seed[2:4] == zeros(3)
        @test isapprox(sum(FC.layer_heating(b.heating, [3.0e6, 6.0e6])), b.heating.P_total; rtol = 1e-12)
        # the seed of 3000 km is the cells of the other column from 1500 to 3000 km plus its seed (measured 1.1e-11,
        # 6.9e-13 on cells of 12.5 km), and the two columns have one k
        Ha = a.heating; rm = 0.5 .* (Ha.r_cells[1:end-1] .+ Ha.r_cells[2:end])
        E = (Ha.shear .+ Ha.bulk) .* (4π / 3) .* (Ha.r_cells[2:end] .^ 3 .- Ha.r_cells[1:end-1] .^ 3)
        @test rel(sum(E[rm .< 3.0e6]) + sum(Ha.seed), sum(b.heating.seed)) < 1e-9
        @test rel(a.k, b.k) < 1e-9
    end

    @testset "resolved core: against a uniform core and a viscous liquid" begin
        rel(a, b) = abs(a - b) / abs(b)
        for name in ("azd_lid", "prem_solid")
            d = core_data(name); σ = Float64(d["omega"])
            ci = FC.face_solve_column(split_cells(core_face(d, σ), 2); n = 2, cell_rule = :slaved)
            # the viscous fluid class at 1e2 Pa s (liquid iron is near 1e-2; 1e2 keeps the shear layers thick enough
            # for these grids), on a grid adapted to 1e-4: the same response as the inviscid core
            mk(ω) = core_face(d, ω; buried_class = :fluid, visc_core = 1e2, dr = (50_000, 200_000))
            radii, _ = FC.adapt_nodes(mk, (σ,); tol = 1e-4, passes = 3, cell_rule = :slaved)
            fv = FC.with_nodes(mk(σ), radii)
            cv = FC.face_solve_column(fv; n = 2, cell_rule = :slaved)
            @test count(==(:fluid), fv.grid.types) > 10 && abs(cv.closure - 1) < 1e-4 && cv.passive
            @test rel(imag(cv.k), imag(ci.k)) < 2e-3 && rel(cv.k, ci.k) < 1e-3
            # the column that starts at the CMB on a uniform liquid core of the core's mass (the Paper I column): Re k
            # 2.7e-3 and 3.3e-3 higher, Im k 0.47 and 0.089 of the resolved one (that core is lossless), measured
            cu = FC.face_solve_column(split_cells(uniform_core_face(d, σ), 2); n = 2, cell_rule = :slaved)
            @test real(cu.k) - real(ci.k) > 2e-3 && imag(cu.k) / imag(ci.k) < 0.6
        end
    end

    @testset "resolved core: rotating chains" begin
        rel(a, b) = abs(a - b) / abs(b)
        for name in ("azd_lid", "prem_solid", "prem_molten")
            d = core_data(name); Ω, no = Float64(d["axial"]), Float64(d["omega"])
            ch(L; s = 1) = FC.rotating_chain(2, 2, L; Ω = s * Ω)
            # fast class (σ = 3Ω): n_max 6 within 1e-5 of 12 in Im k (measured 4e-10, 1.6e-6 and 9e-9 against 20)
            ff = core_face(d, 3Ω)
            c6, c12, c0 = (FC.face_solve_column(ff; n = 2, cell_rule = :slaved, chain = c)
                           for c in (ch(6), ch(12), nothing))
            @test FC.degree_class(3Ω, Ω, 1e-5) === :fast && rel(imag(c6.k), imag(c12.k)) < 1e-5
            # the rotation matters there (measured 2.1e-2, 6.9e-3, 2.0e-2 in k)
            @test rel(c6.k, c0.k) > 1e-3
            # mirror symmetry k(σ; Ω) = conj k(-σ; -Ω)
            cm = FC.face_solve_column(core_face(d, -3Ω); n = 2, cell_rule = :slaved, chain = ch(6; s = -1))
            @test rel(conj(cm.k), c6.k) < 1e-12
            # every class (slow 5e-7, band at the orbital and semidiurnal frequency, fast) and both signs of the spin
            # at n_max 6: the Coriolis force does no work, so the closure is that of the grid; passive, no negative cell
            for σ in (5e-7, no, 2 * (Ω - no), 3Ω), s in (1, -1)
                c = FC.face_solve_column(split_cells(core_face(d, σ), 2); n = 2, cell_rule = :slaved,
                                         chain = ch(6; s = s))
                E, _ = cell_power(c)
                @test abs(c.closure - 1) < 2e-4 && c.passive && imag(c.k) < 0 && minimum(E) > -1e-6 * maximum(E)
            end
        end
    end
end
