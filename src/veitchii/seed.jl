# Seed sphere at the bottom of the column (included in module Veitchii). With `face_spec(...; seed = true)` the first
# layer boundary r0 is the radius of a uniform sphere of the first node's material: the profile continued into the
# centre. Its mass is that of the profile's density at r0, so the enclosed mass, gravity and potential are those of the
# resolved density; its solution per degree is the analytic core of the first node's class (liquid or inertial), so a
# core-resolved profile is integrated from near the centre without an interface at r0. Without the seed the column
# starts on the core of `core` and `core_props`, as before.

"""
    seed_profile(p) -> LayerProfile

The profile `p` with the mass below its first boundary r0 set to that of its own density there,
m0 = 4/3 π r0^3 ρ(r0) (the profile is flat below the first layer centre), and the enclosed mass at the knots from it.
"""
function seed_profile(p::LayerProfile)
    r0 = p.rb[1]
    m0 = 4π / 3 * r0^3 * density_at(p, r0)
    Mk = similar(p.knots); Mk[1] = m0
    for j in 1:length(p.knots)-1
        Mk[j+1] = Mk[j] + shell_mass(p, p.knots[j], p.knots[j+1])
    end
    return LayerProfile(p.rb, p.rc, p.ρ, p.η, p.ϕ, p.k, p.κl, p.ρl, p.step, m0, p.knots, Mk, p.lim, p.F, p.θ)
end

"""
    seed_core(mt, cls) -> (core, ρ, μ, κ)

Core solution and material of the seed under a first node of material `mt` and class `cls`: the liquid core (μ = 0,
the node's bulk modulus) under a fluid or inviscid node or a solid one without shear modulus; otherwise the inertial
solid core with the node's shear and bulk modulus (a mush: its undrained modulus, the pores being sealed at r0).
"""
function seed_core(mt::MaterialAt, cls::Symbol)
    (cls === :fluid || cls === :inviscid || iszero(mt.μ)) && return ("liquid", mt.ρ, 0.0im, mt.Ks)
    K = cls === :mush ? ComplexF64(gassmann(mt.Kd, mt.Ks, mt.Kl, mt.ϕ)) : mt.Ks
    return ("inertial", mt.ρ, mt.μ, K)
end

# whether the column `fs` starts on a seed sphere (face_spec NamedTuples built before the keyword have no field)
seeded(fs) = get(fs, :seed, false) === true

"""
    seed_check(fs, l)

The regular solutions of degree l at the seed radius, of order (r0/R)^(l+2) at most, must stay above the Float64
range; otherwise the seed rows lose their rank.
"""
function seed_check(fs, l::Int)
    r0, R = fs.grid.r[1], fs.grid.r[end]
    check_arg((l + 2) * log10(r0 / R) > -290, "face_spec: seed radius $(r0) m too small for degree $l " *
              "((r0/R)^(l+2) below 1e-290); start the profile further from the centre")
    return nothing
end

# j_{l+1}(x) / j_l(x): continued fraction x / (2l+3 - x^2 / (2l+5 - ...)) for |x| < 1 (the scaled Bessel functions
# underflow there at high degree), else from the scaled Bessel functions
function sbessel_ratio(l::Int, x::Number)
    abs(x) >= 1 && return sbessel_inv_ratio(l, ComplexF64(x))[2]
    f = zero(ComplexF64)
    for j in 30:-1:0
        f = x / (2(l + j) + 3 - x * f)
    end
    return ComplexF64(f)
end

"""
    seed_toroidal_row(fs, l) -> 1 x 2 row on the toroidal state (W, T) of node 1

Toroidal seed of degree l. A liquid seed takes no traction (T = 0, free slip). A solid seed is the regular solution of
the node's toroidal equations (`toroidal_matrix`: inertia and drag) in the uniform sphere, `W = j_l(k r)`, so
`T / W = μ (l - 1 - x j_{l+1}(x) / j_l(x)) / r0` with `x^2 = ρ σ (σ - i σ_R) r0^2 / μ` (static limit `μ (l - 1) / r0`).
"""
function seed_toroidal_row(fs, l::Int)
    fs.core == "liquid" && return ComplexF64[0 1]
    mt = fs.mat[1]; r0 = fs.grid.r[1]; Sd = fs.scales.Sd
    x = sqrt(complex(mt.ρ * fs.σ * (fs.σ - 1im * mt.σR) / mt.μ)) * r0
    c = mt.μ * (l - 1 - x * sbessel_ratio(l, x)) / r0         # T / W [Pa m^-1]
    w = -c * Sd[2] / Sd[4]                                     # T - c W = 0 on the scaled states
    return ComplexF64[w 1]
end
