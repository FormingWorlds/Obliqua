# Static response of the column (included in module Veitchii). At σ = 0 a relaxing rheology keeps no shear modulus,
# and a column over a liquid core is a fluid in hydrostatic equilibrium: its Love number is the equilibrium tide of
# the density profile, which the face solve approaches as σ -> 0.

"""
    equilibrium_k(p, ρ_core, n; sub=4, seed=false) -> k_n

Love number of degree n of the fluid column `p` (`LayerProfile`) over a uniform liquid core of density `ρ_core`, in
hydrostatic equilibrium. Saito (1974) static fluid system in (y5, y6), y1 = y5 / g, by RK4 with `sub` steps per knot
interval (the last stage on the knot, taken from below at a step face). Depends on the density profile only: the curl
of the static momentum balance gives ρ' = ρ0' φ' / g at any compressibility. With `seed` (a profile of
`seed_profile`), the seed and the flat profile below the first layer centre are one uniform sphere, and the
integration starts at that centre with its regular solution (steps much longer than a small seed radius lose
accuracy).
"""
function equilibrium_k(p::LayerProfile, ρ_core::Real, n::Int; sub::Int = 4, seed::Bool = false)
    check_arg(n >= 2 && sub >= 1, "equilibrium_k: needs n >= 2 and sub >= 1")
    rC, R = p.rb[1], p.rb[end]
    # start: the uniform liquid core at r_C, or the uniform sphere up to the first knot above a seed; y5 = r^n (scaled
    # by R^-n), y6 from the potential inside the sphere
    j0 = seed ? 2 : 1
    r1 = p.knots[j0]
    ρ1, g1 = seed ? (density_at(p, r1), gravity_at_r(p, r1)) : (ρ_core, G * p.m_core / rC^2)
    s = (r1 / R)^n
    y = (s, s * ((2n + 1) / r1 - 4π * G * ρ1 / g1))
    function f(r, y, below)
        a = 4π * G * density_at(p, r; below = below) / gravity_at_r(p, r)
        return ((a - (n + 1) / r) * y[1] + y[2], 2(n - 1) / r * a * y[1] + ((n - 1) / r - a) * y[2])
    end
    ax(y, h, k) = (y[1] + h * k[1], y[2] + h * k[2])
    kn = p.knots
    for j in j0:length(kn)-1
        a0 = kn[j]; h = (kn[j+1] - a0) / sub
        for i in 1:sub
            r = a0 + (i - 1) * h
            # a0 + sub h can round past the knot onto the layer above a step face
            re = i == sub ? kn[j+1] : r + h
            k1 = f(r, y, false); k2 = f(r + h / 2, ax(y, h / 2, k1), false)
            k3 = f(r + h / 2, ax(y, h / 2, k2), false); k4 = f(re, ax(y, h, k3), i == sub)
            y = (y[1] + h / 6 * (k1[1] + 2k2[1] + 2k3[1] + k4[1]), y[2] + h / 6 * (k1[2] + 2k2[2] + 2k3[2] + k4[2]))
        end
    end
    return (2n + 1) * y[1] / (R * y[2]) - 1
end
