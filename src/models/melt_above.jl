# A melt above a solid: the solid carries the pressure of the melt, and the melt moves over a floor that rises and falls
# with the solid. Love number of the two together and the heat of each.

module melt_above

    include("../constants.jl")
    using .constants

    using LinearAlgebra
    using StaticArrays

    export couple, melt_equations, layer_solution, with_floor

    # Gauss-Legendre points and weights on (0, 1), for the friction integral of one layer
    const QUADRATURE = let n = 16
        E = eigen(SymTridiagonal(zeros(n), [i / sqrt(4i^2 - 1) for i in 1:n-1]))
        collect(zip((E.values .+ 1) ./ 2, E.vectors[1, :] .^ 2))
    end


    """
        with_floor(r, ρ) -> (r, ρ)

    Add a very thin layer with the density at the lower boundary of a melt. A layer has its mean density down to its lower
    boundary, so without the thin layer half a density step is missing where the melt presses on the solid. The slope of
    the density is that between the two lowest layers, or the one above it if it is smaller, as at a step of the
    composition. One layer alone, or a density that does not fall with height, stays as it is.

    # Arguments
    - `r::Vector{Float64}`              : Boundaries of the layers, from bottom to top [m].
    - `ρ::Vector{Float64}`              : Density of the layers [kg m^-3].
    """
    function with_floor(r::Vector{Float64}, ρ::Vector{Float64})
        fall(i) = 2 * (ρ[i] - ρ[i+1]) / (r[i+2] - r[i])         # density lost per metre of height [kg m^-4]
        least_fall = minimum(fall, 1:min(2, length(ρ) - 1); init=Inf)
        0 < least_fall < Inf || return r, ρ
        return [r[1]; r[1] + 1e-6 * (r[2] - r[1]); r[2:end]], [ρ[1] + least_fall * (r[2] - r[1]) / 2; ρ]
    end


    """
        layer_solution(χ, H, β, l) -> (χ, H)

    Solution of dχ/dl = -H, dH/dl = -β χ - H at `l` = ln(r / r_bottom) from its values at the bottom of a layer. `β` is
    n(n+1) ν, with ν as in [`couple`](@ref). χ and H are in units of the potential, β and l have none.
    """
    function layer_solution(χ, H, β, l)
        κ = sqrt(0.25 + β)
        c, s = exp(-l / 2) * cosh(κ * l), exp(-l / 2) * sinh(κ * l) / κ
        return c * χ + s * (χ / 2 - H), c * H - s * (H / 2 + β * χ)
    end


    """
        melt_equations(N, melt, σ, σ_R, n) -> (rows, P, friction)

    Equations of [`couple`](@ref) for the unknowns x = (E, L, χ_a). Each `rows[i]` is a linear form of x: the load on
    the solid and the pressure at the surface of the melt are 0, and the third form is the tide from outside, 2n + 1. `P`
    is the form of the potential at the surface. `friction` holds weights and forms: the friction heat of the melt is
    proportional to the sum of weight times |form|^2, the integral of ρ Im(ν) |χ|^2 dr.
    """
    function melt_equations(N::NTuple{4,ComplexF64}, melt::NamedTuple, σ::Float64, σ_R::Float64, n::Int)
        k, h, k_L, h_L = N
        r, ρ, a = melt.r, melt.ρ, melt.r[1]
        G4, s2, static = 4π * G, σ^2, iszero(σ)
        ν_melt = static ? 1.0 + 0im : σ / (σ - im * σ_R)
        g = (melt.g * a^2 .+ G4 / 3 .* [0; cumsum(ρ .* diff(r .^ 3))]) ./ r .^ 2

        E, L, C = SVector{3,ComplexF64}(1, 0, 0), SVector{3,ComplexF64}(0, 1, 0), SVector{3,ComplexF64}(0, 0, 1)
        load_factor = G4 * a * ρ[1] / ((2n + 1) * g[1])
        P, S = (1 + k) * E + (1 + k_L) * L, h * E + h_L * L
        load = L / load_factor - P + C + S
        outer = E + L + load_factor * S             # potential at a of everything above the solid
        D = n * outer - (n + 1) * (P - outer)       # r dΦ/dr just above a
        χ, H = C, s2 * a / g[1] * S
        friction = Tuple{Float64,SVector{3,ComplexF64}}[]
        for j in eachindex(ρ)
            ν = melt.frozen[j] ? 0.0im : ν_melt
            β, thickness = n * (n + 1) * ν, log(r[j+1] / r[j])
            for (x, w) in QUADRATURE
                l = x * thickness
                weight = w * thickness * r[j] * exp(l) * ρ[j] * imag(ν)
                iszero(weight) || push!(friction, (weight, layer_solution(χ, H, β, l)[1]))
            end
            χ, H = layer_solution(χ, H, β, thickness)
            growing = ((n + 1) * P + D) / (2n + 1) * (r[j+1] / r[j])^n
            decaying = (n * P - D) / (2n + 1) * (r[j] / r[j+1])^(n + 1)
            P, D = growing + decaying, n * growing - (n + 1) * decaying

            # density step at r[j+1]: its relief z follows the pressure, at the top of a frozen part the matter
            top = j == lastindex(ρ)
            matter = !static && melt.frozen[j] && !(top || melt.frozen[j+1])
            z = matter ? H / (s2 * r[j+1]) : (P - χ) / g[j+1]
            D -= G4 * r[j+1] * (ρ[j] - (top ? 0.0 : ρ[j+1])) * z
            if top
                surface = static ? C : H - s2 * r[end] * z
                return (load, surface, D + (n + 1) * P), P, friction
            end
            t = ρ[j] / ρ[j+1]
            if matter
                χ = (1 - t) * (P - g[j+1] * z) + t * χ
            else
                H = t * H + (1 - t) * s2 * r[j+1] * z
            end
        end
    end


    """
        couple(N, melt, σ, σ_R, n; advice="") -> (solid, melt, E, L)

    Tide of a solid of radius a below a melt with its surface at b, for a unit tidal potential of degree `n` and
    frequency `σ` at the radius R of the planet.

    The solid enters with its Love numbers k, h (tide) and k', h' (load). The potential E from outside and the load L of
    the melt act on it, and give the potential P and g_a times the relief S at its surface,

        P = (1 + k) E + (1 + k') L,   S = h E + h' L,   L = 4πG a ρ_1 / ((2n+1) g_a) (P - χ_a - S).

    In a melt layer, with χ = Φ - p/ρ (Φ potential, p pressure), radial displacement ξ and friction on the horizontal
    flow only,

        r dχ/dr = -H,   r dH/dr = -n(n+1) ν χ - H,   H = σ² r ξ,   ν = σ / (σ - i σ_R),

    and Φ is harmonic. A density step follows a surface of constant pressure with the relief z = (Φ - χ) / g; χ and
    ρ (ξ - z) are continuous there. A frozen layer (a mush without a model of its own) has ν = 0, and the upper boundary
    of a frozen part moves with the matter, z = ξ. At zero frequency χ = 0 in all layers.

    Every solid has k' = k - h. The solution uses this rule and not the k' of the solver, whose error in the real part can be
    far larger than the heat of a stiff solid. The heat of the solid is the work of the two forces on it,

        -(a/b) Im[(E + L)* (k E + k' L) - L* S] = -(a/b) [|E + L|² Im k - (|E + L|² - |E|²) Im h - |L|² Im h'],

    the heat of the melt is its friction. Their sum is the tidal work, which is computed on its own and compared to 1e-6.

    The k' of the solver shows the error of its load solution, from which h' comes too. It may change the potential at the
    floor by 1e-3 of the tide and the load on the solid, and the heat by 1e-2 of that of the two parts. Of the work of the
    forces, 1e-6 is round-off: a negative heat of the solid below it counts as 0, a larger one stops the run.

    Derivation: docs/src/reference/surface-loading.md, "Melt above a solid".

    # Arguments
    - `N::NTuple{4,ComplexF64}`         : Love numbers (k, h, k', h') of the solid at its own radius.
    - `melt::NamedTuple`                : `r` boundaries of the layers from a to b [m], `ρ` densities [kg m^-3], `frozen`
                                          layers, `g` gravity at a [m s^-2], `R` planet radius [m].
    - `σ::Float64`                      : Forcing frequency [rad s^-1].
    - `σ_R::Float64`                    : Rayleigh friction rate of the melt, 0 or larger [s^-1].
    - `n::Int`                          : Degree, 2 or higher.

    # Keyword Arguments
    - `advice::String`                  : What to do about wrong Love numbers of the solid, for the error text.

    # Returns
    - `solid`, `melt`                   : Parts of the solid and of the melt in the tidal Love number of the planet. The
                                          imaginary part of each is minus its heat, in units of (2n+1) R σ / (8πG). The
                                          real part belongs to the two together and stands with the melt.
    - `E`, `L`                          : Amplitudes of the tide and of the load on the solid.
    """
    function couple(N::NTuple{4,ComplexF64}, melt::NamedTuple, σ::Float64, σ_R::Float64, n::Int; advice::String="")
        n >= 2 || throw(DomainError(n, "a melt above a solid needs the degree n >= 2"))
        0 <= σ_R < Inf || throw(DomainError(σ_R, "the friction rate of a melt must be finite and not negative"))
        wrong(what) = throw(DomainError(N, "the Love numbers (k, h, k', h') of the solid below the melt $what at $σ rad/s: $advice"))
        all(isfinite, N) || wrong("are not finite")
        abs(σ) < 1e-18 && (σ = 0.0)
        k, h, k_L, h_L = N
        rows, P, friction = melt_equations((k, h, k - h, h_L), melt, σ, σ_R, n)     # k' = k - h, checked below
        largest = maximum.(abs, rows)
        M = Matrix(transpose(reduce(hcat, rows ./ largest)))
        rhs = [0, 0, (2n + 1) / largest[3]]
        # static: with a relaxed solid of the density of the melt E and L are not unique, k is
        x = SVector{3}(iszero(σ) ? pinv(M; rtol=1e-13) * rhs : M \ rhs)
        value(form) = transpose(form) * x
        k_total = value(P) - 1

        a, b = melt.r[1], melt.r[end]
        E, L = x[1], x[2]
        # work of the two forces with k' = k - h: the weights of the numbers are real, so real numbers give no heat
        work = a / b .* (abs2(E + L), abs2(E) - abs2(E + L), -abs2(L)) .* (k, h, h_L)
        heat_solid = -imag(sum(work))
        heat_melt = isempty(friction) ? 0.0 :
                    4π * G * n * (n + 1) / ((2n + 1) * b * σ^2) * sum(w * abs2(value(f)) for (w, f) in friction)

        # what the error of the solver in k' would change: the potential at the floor and the heat of the solid, the heat by
        # the imaginary part alone, because k' = k - h keeps the error of the real part out of it
        k_error = k_L - k + h
        heat_error = a / b * abs(real(conj(E + L) * L) * imag(k_error))
        work_scale = sum(abs, work)
        abs(L * k_error) <= 1e-3 * (abs(E) + abs(L)) &&
            heat_error <= 1e-2 * (abs(heat_solid) + abs(heat_melt)) + 1e-6 * work_scale || wrong("break k' = k - h")
        sign(σ) * heat_solid >= -1e-6 * work_scale || wrong("give energy to the tide")

        round_off = 1e-12 * (a / b * (abs(E) + abs(L))^2 * sum(abs, N) + abs(k_total + 1))
        abs(imag(k_total) + heat_solid + heat_melt) <= 1e-6 * abs(imag(k_total)) + round_off ||
            throw(DomainError(k_total, "the heat of the solid, $heat_solid, and of the melt, $heat_melt, is not the tidal work -Im k " *
                                       "at $σ rad/s: use thinner layers at the bottom of the melt or a lower degree"))
        sign(σ) * heat_solid < 0 && (heat_solid = 0.0)

        # the tide at b is weaker than at R by (b/R)^n
        q = b / melt.R
        return (solid = complex(0.0, -heat_solid) * q^(2n + 1),
                melt = complex(real(k_total), -heat_melt) * q^(2n + 1), E = E * q^n, L = L * q^n)
    end

end
