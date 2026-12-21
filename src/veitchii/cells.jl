# Node matrices, cell equations and interface links of the face-node column (included in module Veitchii).
#
# A cell joins two nodes of one piece, C y_i + D y_{i+1} = 0:
#   trapezoidal       C = I + (h/2) A_i,  D = -I + (h/2) A_{i+1}
#   Hermite-Simpson   C = I + (h/6) A_i + (h/3) A_m + (h^2/12) A_m A_i,
#                     D = -I + (h/6) A_{i+1} + (h/3) A_m - (h^2/12) A_m A_{i+1}   (A_m at the cell midpoint)
# A link joins the two nodes of an interface at one radius: C = I, D = -I with the rows replaced by the conditions of
# `interface_conditions` (`interface_step`).
#
# The state of a mush node is (U, V, Phi, P, X, Y, Psi, W) with the melt flux W = phi R (`common.get_A`), so the porosity
# may vary from node to node without any face; solid and fluid nodes carry six states. The node matrices take only the
# material of one point (`MaterialAt`), so a node of another layout (e.g. a chain of degrees) needs only its own matrix.

"""
    Scales

Non-dimensionalisation of `common.get_scales` (planet radius, mass, G): radius, density, frequency, gravity, modulus
scales and the diagonal state scale `Sd` (standard order, physical = Sd * non-dimensional).
"""
struct Scales
    R0::Float64
    ρ0::Float64
    ω0::Float64
    G0::Float64
    g0::Float64
    μ0::Float64
    Sd::Vector{Float64}
end

function Scales(R::Real, M::Real)
    R0, M0, ω0, ρ0, G0, g0, μ0, S, _ = get_scales(Float64(R), Float64(M), Float64(G); Y = Y8)
    return Scales(R0, ρ0, ω0, G0, g0, μ0, [S[i, i] for i in 1:8])
end

"""
    node_matrix(mt, r, cls, ωs, n, sc; inertial_terms) -> Matrix{ComplexF64}

Non-dimensional motion matrix (slot order) of material `mt` at radius r [m] for a node of class `cls`: 6 x 6 with the
tangential drag of `get_A` (`drag`) for solid and fluid, 8 x 8 in the flux state W for a mush (with the drag on the matrix tangential
motion where σR > 0); a radial drag rate σRr > 0 (`drag = :isotropic`) adds -ρ ω (ω - i σRr) to the radial inertia;
a hydrostatic fluid node (`radial_inertia = false` in `face_spec`) has no radial inertia.
"""
function node_matrix(mt::MaterialAt, r::Real, cls::Symbol, ωs::Real, n::Int, sc::Scales; inertial_terms::Bool)
    cls === :inviscid && return inviscid_parts(mt, r, ωs, Chain(n), sc; inertial_terms = inertial_terms).A
    rs = r / sc.R0; ρs = mt.ρ / sc.ρ0; gs = mt.g / sc.g0; μs = mt.μ / sc.μ0; Ks = mt.Ks / sc.μ0
    σd = mt.σR / sc.ω0; σdr = mt.σRr / sc.ω0
    if cls === :solid || cls === :fluid
        A = get_A(ωs, rs, ρs, gs, μs, Ks, n; G0 = sc.G0, inertial_terms = inertial_terms, Y = Y6, drag = σd)
        iszero(σdr) || (A[Y6[3], Y6[1]] += 1im * ωs * ρs * σdr)          # radial drag on the radial inertia
        # hydrostatic fluid (`radial_inertia = false`): no radial acceleration, as the Laplace tidal equations
        (mt.hydrostatic && inertial_terms) && (A[Y6[3], Y6[1]] += ωs^2 * ρs)
        return A
    end
    A = get_A(ωs, rs, ρs, gs, μs, Ks, mt.ρl / sc.ρ0, mt.Kl / sc.μ0, mt.Kd / sc.μ0, mt.α, mt.ηl / (sc.μ0 / sc.ω0), mt.ϕ,
              mt.k / sc.R0^2, n; G0 = sc.G0, inertial_terms = inertial_terms, Y = Y8)
    iszero(σd) || (A[Y8[4], Y8[2]] += 1im * ωs * ρs * σd)                # tangential drag on the matrix motion
    iszero(σdr) || (A[Y8[3], Y8[1]] += 1im * ωs * ρs * σdr)
    return A   # common.get_A gives the mush matrix in the flux state W = ϕ R already
end

"""
    simpson_cell(Aa, Am, Ab, h) -> (C, D)

Hermite-Simpson (Lobatto IIIA) cell condensed to the two nodes; Am is the matrix at the midpoint. Dense
reference for `simpson_rows` (the solver uses that one).
"""
function simpson_cell(Aa::AbstractMatrix, Am::AbstractMatrix, Ab::AbstractMatrix, h::Real)
    M = size(Aa, 1)
    C = Am * Aa; D = Am * Ab
    c1 = h / 6; c2 = h / 3; c3 = h^2 / 12
    @inbounds for b in 1:M, a in 1:M
        m = c2 * Am[a, b]
        C[a, b] = c1 * Aa[a, b] + m + c3 * C[a, b]
        D[a, b] = c1 * Ab[a, b] + m - c3 * D[a, b]
    end
    @inbounds for a in 1:M
        C[a, a] += 1; D[a, a] -= 1
    end
    return C, D
end

"""
    link_rows(lo, hi; slip, pores) -> (Cu, Du, Cl, Dl)

Interface link between a node of class `lo` and one of class `hi` at the same radius: the conditions of
`interface_conditions` in the flux state (the open-pore condition U- + W- = U+, closed pores W = 0); between two nodes of
the same class (a change of drag only) every component is continuous.
"""
function link_rows(lo::Symbol, hi::Symbol; slip::Symbol, pores::Symbol)
    slo, shi = node_slots(lo), node_slots(hi)
    up, low = lo === hi ? continuity_conditions(lo) : interface_conditions(lo, hi; slip = slip, pores = pores)
    return interface_step(Matrix{ComplexF64}(I, length(slo), length(slo)),
                          -Matrix{ComplexF64}(I, length(shi), length(shi)), up, low, slo, shi)
end

"""
    simpson_rows(Aa, Am, Ab, h, upper, P1, P2) -> (Cu, Du, Cl, Dl)

The Hermite-Simpson cell split into its upper rows (`upper`) and the others, written directly into the four row blocks
(the rows of `simpson_cell`, without the intermediate C and D); P1, P2 are M x M scratch matrices. The row blocks come
from the workspace `work` (`wmat`).
"""
function simpson_rows(Aa::AbstractMatrix, Am::AbstractMatrix, Ab::AbstractMatrix, h::Real,
                      upper::AbstractVector{Int}, P1::AbstractMatrix, P2::AbstractMatrix; work = nothing)
    M = size(Aa, 1)
    mul!(P1, Am, Aa); mul!(P2, Am, Ab)
    c1 = h / 6; c2 = h / 3; c3 = h^2 / 12
    isup = falses(M); isup[upper] .= true
    nu = length(upper)
    Cu = wmat(work, nu, M); Du = wmat(work, nu, M)
    Cl = wmat(work, M - nu, M); Dl = wmat(work, M - nu, M)
    @inbounds for b in 1:M
        iu = 0; il = 0
        for a in 1:M
            # entry (a, b) of C and D of `simpson_cell`, sorted into the upper or lower rows
            m = c2 * Am[a, b]; δ = a == b ? 1 : 0
            c = c1 * Aa[a, b] + m + c3 * P1[a, b] + δ
            d = c1 * Ab[a, b] + m - c3 * P2[a, b] - δ
            if isup[a]
                iu += 1; Cu[iu, b] = c; Du[iu, b] = d
            else
                il += 1; Cl[il, b] = c; Dl[il, b] = d
            end
        end
    end
    return Cu, Du, Cl, Dl
end

# trapezoidal cell rows, as `simpson_rows`
function trapezoid_rows(Aa::AbstractMatrix, Ab::AbstractMatrix, h::Real, upper::AbstractVector{Int}; work = nothing)
    M = size(Aa, 1)
    isup = falses(M); isup[upper] .= true
    nu = length(upper)
    Cu = wmat(work, nu, M); Du = wmat(work, nu, M)
    Cl = wmat(work, M - nu, M); Dl = wmat(work, M - nu, M)
    @inbounds for b in 1:M
        iu = 0; il = 0
        for a in 1:M
            δ = a == b ? 1 : 0
            c = (h / 2) * Aa[a, b] + δ; d = (h / 2) * Ab[a, b] - δ
            if isup[a]
                iu += 1; Cu[iu, b] = c; Du[iu, b] = d
            else
                il += 1; Cl[il, b] = c; Dl[il, b] = d
            end
        end
    end
    return Cu, Du, Cl, Dl
end
