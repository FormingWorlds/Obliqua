# Turning points of the buoyancy pair (included in module Veitchii): the zeros of N² inside the knot intervals of the
# inviscid pieces, and the bridges that carry the slaving map across them.
#
# The fast pair (U, D) of a slaved inviscid node decays with λ² ∝ n(n+1) N² / (r² s*). Where N² passes through zero
# inside a knot interval, λ² does too, and the slaving map H0 = -A22 \ A21 is singular there; the solution has an
# Airy layer of width ℓ = |dλ²/dr|^(-1/3) (∝ σ^(1/3)). Its heating is negligible, so the reduced matrix B = A11 + A12 H
# is bridged across w = kappa ℓ: the slaving of two virtual cells just outside the bridge (the anchors) gives B and
# its slope there, B in between is their cubic Hermite (H linear), and a zero with room for one anchor only is
# extrapolated by the quadratic of that anchor cell.

"""
    inviscid_zeros(m, pieces, sc; ns=4000) -> Vector of NamedTuple

Zeros of N² (of Q = ρ' + ρ² g / Re K, ρ' the chord slope of the density over the knot interval) strictly inside the
knot intervals of the inviscid pieces of the column material `m`: radius `r0` [m], interval `lo`, `hi` [m], piece
index `piece` and non-dimensional density slope `slope`. `ns` samples per interval, each sign change refined by
bisection to 1e-7 m. Q does not depend on the frequency: the zeros are kept (`ZEROS`) for the profile, bulk moduli,
pieces and scales they were found for, and a material equal in these gets the same zeros without the scan.
"""
function inviscid_zeros(m::ColumnMaterial, pieces, sc::Scales; ns::Int = 4000)
    key = (ntuple(i -> getfield(m.p, i), fieldcount(LayerProfile)), m.κc, m.κdc, Tuple(pieces),
           (sc.R0, sc.ρ0, sc.g0, sc.μ0), ns)
    z = lock(() -> get(ZEROS, key, nothing), ZEROS_LOCK)
    z === nothing || return copy(z)
    z = scan_zeros(m, pieces, sc, ns)
    lock(ZEROS_LOCK) do
        length(ZEROS) >= ZEROS_KEEP && empty!(ZEROS)
        ZEROS[key] = z
    end
    return copy(z)
end

# zeros of N² of the latest materials (key: the inputs of Q, `inviscid_zeros`), at most ZEROS_KEEP
const ZEROS = Dict{Any,Any}()
const ZEROS_LOCK = ReentrantLock()
const ZEROS_KEEP = 16

# the scan of `inviscid_zeros`
function scan_zeros(m::ColumnMaterial, pieces, sc::Scales, ns::Int)
    out = NamedTuple{(:r0, :lo, :hi, :piece, :slope),Tuple{Float64,Float64,Float64,Int,Float64}}[]
    for (j, P) in enumerate(pieces)
        P.cls === :inviscid || continue
        b = vcat(P.lo, filter(x -> P.lo < x < P.hi, m.p.knots), P.hi)
        for q in 1:length(b)-1
            lo, hi = b[q], b[q+1]
            sl = (values_at(m, hi; below = true).ρ - values_at(m, lo).ρ) / sc.ρ0 / ((hi - lo) / sc.R0)
            Q(r) = (mt = material_at(m, r, P); sl + (mt.ρ / sc.ρ0)^2 * (mt.g / sc.g0) / real(mt.Ks / sc.μ0))
            rs = range(lo, hi, length = ns)
            qs = Q.(rs)
            for k in 1:ns-1
                sign(qs[k]) == sign(qs[k+1]) && continue
                a, c = rs[k], rs[k+1]; fa = qs[k]
                for _ in 1:80
                    x = 0.5 * (a + c); fx = Q(x)
                    sign(fx) == sign(fa) ? (a = x; fa = fx) : (c = x)
                    c - a < 1e-7 && break
                end
                push!(out, (r0 = 0.5 * (a + c), lo = lo, hi = hi, piece = j, slope = sl))
            end
        end
    end
    return out
end
# the zeros of the face specification fs, computed once per specification (its `zeros` cache, which with_grid shares)
function inviscid_zeros(fs)
    haskey(fs, :zeros) || return inviscid_zeros(fs.material, fs.pieces, fs.scales)
    fs.zeros[] === nothing && (fs.zeros[] = inviscid_zeros(fs.material, fs.pieces, fs.scales))
    return fs.zeros[]
end

# cell-variable matrix of an inviscid point of piece P at radius r [m] with the density slope sl, as a slaving point
function inviscid_point(fs, r::Real, P, sl::Real, ch::Chain, ss::SlaveSpec)
    sc = fs.scales; mt = material_at(fs.material, r, P)
    X = node_matrix(mt, r, :inviscid, fs.σ / sc.ω0, ch, sc; inertial_terms = fs.inertial_terms)
    add_density_slope!(X, sl, mt, ch, sc)
    return GPoint(X, ss)
end

# slaved virtual cell [ra, rb] [m] inside a knot interval: maps, reduced matrices and convergence at its three points
function inviscid_vcell(fs, ra::Real, rb::Real, P, sl::Real, ch::Chain, ss::SlaveSpec, opt)
    pts = (inviscid_point(fs, ra, P, sl, ch, ss), inviscid_point(fs, 0.5 * (ra + rb), P, sl, ch, ss),
           inviscid_point(fs, rb, P, sl, ch, ss))
    Hs, Bs, conv = stretch_converge(pts, (pts[1].H0, pts[2].H0, pts[3].H0), (rb - ra) / fs.scales.R0, ss, opt)
    return (r = (ra, 0.5 * (ra + rb), rb), H = copy.(Hs), B = copy.(Bs), conv = conv)
end

# inner width ℓ [m] of the zero z: the widest layer |dμ²/dr|^(-1/3) of the K branches of A22, μ its eigenvalues about
# their mean (squared and paired by modulus): one degree gives its discriminant, tr²/4 - det A22
function zero_width(fs, z, ch::Chain, ss::SlaveSpec)
    R0 = fs.scales.R0; P = fs.pieces[z.piece]; δ = 1e-3
    function mu2(r)
        A = inviscid_point(fs, r, P, z.slope, ch, ss).A22
        e = sort((eigvals(A) .- tr(A) / size(A, 1)) .^ 2, by = abs)
        return e[1:2:end]
    end
    return maximum(abs.((mu2(z.r0 + δ) .- mu2(z.r0 - δ)) ./ (2δ / R0)) .^ (-1 / 3)) * R0
end

"""
    zero_bridges(fs, ch, ss, opt) -> Vector of NamedTuple

Bridges of the zeros of N² (`inviscid_zeros`) at the frequency of `fs`: inner width ℓ (`zero_width`), half width
w = `opt.kappa` ℓ, and anchors from virtual cells [r0 - 2w, r0 - w] and [r0 + w, r0 + 2w]. A zero whose knot interval
has room for one anchor cell only is one-sided (`sided`), one with room for none is left out. The anchor cells iterate
as the cells of a stretch (`stretch_converge`); their change `conv` decides whether the zero is treated.
"""
function zero_bridges(fs, ch::Chain, ss::SlaveSpec, opt)
    out = Any[]
    for z in inviscid_zeros(fs)
        P = fs.pieces[z.piece]
        w = opt.kappa * zero_width(fs, z, ch, ss)
        okl = z.r0 - 2w >= z.lo; okr = z.r0 + 2w <= z.hi
        (okl || okr) || continue
        vcell(a, b) = inviscid_vcell(fs, a, b, P, z.slope, ch, ss, opt)
        vc = okl && okr ? (vcell(z.r0 - 2w, z.r0 - w), vcell(z.r0 + w, z.r0 + 2w)) :
             okl ? (vcell(z.r0 - 2w, z.r0 - w),) : (vcell(z.r0 + w, z.r0 + 2w),)
        # anchors: the inner ends of the two cells, or both ends of the one cell
        an = length(vc) == 2 ? ((vc[1].r[3], vc[1].H[3], vc[1].B[3]), (vc[2].r[1], vc[2].H[1], vc[2].B[1])) :
             ((vc[1].r[1], vc[1].H[1], vc[1].B[1]), (vc[1].r[3], vc[1].H[3], vc[1].B[3]))
        push!(out, (r0 = z.r0, lo = z.lo, hi = z.hi, piece = z.piece, slope = z.slope, w = w, an = an, vc = vc,
                    conv = maximum(v.conv for v in vc), sided = length(vc) == 1))
    end
    return out
end

# map H (linear between the anchors) and reduced matrix B (cubic Hermite between two anchors with the slopes of their
# cells' quadratics; the quadratic of the one cell of a one-sided zero) of the bridge zb at radius r [m]
function bridge_at(zb, r::Real)
    (r1, H1, B1), (r2, H2, B2) = zb.an
    t = (r - r1) / (r2 - r1)
    H = (1 - t) .* H1 .+ t .* H2
    if length(zb.vc) == 2
        L, R = zb.vc; sL = (L.r[3] - L.r[1]) / 2; sR = (R.r[3] - R.r[1]) / 2
        dL = (L.B[1] .- 4 .* L.B[2] .+ 3 .* L.B[3]) ./ (2sL); dR = (-3 .* R.B[1] .+ 4 .* R.B[2] .- R.B[3]) ./ (2sR)
        Δ = r2 - r1
        h00 = 2t^3 - 3t^2 + 1; h10 = t^3 - 2t^2 + t; h01 = -2t^3 + 3t^2; h11 = t^3 - t^2
        return H, h00 .* B1 .+ (h10 * Δ) .* dL .+ h01 .* B2 .+ (h11 * Δ) .* dR
    end
    v = zb.vc[1]; x = v.r
    l1 = (r - x[2]) * (r - x[3]) / ((x[1] - x[2]) * (x[1] - x[3]))
    l2 = (r - x[1]) * (r - x[3]) / ((x[2] - x[1]) * (x[2] - x[3]))
    l3 = (r - x[1]) * (r - x[2]) / ((x[3] - x[1]) * (x[3] - x[2]))
    return H, l1 .* v.B[1] .+ l2 .* v.B[2] .+ l3 .* v.B[3]
end

# map, reduced matrix and convergence at radius r [m] near the treated zero zb: the bridge within w of r0; farther out
# the slaving of a virtual cell of width w next to r on the side away from r0, or towards r0 (outside the bridge)
# where a knot is closer than w
function zero_point(fs, zb, r::Real, ch::Chain, ss::SlaveSpec, opt)
    d = r - zb.r0; s = d >= 0 ? 1 : -1
    if abs(d) > zb.w
        P = fs.pieces[zb.piece]
        room = s > 0 ? zb.hi - r : r - zb.lo
        if room >= zb.w
            v = inviscid_vcell(fs, s > 0 ? r : r - zb.w, s > 0 ? r + zb.w : r, P, zb.slope, ch, ss, opt)
            q = s > 0 ? 1 : 3
            return v.H[q], v.B[q], v.conv
        end
        hv = min(zb.w, abs(d) - zb.w)
        if hv >= zb.w / 4
            v = inviscid_vcell(fs, s > 0 ? r - hv : r, s > 0 ? r : r + hv, P, zb.slope, ch, ss, opt)
            q = s > 0 ? 3 : 1
            return v.H[q], v.B[q], v.conv
        end
    end
    H, B = bridge_at(zb, r)
    return H, B, 0.0
end
