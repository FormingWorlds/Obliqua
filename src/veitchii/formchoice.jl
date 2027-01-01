# Form of the fluid pieces of class `auto` (included in module Veitchii). The inviscid class is the algebraic form of
# the viscous fluid: its tangential rows are the zeroth order of the slow manifold of the shear pair. An auto piece is
# solved in that form and keeps it where the shear stress it drops changes the response by at most `MODEL_SHARE` of
# the grid tolerance (`shear_shares`); elsewhere it is solved as a viscous fluid (`viscous_pieces`). The grid
# adaptation decides per goal frequency (`promote_forms!`), a response starts from the form of the nearest goal and is
# checked (`forced_response`).

"Share of the grid tolerance that the shear stress dropped by the algebraic form of a fluid piece may take."
const MODEL_SHARE = 0.1

# fluid-class material of an auto piece P at r (the shear modulus the algebraic form drops)
fluid_material(fs, r::Real, P) =
    material_at(fs.material, r, ColumnPiece(P.lo, P.hi, :fluid, P.dragged, P.undrained, P.step, P.buried, P.cor))

# magnitude of the tangential resistance ρ (iωσ_R - ω^2) of a material [Pa s^2 m^-2 rad^2]
tangential_resistance(mt::MaterialAt, ω::Real, inertial::Bool) = mt.ρ * (1im * ω * mt.σR - (inertial ? ω^2 : 0.0))

"""
    shear_shares(fs, sol, P_total) -> Dict{Int,Float64}

Estimated change of the response that the shear stress of every auto piece would make, as a share of the total heating
`P_total` of the solution `sol` (`face_solve`) of the spec `fs`, in which the auto pieces are inviscid. |μ| stands in
for Im μ, so it bounds Im k and |k|. Parts:
- interior cells (without the end cells of the piece): the shear b that the fluid's μ gives the inviscid motion
  (midpoint rule), whose part b_g = ω |μ| Σ L |V'|² / 2 from the tangential gradient counts as b_g / (1 + q),
  q = |μ| Σ L |V'|² / (|c_t| Σ L |V|²) = (δ_v / ℓ)², c_t = ρ (iωσ_R - ω²): first order where the viscous layer δ_v
  is thinner than the scale ℓ of the tangential motion, bounded by the drag where it is wider (V and W alike);
- each free end (the surface, a liquid or seeded core, a free-slip face, an inviscid piece that is not auto): the
  drag D of the inviscid end layer times q / (1 + q), q = |μ| κ² / |c_t|, per degree with the decay κ of that degree's
  layer (`end_layer_drag`);
- each tied end, where the viscous form is welded (a solid or inertial core, a viscous or auto fluid piece, a solid
  or mush piece with `slip = :noslip`): the viscous layer that closes the jump of V and W there (decay sqrt(c_t / μ)
  on each fluid side, amplitudes split by the continuity of the shear stress; the whole jump on this side against a
  solid), counted once per link.
"""
function shear_shares(fs, sol, Pt::Real)
    ch = sol.chain; fg = fs.grid; ω = fs.σ; sc = fs.scales; N = length(fg.r)
    auto = filter(k -> fs.pieces[k].cls === :inviscid, fs.info.auto)
    out = Dict{Int,Float64}(k => 0.0 for k in auto)
    (isempty(auto) || !(Pt > 0)) && return out
    ys, ts = sol.ys, sol.ts
    Ls = [l * (l + 1) for l in ch.degrees]; Lt = [l * (l + 1) for l in ch.tdeg]
    nodes(k) = [i for i in 1:N if fg.piece[i] == k]
    # tangential motion (V per spheroidal, W per toroidal degree) at node i, its jump to node j, and Σ L |.|²
    tangs(i) = ([ys[b][2, i] for b in eachindex(Ls)], [ts[t][1, i] for t in eachindex(Lt)])
    jumps(i, j) = ([ys[b][2, i] - ys[b][2, j] for b in eachindex(Ls)],
                   [ts[t][1, i] - ts[t][1, j] for t in eachindex(Lt)])
    tang2(J) = sum(Ls[b] * abs2(J[1][b]) for b in eachindex(Ls)) +
               sum((Lt[t] * abs2(J[2][t]) for t in eachindex(Lt)); init = 0.0)
    ctr(mt) = tangential_resistance(mt, ω, fs.inertial_terms)
    # viscous layer of material mt carrying the share a of the jump J at radius r
    function layer(mt, J, a, r)
        c = ctr(mt)
        (iszero(c) || iszero(mt.μ)) && return 0.0
        κ = sqrt(c / mt.μ); real(κ) < 0 && (κ = -κ)
        return (ω * abs(mt.μ) * abs2(κ) / 2 + 0.5 * mt.ρ * mt.σR * ω^2) * abs2(a) * tang2(J) / (2real(κ)) * r^2
    end
    tiedcore = !seeded(fs) && fs.core != "liquid"
    for k in auto
        P = fs.pieces[k]; idx = nodes(k); n = length(idx)
        n < 2 && continue
        for q in 2:n-2
            i, j = idx[q], idx[q+1]
            ra, rb = fg.r[i], fg.r[j]; h = rb - ra; rm = 0.5 * (ra + rb)
            h > 0 || continue
            mt = fluid_material(fs, rm, P); f = abs(mt.μ) * ω; wgt = (rb^3 - ra^3) / 3
            b = 0.0
            for (bk, l) in enumerate(ch.degrees)
                y = ys[bk]; L = Ls[bk]
                U, V = 0.5 * (y[1, i] + y[1, j]), 0.5 * (y[2, i] + y[2, j])
                e = (y[1, j] - y[1, i]) / h; s = 0.5 * ((y[2, j] - y[2, i]) / h - V / rm + U / rm)
                b += f * shear_integral(e, s, (U - 0.5L * V) / rm, V / rm, L) * wgt
            end
            for (t, l) in enumerate(ch.tdeg)
                W = 0.5 * (ts[t][1, i] + ts[t][1, j]); L = Lt[t]
                s = 0.5 * ((ts[t][1, j] - ts[t][1, i]) / h - W / rm)
                b += f * (2L * abs2(s) + 0.5L * (L - 2) * abs2(W / rm)) * wgt
            end
            # the tangential gradient against the drag: q = (δ_v / ℓ)², ℓ the scale of V and W in this cell
            Ta, Tb = tangs(i), tangs(j)
            T = tang2(((Ta[1] .+ Tb[1]) ./ 2, (Ta[2] .+ Tb[2]) ./ 2))
            Gr = tang2(((Tb[1] .- Ta[1]) ./ h, (Tb[2] .- Ta[2]) ./ h))
            ct = abs(ctr(mt))
            q = ct * T > 0 ? abs(mt.μ) * Gr / (ct * T) : Inf
            bg = min(0.5f * Gr * wgt, b)
            out[k] += isfinite(q) ? b - bg * q / (1 + q) : b - bg
        end
        for (ie, inn, sgn, nb) in ((idx[1], idx[2], -1, k == 1 ? 0 : k - 1),
                                   (idx[n], idx[n-1], 1, k == length(fs.pieces) ? 0 : k + 1))
            r = fg.r[ie]; mt = fluid_material(fs, r, P)
            Pn = nb == 0 ? nothing : fs.pieces[nb]
            io = sgn < 0 ? ie - 1 : ie + 1
            other = 1 <= io <= N && fg.r[io] == r
            fluidnb = Pn !== nothing && (Pn.cls === :fluid || nb in fs.info.auto)
            solidnb = Pn !== nothing && Pn.cls in (:solid, :mush) && fs.slip === :noslip
            if other && fluidnb
                # link to a fluid that would be viscous with this piece: counted once, from the upper piece
                (sgn > 0 && nb in auto) && continue
                mo = fluid_material(fs, r, Pn); J = jumps(ie, io)
                ca, cb = ctr(mt), ctr(mo)
                any(iszero, (ca, cb, mt.μ, mo.μ)) && continue
                κa, κb = map(x -> real(x) < 0 ? -x : x, (sqrt(ca / mt.μ), sqrt(cb / mo.μ)))
                Za, Zb = mt.μ * κa, mo.μ * κb
                da, db = layer(mt, J, Zb / (Za + Zb), r), layer(mo, J, Za / (Za + Zb), r)
                if haskey(out, nb)
                    out[k] += da; out[nb] += db
                else
                    out[k] += da + db
                end
                continue
            end
            # free end: the inviscid end layer
            out[k] += end_layer_drag(fs, ie, sgn, jumps(ie, inn), mt, ch, Ls, Lt)
            # tied end against a solid: the whole jump on this side (the core taken as at rest)
            if nb == 0 && sgn < 0 && tiedcore
                out[k] += layer(mt, tangs(ie), 1.0, r)
            elseif other && solidnb
                out[k] += layer(mt, jumps(ie, io), 1.0, r)
            end
        end
    end
    for k in auto
        out[k] /= Pt
    end
    return out
end

"""
    end_layer_drag(fs, ie, sgn, J, mt, ch, Ls, Lt) -> Float64

Drag [W per |U_T|^2] of the inviscid end layer at the end node `ie` of an auto piece (sgn -1 at its lower end, +1 at
its upper end) that the shear stress of material `mt` would take: per spheroidal degree of `ch`, the jump of V across
the end cell (J[1], weights `Ls` = l(l+1)) on the layer of that degree, whose decay κ is the faster of the two
eigenvalues that decay into the piece of its diagonal block of the inviscid matrix at the node (with the Coriolis
terms of the degree itself and the density slope of the end cell, as the cells of the piece take it),
0.5 ρ σ_R ω² Ls |J|² r² / (2 Re κ), times q / (1 + q), q = |μ| κ² / |c_t|. The jump of W (J[2], weights `Lt`) takes
the slowest of these decays. A chain's highest degree has the fastest layer; its decay
applied to the jump of the forced degree gave a fraction of that degree's drag (0.15 in a mush column at 1e-4 rad/s).
"""
function end_layer_drag(fs, ie::Int, sgn::Int, J, mt::MaterialAt, ch::Chain, Ls::Vector{Int}, Lt::Vector{Int})
    sc = fs.scales; ω = fs.σ; r = fs.grid.r[ie]
    A = inviscid_parts(fs.mat[ie], r, ω / sc.ω0, ch, sc; inertial_terms = fs.inertial_terms).A
    j = sgn < 0 ? ie : ie - 1                                 # the end cell j -> j + 1, inside the piece
    ρp = (fs.mat[j+1].ρ - fs.mat[j].ρ) / sc.ρ0 / ((fs.grid.r[j+1] - fs.grid.r[j]) / sc.R0)
    add_density_slope!(A, ρp, fs.mat[ie], ch, sc)
    ct = abs(tangential_resistance(mt, ω, fs.inertial_terms))
    function layer(κ, e2)
        Dl = 0.5 * mt.ρ * mt.σR * ω^2 * e2 / (2real(κ)) * r^2
        qe = ct > 0 ? abs(mt.μ) * abs2(κ) / ct : Inf
        return isfinite(qe) ? Dl * qe / (1 + qe) : Dl
    end
    D = 0.0; κslow = nothing
    for b in eachindex(Ls)
        o = 4(b - 1)
        λ = eigvals(A[o+1:o+4, o+1:o+4]) ./ sc.R0
        cand = filter(x -> sgn * real(x) > 0, λ)
        isempty(cand) && continue
        κ = cand[argmax(abs.(real.(cand)))] * sgn
        (κslow === nothing || real(κ) < real(κslow)) && (κslow = κ)
        D += layer(κ, Ls[b] * abs2(J[1][b]))
    end
    (isempty(Lt) || κslow === nothing) && return D
    return D + layer(κslow, sum(Lt[t] * abs2(J[2][t]) for t in eachindex(Lt)))
end

"""
    viscous_pieces(fs, sol, P_total, tol) -> Vector{Float64}

Midpoints of the auto pieces of `fs` to solve in the viscous form (`face_spec`'s `viscous`): the fewest pieces, those
of the largest shear shares (`shear_shares`), that bring the sum of the shares of the others to at most
`MODEL_SHARE * tol`.
"""
function viscous_pieces(fs, sol, Pt::Real, tol::Real)
    sh = sort(collect(shear_shares(fs, sol, Pt)); by = last, rev = true)
    rest = sum(last, sh; init = 0.0); out = Float64[]
    for (k, e) in sh
        rest <= MODEL_SHARE * tol && break
        push!(out, 0.5 * (fs.pieces[k].lo + fs.pieces[k].hi)); rest -= e
    end
    return sort(out)
end

"""
    model_share(fs, sol, P_total, viscous) -> Float64

Model error that the form choice leaves in the solution `sol` of `fs`: the sum of the shear shares (`shear_shares`) of
its auto pieces that are inviscid in `fs` and hold no radius of `viscous` (the pieces made viscous since).
"""
function model_share(fs, sol, Pt::Real, viscous)
    sh = shear_shares(fs, sol, Pt)
    return sum((s for (k, s) in sh if !any(x -> fs.pieces[k].lo <= x <= fs.pieces[k].hi, viscous)); init = 0.0)
end

"""
    FORMS

Per output folder: every goal frequency of the latest grid and the midpoints of the auto pieces it solves in the
viscous form (`adapt_nodes`' `forms`, none for a goal that keeps the algebraic form), the start of the form of a
response (`response_form`).
"""
const FORMS = Dict{String,Dict{Float64,Vector{Float64}}}()
const FORMS_LOCK = ReentrantLock()

# viscous pieces of the goal frequency nearest to ω (in log ω) of the latest grid of output folder `key`
function response_form(key::String, ω::Real)
    f = lock(() -> get(FORMS, key, nothing), FORMS_LOCK)
    (f === nothing || isempty(f)) && return Float64[]
    ωs = collect(keys(f))
    return f[ωs[argmin(abs.(log.(ωs) .- log(ω)))]]
end

# promote the auto pieces of the goal specs `fss` whose shear shares in this pass's estimates `ests` (per spec, per
# chain) are above the budget to the viscous form; a promoted piece stays viscous (`forms`, per goal frequency)
function promote_forms!(fss, ωs, ests, nc::Int, forms, make_fs, tol::Real)
    for (j, ω) in enumerate(ωs)
        fs = fss[j]
        isempty(fs.info.auto) && continue
        vis = copy(get(forms, ω, Float64[]))
        for q in 1:nc
            e = ests[(j-1)*nc+q]
            union!(vis, viscous_pieces(e.fs, e.sol, e.P, tol))
        end
        sort!(vis)
        vis == get(forms, ω, Float64[]) && continue
        forms[ω] = vis; fss[j] = make_fs(ω; viscous = vis)
    end
    return fss
end
