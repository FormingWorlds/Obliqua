const TIER = :smoke

using Test
using LinearAlgebra
using Obliqua
using Obliqua.constants

# Fast checks of the Veitchii column for the pull-request suite (the rest of the column tests are in the slow tier, in
# test_veitchii.jl, with the same helpers):
#   1. the heating inside cells: fluid cells of fourth order, and layers that cross cells;
#   2. the slaved soft fluid: the four shear and buoyancy states eliminated, against the full rule and on finer grids;
#   3. the form of a fluid piece from its shear share (auto fluid class);
#   4. a zero of N² inside a knot interval, bridged as a turning point.

include(joinpath(@__DIR__, "veitchii_helpers.jl"))

@testset "veitchii core" begin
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
        # a narrow end cell (its layer decays by exp(-0.2) across it, node 50 m above the fluid floor) becomes a full
        # margin and nodes 39 to 117 stay slaved. Im k is 1.5e-6 |k|: node shifts of 1e-9 R move this difference from
        # 5e-7 to 1.4e-5 (measured), the full rule on that grid misses by 1.2e-4
        cm = slaved(FC.with_nodes(fs0, sort(vcat(radii(80), rlo + 50.0))))
        @test cm.sol.slaving.shear_spans == [39:117]
        @test rel(imag(cm.k), imag(c80.k)) < 5e-5 && abs(cm.closure - 1) < 1e-4
        # rotating chain: 80 fluid cells hold |k| to 1.5e-6 against the cells cut in four; on 20, profile knots inside
        # cells, the estimate gives that error (measured 1.00 of it in |k|, 1.13 in Im k; halving without the knots 1.41
        # and 1.35). On 80 cells the Im k error, 2.9e-5, is within 3 times its rounding noise (nodes moved by 1e-9 R).
        chr = FC.rotating_chain(2, 2, 6; Ω = 1e-4)
        quarter(f) = (x = sort(unique(f.grid.r)); d = diff(x);
                      sort(unique(vcat(x, [x[j] + d[j] * q for j in eachindex(d) for q in (0.25, 0.5, 0.75)]))))
        @test rel(slaved(fs; chain = chr).k, slaved(FC.with_nodes(fs0, quarter(fs)); chain = chr).k) < 1e-5
        f20 = cells(20)
        est = FC.face_error_estimate(f20, 2; chain = chr, cell_rule = :slaved, slave_classes = (:mush, :fluid))
        ref = slaved(FC.with_nodes(fs0, quarter(f20)); chain = chr).k
        ek, ei = abs(est.k - ref) / abs(ref), rel(imag(est.k), imag(ref))
        @test 0.8 < abs(est.k - est.k2) / abs(est.k) / ek < 1.25 && 0.8 < rel(imag(est.k), imag(est.k2)) / ei < 1.25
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
end
