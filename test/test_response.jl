const TIER = :unit

using Test
using Obliqua

# Tests of the adaptive frequency sampling (src/response.jl) on analytic responses: accuracy of the predicted Love
# number and heating fractions at every requested frequency, cost, behaviour at a resonance and at a discontinuity,
# preservation of the sign of Im k and of the normalisation of the heating fractions, independence of the result from
# the evaluation order, the tolerance on weighted sums (with its error bound), the guards against artefacts of the
# rational fit, and the prior table.

const RSP = Obliqua.response

# Maxwell-like background plus a damped resonance at σr with width γ: k(σ) = k0 / (1 + i σ τ) + a σr^2 / (σr^2 - σ^2 + i γ σ)
rsp_k(σ; k0 = 1.2, τ = 3e5, a = 0.05, σr = 2e-3, γ = 2e-4) = k0 / (1 + 1im * σ * τ) + a * σr^2 / (σr^2 - σ^2 + 1im * γ * σ)
# heating fractions over 5 layers that move outward with frequency (rows: total and one channel)
function rsp_q(σ)
    w = [exp(-((j - 1 - 4 / (1 + (σ / 1e-4)^-0.5))^2)) for j in 1:5]
    w ./= sum(w)
    return vcat(w', 0.5 .* w')
end
rsp_f(x) = (rsp_k(exp(x)), rsp_q(exp(x)), 1.0)
# Andrade-like background (branch point at σ = 0, so not a rational function) plus the same resonance
and_k(σ; k0 = 1.2, τ = 3e5, α = 0.3, a = 0.05, σr = 2e-3, γ = 2e-4) =
    k0 / (1 + (1im * σ * τ)^α) + a * σr^2 / (σr^2 - σ^2 + 1im * γ * σ)
and_f(x) = (and_k(exp(x)), rsp_q(exp(x)), 1.0)

@testset "response" begin

    @testset "few targets: all solved" begin
        xs = log.([1e-5, 2e-5, 2e-5, 5e-4])                 # with a duplicate
        T = RSP.build_table(rsp_f, xs)
        @test T.n_solves == 3 && T.n_targets == 3
        for x in unique(xs)
            @test RSP.evaluate(T, x)[1] == rsp_k(exp(x))    # exact at sampled frequencies
        end
        T1 = RSP.build_table(rsp_f, [log(1e-4)])
        @test T1.n_solves == 1
    end

    @testset "dense comb: accuracy and cost" begin
        # comb σ = s n_orb as for an eccentric orbit, crossing the resonance at 2e-3 rad/s (width 2e-4)
        xs = log.((1:4000) .* 2e-6)
        calls = Ref(0)
        f(x) = (calls[] += 1; rsp_f(x))
        rtol = 1e-3
        T = RSP.build_table(f, xs; rtol_k = rtol, rtol_h = 1e-2, dx0 = 0.5)
        @test T.n_solves == calls[]                         # no repeated solves
        @test T.n_solves < 400                              # far fewer than the 4000 modes
        @test T.max_err <= 1
        # worst values over all targets, tested once below (a NaN propagates and fails)
        e_re = 0.0; e_im = 0.0; e_q = 0.0
        im_max = -Inf; e_sum = 0.0; q_min = Inf; e_c = 0.0
        for x in xs
            k, q, c = RSP.evaluate(T, x)
            kx = rsp_k(exp(x))
            e_re = max(e_re, abs(real(k) - real(kx)) / abs(kx))
            e_im = max(e_im, abs(imag(k) - imag(kx)) / abs(imag(kx)))
            e_q = max(e_q, sum(abs.(q[1, :] .- rsp_q(exp(x))[1, :])))
            im_max = max(im_max, imag(k))
            e_sum = max(e_sum, abs(sum(q[1, :]) - 1))
            q_min = min(q_min, minimum(q))
            e_c = max(e_c, abs(c - 1))
        end
        @test im_max < 0                                    # passivity kept by the interpolation
        @test e_sum <= 1e-12                                # heating fractions stay normalised
        @test q_min >= 0
        @test e_c == 0
        # the midpoint tests bound the error at the tested points; elsewhere it stays within a few tolerances
        @test e_re < 3 * rtol
        @test e_im < 3 * rtol
        @test e_q < 3e-2
        # the resonance is resolved: its peak value is reproduced
        xr = xs[argmax([abs(imag(rsp_k(exp(x)))) for x in xs])]
        @test abs(imag(RSP.evaluate(T, xr)[1]) / imag(rsp_k(exp(xr))) - 1) < 3 * rtol
        # without the confirmation level the cost drops, with it every accepted interval was tested twice
        @test RSP.build_table(rsp_f, xs; confirm = false).n_solves < T.n_solves
    end

    @testset "discontinuity: direct solves around it" begin
        # a jump of 1 % in k just above σ = 1e-4 (as at a switch of the core model), declared as a break
        g(x) = (rsp_k(exp(x); a = 0.0) * (exp(x) > 1.005e-4 ? 1.01 : 1.0), rsp_q(1e-4), 1.0)
        xs = log.((1:3000) .* 1e-6)
        T = RSP.build_table(g, xs; breaks = [log(1.005e-4)])
        err = maximum(abs(RSP.evaluate(T, x)[1] - g(x)[1]) / abs(g(x)[1]) for x in xs)
        @test err < 3e-3
        # the samples on the two sides of the break are solved, so the jump itself is exact
        @test RSP.evaluate(T, xs[100])[1] == g(xs[100])[1]
        @test RSP.evaluate(T, xs[101])[1] == g(xs[101])[1]
        # undeclared, the jump is still bracketed by refinement (the tests across it fail) and the error stays bounded
        Tu = RSP.build_table(g, xs)
        erru = maximum(abs(RSP.evaluate(Tu, x)[1] - g(x)[1]) / abs(g(x)[1]) for x in xs)
        @test erru < 1.1e-2                                 # at most the size of the jump
        @test Tu.n_failed > 0
        @test Tu.n_solves > T.n_solves                      # declaring the break is cheaper
    end

    @testset "sign changes of Im k and evaluation order" begin
        # Im k changing sign inside the range (not passive): the guards test the sign changes, no failure
        h(x) = (complex(1.0, sin(3x)), rsp_q(1e-4), 1.0)
        xs = collect(range(log(1e-6), log(1e-3); length = 500))
        T = RSP.build_table(h, xs; im_floor = 1e-3)
        @test all(isfinite(RSP.evaluate(T, x)[1]) for x in xs)
        @test maximum(abs(RSP.evaluate(T, x)[1] - h(x)[1]) for x in xs) < 1e-2
        # the table does not depend on the order in which a level is evaluated
        xs2 = log.((1:2000) .* 2e-6)
        Ta = RSP.build_table(rsp_f, xs2)
        Tb = RSP.build_table(rsp_f, xs2; pmap = (f, v) -> reverse(map(f, reverse(v))))
        @test Ta.x == Tb.x && Ta.k == Tb.k
    end

    @testset "test_error: floors, profile factor, Re k" begin
        q0 = [0.5 0.5]; q1 = [0.52 0.48]                    # profile off by 0.04 in L1
        k = complex(1.0, -1e-3); kp = complex(1.0005, -1.01e-3)
        e = RSP.test_error(kp, q0, k, q0; rtol_k = 1e-3, rtol_h = 1e-2, im_floor = 1e-9)
        @test e ≈ 10.0 rtol = 1e-12                          # Im k off by 1 % of itself: 10 tolerances
        # an absolute floor of 1e-2 on k: the Im k error of 1e-5 is measured against 1e-3 x 1e-2 (one tolerance
        # instead of ten); the Re k error of 5e-4 stays at 0.5 since |k| exceeds the floor
        @test RSP.test_error(kp, q0, k, q0; rtol_k = 1e-3, rtol_h = 1e-2, im_floor = 1e-9, floor = 1e-2) ≈ 1.0 rtol = 1e-9
        @test RSP.test_error(kp, q0, k, q0; rtol_k = 1e-3, rtol_h = 1e-2, im_floor = 1e-9, floor = 1e-2,
                             test_re = false) ≈ 1.0 rtol = 1e-9
        # Re k untested: only the Im k error remains
        @test RSP.test_error(complex(2.0, -1e-3), q0, k, q0; rtol_k = 1e-3, rtol_h = 1e-2, im_floor = 1e-9,
                             test_re = false) == 0.0
        @test RSP.test_error(kp, q1, k, q0; rtol_k = 1.0, rtol_h = 1e-2, im_floor = 1e-9) ≈ 4.0 rtol = 1e-12
        @test RSP.test_error(kp, q1, k, q0; rtol_k = 1.0, rtol_h = 1e-2, im_floor = 1e-9, hscale = 8.0) ≈ 0.5 rtol = 1e-12
        # an infinite floor and profile factor (a target outside every sum) never fails
        @test RSP.test_error(kp, q1, k, q0; rtol_k = 1e-3, rtol_h = 1e-2, im_floor = 1e-9, floor = Inf,
                             hscale = Inf) == 0.0
    end

    @testset "a resonance from its flanks (Andrade background)" begin
        xs = log.((1:4000) .* 2e-6)
        rtol = 1e-3
        calls = Ref(0)
        # the Andrade response is not rational: the fit approximates it (measured 1e-13 here, the branch point lies
        # outside the sampled range) instead of reproducing a rational function exactly
        f(x) = (calls[] += 1; and_f(x))
        Tr = RSP.build_table(f, xs; rtol_k = rtol)
        @test Tr.n_solves == calls[]
        @test length(Tr.fits) == 1
        # 90 solves for 4000 targets (a local four-point interpolation in ln σ needed 257 at the same tolerance)
        @test Tr.n_solves < 150
        # a looser tolerance costs fewer solves, a tighter one more
        n_loose = RSP.build_table(and_f, xs; rtol_k = 1e-2).n_solves
        n_tight = RSP.build_table(and_f, xs; rtol_k = 1e-5).n_solves
        @test n_loose <= Tr.n_solves <= n_tight && n_loose < n_tight
        e_re = 0.0; e_im = 0.0; e_q = 0.0; im_max = -Inf
        for x in xs
            k, q, _ = RSP.evaluate(Tr, x)
            kx = and_k(exp(x))
            e_re = max(e_re, abs(real(k) - real(kx)) / abs(kx))
            e_im = max(e_im, abs(imag(k) - imag(kx)) / abs(imag(kx)))
            e_q = max(e_q, sum(abs.(q[1, :] .- rsp_q(exp(x))[1, :])))
            im_max = max(im_max, imag(k))
        end
        @test im_max < 0                                    # passive at every target
        @test e_re < 3 * rtol && e_im < 3 * rtol
        @test e_q < 3e-2                                    # the profile is interpolated linearly
        # exact at the samples
        @test all(RSP.evaluate(Tr, Tr.x[j])[1] == Tr.k[j] for j in eachindex(Tr.x))
        # the resonance peak is reproduced although it need not be sampled
        xr = xs[argmax([abs(imag(and_k(exp(x)))) for x in xs])]
        @test abs(imag(RSP.evaluate(Tr, xr)[1]) / imag(and_k(exp(xr))) - 1) < 3 * rtol
    end

    @testset "few targets and breaks: one fit per segment" begin
        xs = log.([1e-5, 3e-5, 1e-4, 5e-4])
        T = RSP.build_table(rsp_f, xs)
        @test T.n_solves == 4 && length(T.fits) == 1
        @test all(RSP.evaluate(T, x)[1] == rsp_k(exp(x)) for x in xs)
        # a jump of 1 % declared as a break: one fit per side, neither crosses it
        g(x) = (rsp_k(exp(x); a = 0.0) * (exp(x) > 1.005e-4 ? 1.01 : 1.0), rsp_q(1e-4), 1.0)
        xg = log.((1:3000) .* 1e-6)
        Tb = RSP.build_table(g, xg; breaks = [log(1.005e-4)])
        @test length(Tb.fits) == 2
        @test maximum(abs(RSP.evaluate(Tb, x)[1] - g(x)[1]) / abs(g(x)[1]) for x in xg) < 3e-3
        @test RSP.evaluate(Tb, xg[100])[1] == g(xg[100])[1] && RSP.evaluate(Tb, xg[101])[1] == g(xg[101])[1]
        # a segment without samples takes the nearest sample (here: a break outside the targets' range)
        Te = RSP.build_table(rsp_f, xs; breaks = [log(1e-3)])
        @test Te.fits[2] === nothing && RSP.evaluate(Te, log(2e-3))[1] == Te.k[end]
    end

    @testset "sums: floors, tolerance on weighted sums and its bound" begin
        # the floor formula on three targets and two sums: B = C' |Im k| = [2, 0.5], N = 3; target 1 is only in sum 1
        # (2 / 3), target 2 in both (min(2 / 6, 0.5 / 3)), target 3 in neither (no floor needed: Inf)
        Cf = [1.0 0.0; 2.0 1.0; 0.0 0.0]
        B0, fl0 = RSP.sum_floors(Cf, [1.0, 0.5, 3.0], 10.0)
        @test B0 ≈ [2.0, 0.5] rtol = 1e-14
        @test fl0[1] ≈ 2 / 3 rtol = 1e-14
        @test fl0[2] ≈ 1 / 6 rtol = 1e-14
        @test fl0[3] == Inf
        # without the share 1/N the floors would be three times larger: the pins distinguish the two
        @test abs(fl0[1] - 2.0) > 1.0 && abs(fl0[2] - 0.5) > 0.3
        # an estimate above the cap counts as the cap (a spurious peak cannot loosen the floors)
        B1, fl1 = RSP.sum_floors(Cf, [1.0, 0.5, 30.0], 0.6)
        @test B1 ≈ [0.6 + 1.0, 0.5] rtol = 1e-14
        @test fl1[1] ≈ 1.6 / 3 rtol = 1e-14

        # comb as an eccentric orbit: weights that fall off with the harmonic number (Hansen-like), one sum weighted by
        # σ (heating) and one without (torque); the sums are S_j = sum_i c_ij Im k_i. Andrade response, so that the
        # prediction errors are not at rounding level
        n = 4000
        xs = log.((1:n) .* 2e-6)
        Xsq = exp.(-(1:n) ./ 400)
        C = hcat(exp.(xs) .* Xsq, Xsq)
        rtol = 1e-2
        exact = [and_k(exp(x)) for x in xs]
        Sx = vec(sum(C .* imag.(exact), dims = 1))
        B = vec(sum(abs.(C) .* abs.(imag.(exact)), dims = 1))
        Tu = RSP.build_table(and_f, xs; rtol_k = rtol, test_re = false)
        Tw = RSP.build_table(and_f, xs; rtol_k = rtol, test_re = false, sums = C)
        S(T) = vec(sum(C .* [imag(RSP.evaluate(T, x)[1]) for x in xs], dims = 1))
        # every sum within the bound 2 rtol B_j (the terms all have one sign here, so B_j = |S_j|)
        @test all(abs.(S(Tw) .- Sx) .<= 2 * rtol .* B)
        @test all(abs.(S(Tu) .- Sx) .<= 2 * rtol .* B)
        @test maximum(abs.(S(Tw) .- Sx) ./ B) > 0                     # not exact: the bound is exercised
        # targets with a small share are refined less: no more solves than with the per-target tolerance
        @test Tw.n_solves <= Tu.n_solves
        # a sum with zero coefficients everywhere changes nothing
        Tz = RSP.build_table(and_f, xs; rtol_k = rtol, test_re = false, sums = hcat(C, zeros(n)))
        @test Tz.x == Tw.x && Tz.k == Tw.k
        # duplicate targets: their coefficients are added
        Td = RSP.build_table(and_f, vcat(xs, xs); rtol_k = rtol, test_re = false, sums = vcat(C, C) ./ 2)
        @test Td.x == Tw.x
        @test_throws DimensionMismatch RSP.build_table(rsp_f, xs; sums = C[1:10, :])
        @test_throws ArgumentError RSP.build_table(rsp_f, xs; sums = C, heat_col = 3)
        Cn = copy(C); Cn[5, 1] = NaN
        @test_throws ArgumentError RSP.build_table(rsp_f, xs; sums = Cn)
    end

    @testset "guards against artefacts of the rational fit" begin
        # a fit with a pole below the real axis (impossible for a passive response): the unsolved target nearest to it
        # is tested when the pole's term there exceeds a tenth of the allowance, and not when its residue is tiny
        σ = collect(range(5e-4, 2e-3; length = 301)); T = log.(σ)
        p = 1.0e-3 - 2e-5im
        bad(r) = s -> 1.0 - 1e-3im + r / (s - p)
        solved = Dict(i => nothing for i in 1:30:301)
        ids = sort(collect(keys(solved)))
        tolabs = fill(1e-3 * 1e-3, length(T))               # rtol 1e-3 on |Im k| = 1e-3
        fit = Obliqua.rational.aaa(σ[ids], bad(1e-6).(σ[ids]))
        sus = RSP.pole_suspects([fit], T, solved, tolabs)
        inear = argmin([haskey(solved, i) ? Inf : abs(σ[i] - real(p)) for i in eachindex(σ)])
        @test sus == [inear]
        fit_small = Obliqua.rational.aaa(σ[ids], bad(1e-14).(σ[ids]))
        @test isempty(RSP.pole_suspects([fit_small], T, solved, tolabs))
        # the same pole above the axis (a damped resonance) is not suspect
        good = s -> 1.0 - 1e-3im + 1e-6 / (s - conj(p))
        @test isempty(RSP.pole_suspects([Obliqua.rational.aaa(σ[ids], good.(σ[ids]))], T, solved, tolabs))
        # predicted values: Im k of the wrong sign between two passive samples, or |k| far above every sample
        sv = Dict(1 => (complex(1.0, -1e-3),), 5 => (complex(1.0, -2e-3),))
        @test RSP.value_suspects(T, sv, x -> complex(1.0, -1.5e-3), 3.0) == Int[]
        @test RSP.value_suspects(T, sv, x -> (x == T[3] ? complex(1.0, 1e-4) : complex(1.0, -1.5e-3)), 3.0) == [3]
        @test RSP.value_suspects(T, sv, x -> (x == T[2] ? complex(5.0, -1e-3) : complex(1.0, -1.5e-3)), 3.0) == [2]
    end

    @testset "prior: the previous step's table" begin
        # the response a step later: resonance and background moved by a fraction `shift`
        xs = log.((1:4000) .* 2e-6)
        rtol = 1e-2
        T0 = RSP.build_table(and_f, xs; rtol_k = rtol, confirm = false)
        moved(shift) = x -> (and_k(exp(x); σr = 2e-3 * (1 + shift), k0 = 1.2 * (1 + shift / 2)), rsp_q(exp(x)), 1.0)
        err(T, f) = maximum(abs(RSP.evaluate(T, x)[1] - f(x)[1]) / abs(f(x)[1]) for x in xs)
        # a small change (0.2 % of the resonance frequency, a tenth of its width), with heating shares that do not depend on
        # σ: fewer solves than a table without prior (measured 25 against 32), at the same accuracy
        still(f) = x -> (f(x)[1], rsp_q(1e-4), 1.0)
        g1 = still(moved(0.002))
        P0 = RSP.build_table(still(and_f), xs; rtol_k = rtol, confirm = false)
        Gn = RSP.build_table(g1, xs; rtol_k = rtol, confirm = false)
        Gp = RSP.build_table(g1, xs; rtol_k = rtol, confirm = false, prior = P0)
        @test Gp.n_solves < 0.85 * Gn.n_solves
        @test err(Gp, g1) < rtol && err(Gn, g1) < rtol
        # shares that move with σ need samples of their own, so the prior saves less (measured 45 against 47)
        f1 = moved(0.002)
        Tn = RSP.build_table(f1, xs; rtol_k = rtol, confirm = false)
        Tp = RSP.build_table(f1, xs; rtol_k = rtol, confirm = false, prior = T0)
        @test Tp.n_solves <= Tn.n_solves
        @test err(Tp, f1) < rtol && err(Tn, f1) < rtol
        # the starting samples include the targets nearest to the support points of the prior's fit
        seeds = RSP.prior_seeds(T0, 1e-4)
        @test 3 <= length(seeds) < length(T0.x)
        near(x) = xs[argmin(abs.(xs .- x))]
        @test all(near(z) in Tp.x for z in seeds)
        # a large change (5 %, half a width): intervals disagree with the prior and are tested as without it; the
        # table stays accurate and costs at most a few solves more (measured 53 against 47)
        f2 = moved(0.05)
        Tp2 = RSP.build_table(f2, xs; rtol_k = rtol, confirm = false, prior = T0)
        Tn2 = RSP.build_table(f2, xs; rtol_k = rtol, confirm = false)
        @test err(Tp2, f2) < rtol
        @test Tp2.n_solves <= 1.3 * Tn2.n_solves
        # the heating tolerance holds with a prior too: shares that vary with σ, interpolated between the few samples
        # the prior asks for. k alone agrees there, so a test on k only would accept them
        share(x) = (s = 1 / (1 + exp(-2 * (x - log(1e-4)))); [s / 2 1 - s / 2; zeros(4, 2)])
        fq(x) = (and_k(exp(x)), share(x), 1.0)
        errq(T) = maximum(sum(abs, RSP.evaluate(T, x)[2] .- share(x)) for x in xs)
        for rh in (1e-2, 1e-3)
            Tq = RSP.build_table(fq, xs; rtol_k = rtol, rtol_h = rh, confirm = false)
            Tr = RSP.build_table(fq, xs; rtol_k = rtol, rtol_h = rh, confirm = false, prior = Tq)
            @test errq(Tq) < 2rh
            @test errq(Tr) < 2rh
        end
        # a prior with other layers is not compared, and the table is as accurate
        f3(x) = (and_k(exp(x)), hcat(share(x), zeros(5)), 1.0)
        T3 = RSP.build_table(f3, xs; rtol_k = rtol, confirm = false, prior = T0)
        @test maximum(sum(abs, RSP.evaluate(T3, x)[2] .- f3(x)[2]) for x in xs) < 2e-2
        # starting abscissae given directly are solved as well
        Ti = RSP.build_table(and_f, xs; rtol_k = rtol, init = [xs[1234]])
        @test xs[1234] in Ti.x
    end
end
