# The stages of run_tides one by one (src/Obliqua.jl, S1 to S6), on the inputs of the case obliqua/<interior>/e0.1 with
# test/test.toml. Every stage is its own suite (mirrors test/test_config.jl, test_interior.jl, ...) and gets the results of the
# stages before it, so a change of speed points at one part of the code. Stages are internal functions: a version without
# one records an error for it.

for name in interiors()
    a, e = interior_args(name), 0.1
    # as in bench_obliqua.jl: the modes of the Hansen spectrum, a new output folder
    cfg = Obliqua.open_config(joinpath(ROOT, "test", "test.toml"))
    o = cfg["orbit"]["obliqua"]
    o["s_min"] = o["s_max"] = "none"; o["m"] = [0, 2]; cfg["params"]["out"]["path"] = mktempdir()

    # the stages, as run_tides calls them
    config()      = Obliqua.read_config(cfg)
    interior(c)   = (p = Obliqua.interior.prepare_profiles(a.rho, a.radius, a.visc, a.bulk_visc, a.shear, a.bulk, a.bulkd,
                                                           a.bulk_liq, a.phi, a.perm; two_phase = Obliqua.uses_two_phase(c), melt_input(a)...,
                                                           porosity_thresh = c.porosity_thresh);
                     (p, Obliqua.interior.planet_structure(p, c),
                      Obliqua.interior.classify_layers(p.r, c.interfaces; η = p.η, ϕ = p.ϕ, K = p.K)))
    spectrum(c)   = Obliqua.build_spectrum(c, a.omega, a.axial, e)
    rheology(x)   = Obliqua.complex_moduli(x.σ, x.p, x.c, x.N)
    segments(x)   = (s = Obliqua.get_layers(x.p.r, x.labels; min_frac = x.c.min_frac); Obliqua.assign_segments(s[4], s[5], x.c))
    solver(x)     = Obliqua.solve_segments(x.segs, x.is_seg, x.models, (nmk = x.nmk, σ_range = x.σ, X_hansen = x.X, ecc = e),
                                           x.N, x.p, x.b, x.mod, x.c)
    stacking(x, out) = Obliqua.stack_segments!(out, x.segs, x.is_seg, x.nmk, x.σ, x.N)
    clamps(x, k)  = (k = [Obliqua.cap_lovenumber(k[i], x.nmk[i][1]) for i in 1:x.N]; Obliqua.passivity_clamp!(k, x.σ, x.N); k)
    output(x, out, k) = Obliqua.output_spectrum(out, k, x.nmk, x.σ, x.X, x.N, x.segs, x.is_seg, x.p, x.b, x.c, a.S_mass, a.sma)

    # input of every stage: the results of the stages before it
    x = out = k = nothing
    try
        c = config(); p, b, labels = interior(c); nmk, σ, X, N = spectrum(c)
        x = (; c, p, b, labels, nmk, σ, X, N)
        x = (; x..., mod = rheology(x))
        is_seg, segs, models = segments(x)
        x = (; x..., is_seg, segs, models)
        out = solver(x)
        k = stacking(x, deepcopy(out))
    catch err
        @error "bench: the stages do not run on this version" err      # every case below then records its own error
    end

    case = "$name/e$e"
    bench_case(_ -> config(), "config", case; evals = 20, results = c -> Dict("modes_n" => length(c.n)))
    bench_case(_ -> interior(x.c), "interior", case; evals = 20, results = r -> Dict("g_top" => Float64(r[2].g[end])))
    bench_case(_ -> spectrum(x.c), "spectrum", case; results = r -> Dict("modes" => r[4]))
    bench_case(_ -> rheology(x), "rheology", case; results = m -> Dict("im_mu" => Float64(sum(imag, m.μc))))
    bench_case(_ -> segments(x), "segments", case; evals = 100, results = r -> Dict("segments" => length(r[2])))
    bench_case(_ -> solver(x), "solver", case; results = r -> Dict("im_kT" => sum(abs ∘ imag, r.kT)))
    # the stacking scales the heating in place, so it gets a copy
    bench_case(r -> stacking(x, r), "stacking", case; setup = () -> deepcopy(out),
               results = r -> Dict("im_k" => sum(abs ∘ imag, r)))
    bench_case(_ -> clamps(x, k), "clamps", case; evals = 1000, results = r -> Dict("im_k" => sum(abs ∘ imag, r)))
    bench_case(_ -> output(x, out, k), "output", case; results = r -> Dict("power_W" => r[2]))
end
