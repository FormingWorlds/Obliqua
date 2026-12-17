# run_tides end to end with the configuration of test/test.toml (segments, stacking and output included), on the
# adaptive spectrum of degree 2 at two eccentricities (mirrors test/test_obliqua.jl).

for name in interiors(), e in (0.1, 0.5)
    a = interior_args(name)
    # fresh configuration and output folder for every call (cold), modes from the Hansen spectrum
    cfg() = (c = Obliqua.open_config(joinpath(ROOT, "test", "test.toml")); o = c["orbit"]["obliqua"];
             o["s_min"] = o["s_max"] = "none"; o["m"] = [0, 2]; c["params"]["out"]["path"] = mktempdir();
             isdefined(Obliqua, :CONFIG_KEYS) || legacy_keys!(o); c)
    bench_case(r -> run_case(a, r; ecc = e), "obliqua", "$name/e$e"; setup = cfg, results = tide_results)
end
