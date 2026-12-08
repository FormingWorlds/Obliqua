# solid1d-mush-relax on the whole interior, one mode (2, 2, 1): one call of the model through run_tides
# (mirrors test/test_solid1d_mush_relax.jl).

for name in solid_interiors()
    a = interior_args(name)
    bench_case(r -> run_case(a, r), "solid1d_mush_relax", "$name"; setup = () -> case_config("solid1d-mush-relax"), results = tide_results)
end
