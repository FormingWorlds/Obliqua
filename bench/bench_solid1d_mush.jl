# solid1d-mush on the whole interior, one mode (2, 2, 1): one call of the model through run_tides
# (mirrors test/test_solid1d_mush.jl).

for name in solid_interiors()
    a = interior_args(name)
    bench_case(r -> run_case(a, r), "solid1d_mush", "$name"; setup = () -> case_config("solid1d-mush"), results = tide_results)
end
