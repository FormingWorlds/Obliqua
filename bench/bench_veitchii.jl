# Veitchii on the whole column, one mode (2, 2, 1) (mirrors test/test_veitchii.jl). Cold: a new output folder, so the
# grid is adapted from the layers; warm: the folder of the previous call, whose grid is the start (as in PROTEUS).

for name in interiors(), profile in ("limited", "layers")
    a = interior_args(name)
    ve = Dict("profile" => profile)
    bench_case(r -> run_case(a, r), "veitchii", "$name/$profile/cold";
               setup = () -> case_config("veitchii"; veitchii = ve), results = tide_results)
    warm = case_config("veitchii"; veitchii = ve)
    bench_case(r -> run_case(a, r), "veitchii", "$name/$profile/warm"; setup = () -> warm, results = tide_results)
end
