# fluid1d-relax on the whole column, one mode (2, 2, 1), at two grid spacings (mirrors test/test_fluid1d_relax.jl).

# dr: smallest and largest grid spacing [m]. Quick mode skips the fine grid
for name in interiors(), dr in (QUICK[] ? ((300, 3000),) : ((300, 3000), (30, 300)))
    a = interior_args(name)                     # loaded once, outside the timed call
    bench_case(r -> run_case(a, r), "fluid1d_relax", "$name/dr$(dr[1])-$(dr[2])";
               setup = () -> case_config("fluid1d-relax"; solid = Dict("dr_min" => dr[1], "dr_max" => dr[2])),
               results = tide_results)
end
