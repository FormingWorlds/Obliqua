# Hansen coefficients of the degree-2 forcing, orders 0 and 2 (mirrors test/test_hansen.jl): the modes kept by the
# tail tolerance and the weight they miss.

for e in (0.1, 0.5, 0.9), m in (0, 2)
    bench_case(_ -> Obliqua.Hansen.hansen_modes(e, 2, m), "hansen", "e$e/m$m";
               results = r -> Dict{String,Any}("modes" => length(r[1]), "sum_X2" => sum(abs2, r[2])))
end
