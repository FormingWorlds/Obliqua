# Frequency tables (mirrors test/test_response.jl): the adaptive spectrum of an e = 0.5 orbit (50 modes) with tables
# on and off, for fluid1d-relax and Veitchii. Cold: no table of an earlier call; warm: the previous call's table as the
# prior. Results: the power and the number of distinct frequencies solved (from the log).

function table_case(a, model, tables, temp)
    cfg() = case_config(model; spectrum = :all, top = Dict("tables" => tables, "enforce_ec" => true))
    warm = cfg()
    bench_case(r -> run_logged(a, r), "response", "$model/tables_$(tables)/$temp";
               setup = temp == "warm" ? (() -> warm) : cfg,
               results = r -> merge(Dict{String,Any}("power_W" => r[1][2], "modes" => length(r[1][3])),
                                    solves(r[2])))
end

"""run_tides at e = 0.5 with its Info log kept, for the solve counts of the tables."""
function run_logged(a, cfg)
    io = IOBuffer()
    r = with_logger(SimpleLogger(io, Logging.Info)) do
        run_case(a, cfg; ecc = 0.5)
    end
    return r, String(take!(io))
end

function solves(log)
    m = match(r"(\d+) solves for (\d+) modes \((\d+) distinct", log)
    m === nothing && return Dict{String,Any}()
    return Dict{String,Any}("solves" => parse(Int, m[1]), "distinct" => parse(Int, m[3]))
end

for name in interiors()
    a = interior_args(name)
    for model in ("fluid1d-relax", "veitchii"), tables in (false, true)
        table_case(a, model, tables, "cold")
        tables && table_case(a, model, tables, "warm")
    end
end
