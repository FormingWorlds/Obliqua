# Inertial waves in a rotating magma ocean with Veitchii, for docs/src/tutorials/veitchii_magma.md.
# Run from the repository root; the commands are in the docstring of `main`.

using Obliqua, JSON, Printf

# the helpers of the Earth tutorial: column, tides (one run_tides call) and closure
module Earth
include(joinpath(@__DIR__, "veitchii_earth.jl"))
end

const OUT = joinpath("out", "veitchii_magma")
const CFG = joinpath("res", "config", "veitchii_magma.toml")
const COLUMN = "veitchii_magma.json"
const YR = 365.25 * 24 * 3600

# the inertial band of m = 2: from 1e-5 rad/s up to twice the spin [rad/s]
const BAND = (lo = 1e-5, hi = 1.458e-4)

# runs: number of frequencies, drag rate sigma_R [s^-1], chain length n_max, Coriolis force, grid tolerance
const RUNS = Dict("drag_1e-6" => (N = 321, sigma_R = 1e-6, n_max = 100, coriolis = "full", grid_tol = 1e-3),
                  "drag_1e-5" => (N = 321, sigma_R = 1e-5, n_max = 100, coriolis = "full", grid_tol = 1e-3),
                  "no_rotation" => (N = 321, sigma_R = 1e-6, n_max = 100, coriolis = "none", grid_tol = 1e-3),
                  "check_n40" => (N = 161, sigma_R = 1e-6, n_max = 40, coriolis = "full", grid_tol = 1e-3),
                  "check_n60" => (N = 161, sigma_R = 1e-6, n_max = 60, coriolis = "full", grid_tol = 1e-3),
                  "check_n80" => (N = 161, sigma_R = 1e-6, n_max = 80, coriolis = "full", grid_tol = 1e-3),
                  "check_grid" => (N = 161, sigma_R = 1e-6, n_max = 60, coriolis = "full", grid_tol = 1e-4))


"""
    config(run)

The tutorial configuration for the run `run` of `RUNS`, its output in out/veitchii_magma/runs/<name>.
"""
function config(name)
    p = RUNS[name]
    cfg = Obliqua.open_config(CFG)
    o = cfg["orbit"]["obliqua"]; v = o["veitchii"]
    per(x) = log10(2π / (x * 1e3 * YR))     # period [log10 kyr]
    o["N_sigma"] = p.N; o["p_min"] = per(BAND.hi); o["p_max"] = per(BAND.lo)
    o["fluid"]["sigma_R"] = p.sigma_R
    v["n_max"] = p.n_max; v["coriolis"] = p.coriolis; v["grid_tol"] = p.grid_tol
    cfg["params"]["out"]["path"] = joinpath(OUT, "runs", name)
    return cfg
end


"""
    run(name)

One run_tides call over the band. Writes out/veitchii_magma/<name>.json: frequencies [rad/s], Love number, energy
closure, heating per layer [W] (rows: frequencies), heating of the magma ocean and of the column [W], grid size,
time [s] and peak memory [GB].
"""
function run(name)
    c = Earth.column(COLUMN)
    r = Earth.tides(c, config(name))
    cl, heat = Earth.closure(r, c, 2, 2)
    dv = 4π / 3 .* diff(c.r .^ 3)
    layer = r.prf .* dv'
    ocean = vec(sum(layer[:, c.region .== "magma_ocean"]; dims = 2))
    o = sortperm(r.σ)
    out = Dict("sigma" => r.σ[o], "re_k" => real.(r.k[o]), "im_k" => imag.(r.k[o]), "closure" => cl[o],
               "heating" => [layer[i, :] for i in o], "ocean" => ocean[o], "total" => heat[o], "radius" => c.r,
               "region" => c.region, "spin" => c.axial, "nodes" => r.nodes, "t" => r.t, "maxrss" => r.maxrss,
               "settings" => Dict(pairs(RUNS[name])))
    open(f -> JSON.print(f, out), joinpath(OUT, "$name.json"), "w")
    @printf("%s: %d frequencies, %d nodes, %.0f s, %.2f GB, energy closure within %.1e\n", name, length(r.σ), r.nodes,
            r.t, r.maxrss, maximum(abs.(cl .- 1)))
end


"""
    main(args)

`julia --project examples/veitchii_magma.jl <run>`, from the repository root, with <run> one of `RUNS`: the spectrum
at the drag rate of the configuration (`drag_1e-6`), at ten times that drag (`drag_1e-5`), without rotation
(`no_rotation`), and the checks of chain length (`check_n40`, `check_n60`, `check_n80`) and grid (`check_grid`).
Each writes out/veitchii_magma/<run>.json, read by examples/veitchii_magma_plot.py.
"""
function main(args)
    mkpath(OUT)
    run(only(args))
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
