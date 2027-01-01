# Degree-2 tidal response of a rotating Earth-like planet with Veitchii, for docs/src/tutorials/veitchii_earth.md.
# Run from the repository root; the commands are in the docstring of `main`.

using Obliqua, JSON, NCDatasets, Logging, Printf

const OUT = joinpath("out", "veitchii_earth")
const CFG = joinpath("res", "config", "veitchii_earth.toml")
const COLUMN = "veitchii_earth.json"
const YR = 365.25 * 24 * 3600

# forcing of each chain: order m and Coriolis force
const CHAINS = Dict("n2" => (m = [2], coriolis = "none"),
                    "m2" => (m = [2], coriolis = "full"),
                    "m0" => (m = [0], coriolis = "full"))

# forcing frequencies of the spectrum [rad/s]: 1e-16 to 1e-2 rad/s, 24 per decade
const BAND = (lo = -16, hi = -2, per_decade = 24)


# ---- column ---------------------------------------------------------------------------------------------------------

"""
    column(file=COLUMN)

Interior of `res/interior_data/<file>`: orbit, spin and layer profiles.
"""
function column(file = COLUMN)
    d = JSON.parsefile(joinpath("res", "interior_data", file))
    v(k) = Float64.(d[k])
    return (omega = Float64(d["omega"]), axial = Float64(d["axial"]), ecc = Float64(d["ecc"]),
            sma = Float64(d["sma"]), S_mass = Float64(d["S_mass"]), r = v("radius"), ρ = v("density"),
            η = v("visc"), μ = v("shear"), K = v("bulk"), Kd = v("bulkd"), Kl = v("bulk_liq"), ϕ = v("phi"),
            k = v("perm"), region = String.(d["region"]))
end

"""
    variant(c, name)

Column `c` changed to identify a feature of the spectrum: `"stiff_inner_core"` (inner core viscosity 1e24 Pa s, no
relaxation), `"solid_mush"` (the mush layer replaced by the mantle layer below it), `"mush_density"` (only its density
replaced), `"mush_rheology"` (all but its density replaced), `"half_spin"` (half the spin), `"prem"` (the PREM column
of core_prem_solid.json, without the mush), or `c` unchanged.
"""
function variant(c, name)
    η = copy(c.η)
    name == "half_spin" && return merge(c, (axial = c.axial / 2,))
    name == "prem" && return column("core_prem_solid.json")
    if name == "stiff_inner_core"
        η[c.region .== "inner_core"] .= 1e24
        return merge(c, (η = η,))
    elseif name in ("solid_mush", "mush_density", "mush_rheology")
        i = findfirst(==("mush"), c.region); j = i - 1
        sub(x) = (y = copy(x); y[i] = x[j]; y)
        ρ = name == "mush_rheology" ? c.ρ : sub(c.ρ)
        name == "mush_density" && return merge(c, (ρ = ρ,))
        return merge(c, (ρ = ρ, η = sub(c.η), μ = sub(c.μ), K = sub(c.K), Kd = sub(c.Kd), Kl = sub(c.Kl),
                         ϕ = sub(c.ϕ), k = sub(c.k)))
    end
    return c
end


# ---- configuration and one call -------------------------------------------------------------------------------------

"""
    config(out; σ, m, coriolis, n_max, coriolis_off, grid_tol)

The tutorial configuration with output folder `out`, the full spectrum at the frequencies σ [rad/s], order m, Coriolis
force, chain length, regions without the Coriolis force and grid tolerance.
"""
function config(out; σ, m = [2], coriolis = "full", n_max = 20, coriolis_off = String[], grid_tol = nothing)
    cfg = Obliqua.open_config(CFG)
    o = cfg["orbit"]["obliqua"]; v = o["veitchii"]
    # the full spectrum is set by periods [log10 kyr]; run_tides turns them back into these frequencies
    p(x) = log10(2π / (x * 1e3 * YR))
    o["N_sigma"] = length(σ); o["p_min"] = p(maximum(σ)); o["p_max"] = p(minimum(σ))
    o["m"] = m
    v["coriolis"] = coriolis; v["n_max"] = n_max; v["coriolis_off"] = coriolis_off
    grid_tol === nothing || (v["grid_tol"] = grid_tol)
    cfg["params"]["out"]["path"] = out
    return cfg
end

# logger that keeps the messages of a call (warnings are also printed)
struct Keep <: AbstractLogger
    msgs::Vector{Tuple{String,String}}
    lk::ReentrantLock
end
Keep() = Keep(Tuple{String,String}[], ReentrantLock())
Logging.min_enabled_level(::Keep) = Logging.Info
Logging.shouldlog(::Keep, args...) = true
Logging.catch_exceptions(::Keep) = false
function Logging.handle_message(l::Keep, level, msg, args...; kwargs...)
    lock(() -> push!(l.msgs, (string(level), string(msg))), l.lk)
    level >= Logging.Warn && println("  ", level, ": ", first(string(msg), 200))
    return nothing
end

"""
    tides(c, cfg; fresh=true)

run_tides on column `c` with configuration `cfg`, and the results of its netCDF file: Love numbers, heating per
layer and channel, grid size and log. With `fresh` the output folder is emptied first (a new grid); without, the
call starts from the grid of the previous call in that folder.
"""
function tides(c, cfg; fresh = true)
    out = cfg["params"]["out"]["path"]
    fresh && rm(out; force = true, recursive = true); mkpath(out)
    perm, phi = Obliqua.interior.limit_porosity(copy(c.k), copy(c.ϕ), cfg)
    log = Keep()
    t = @elapsed with_logger(log) do
        # the file gives no melt density: the melt of the mush takes the density of the mush itself
        Obliqua.run_tides(c.omega, c.axial, c.ecc, c.sma, c.S_mass, c.ρ, c.ρ, c.r, c.η, zero(c.η), c.μ, c.K, c.Kd,
                          c.Kl, phi, perm, cfg)
    end
    grid = filter(!isnothing, [match(r"Veitchii grid: (\d+) nodes", m[2]) for m in log.msgs])
    r = NCDataset(joinpath(out, "0_obliqua.nc")) do ds
        kk = Array(ds["knms_total"])
        (σ = Array(ds["sigma_range"]), k = complex.(kk[:, 1], kk[:, 2]), prf = Array(ds["P_T_s_prf"]),
         ch = [Array(ds[x])[:, 1, 1, :] for x in ("P_T_s_glb_μ", "P_T_s_glb_κ", "P_T_s_glb_l", "P_T_s_glb_d")])
    end
    return merge(r, (t = t, nodes = isempty(grid) ? 0 : parse(Int, grid[end][1]), log = log.msgs,
                     maxrss = Sys.maxrss() / 2^30))
end

"""
    closure(r, c, n, m)

Energy closure per frequency of a full-spectrum call `r`: the heating integrated over the column over the tidal work
(2n+1) R σ / (8πG) (-Im k) |U|^2, with U the forcing that run_tides applies at every frequency.
"""
function closure(r, c, n, m)
    R = c.r[end]
    X = Obliqua.Hansen.get_hansen(c.ecc, n, m, 1, 1)[2][1]
    U2 = abs2(Obliqua.potential_amplitude(n, m, 1, X, R, c.S_mass, c.sma))
    heat = r.prf * (4π / 3 .* diff(c.r .^ 3))
    work = (2n + 1) * R .* r.σ ./ (8π * Obliqua.G) .* (.-imag.(r.k)) .* U2
    return heat ./ work, heat
end


# ---- spectrum: a sweep over frequency with the peaks refined --------------------------------------------------------

sig(x) = isfinite(x) ? round(x; sigdigits = 7) : x
save(tag, x) = (mkpath(OUT); open(f -> write(f, JSON.json(x; allownan = true)), joinpath(OUT, "$tag.json"), "w"))

"""Indices of the interior local maxima of y over the sorted frequencies σ."""
peaks(y) = [i for i in 2:length(y)-1 if y[i] > y[i-1] && y[i] >= y[i+1]]

"""Log-spaced frequencies from a to b [rad/s], n of them."""
logspace(a, b, n) = exp.(range(log(a), log(b), length = n))

"""
    solve(out, c, σ, chain; fresh=true, kw...)

One run_tides call at the frequencies σ (log-spaced, as the full spectrum sets them): frequencies, Love numbers,
energy closure, heating per layer [W] and per channel, sorted by frequency.
"""
function solve(out, c, σ, chain; fresh = true, kw...)
    ch = CHAINS[chain]
    r = tides(c, config(out; σ = σ, m = ch.m, coriolis = ch.coriolis, kw...); fresh = fresh)
    cl, _ = closure(r, c, 2, ch.m[1])
    dv = 4π / 3 .* diff(c.r .^ 3)
    o = sortperm(r.σ)
    return (σ = r.σ[o], k = r.k[o], closure = cl[o], heating = [r.prf[i, :] .* dv for i in o],
            channels = [[M[i, :] .* dv for i in o] for M in r.ch], nodes = r.nodes, t = r.t,
            warnings = [m[2] for m in r.log if m[1] in ("Warn", "Error")])
end

"""
    spectrum(tag, c; chain, kw...)

Love numbers of chain `chain` at `BAND.per_decade` frequencies per decade over `BAND` (one call), then every local
maximum of -Im k refined: a call of 25 frequencies between its two neighbours, repeated on the neighbours of the new
maximum until its height changes by less than 1e-3, after at least 3 calls (whose spacing, 6e-5 of σ, resolves a peak
of quality factor up to about 1000), at most 6 calls per peak, each in the output folder of that peak, so that its grid
is adapted to the peak. Writes every call to out/<tag>.json.
"""
function spectrum(tag, c; chain = "m2", kw...)
    base = joinpath(OUT, "runs", tag)
    n = round(Int, (BAND.hi - BAND.lo) * BAND.per_decade) + 1
    calls = [solve(joinpath(base, "sweep"), c, logspace(exp10(BAND.lo), exp10(BAND.hi), n), chain; kw...)]
    s0 = calls[1]
    @printf("%s sweep: %d frequencies, %d nodes, %.1f s\n", tag, length(s0.σ), s0.nodes, s0.t)
    for (j, i) in enumerate(peaks(.-imag.(s0.k)))
        a, b, h = s0.σ[i-1], s0.σ[i+1], -imag(s0.k[i])
        for round in 1:6
            z = solve(joinpath(base, "peak$j"), c, logspace(a, b, 25), chain; fresh = round == 1, kw...)
            push!(calls, z)
            y = .-imag.(z.k); l = argmax(y)
            @printf("%s peak %d round %d: σ = %.6e rad/s, -Im k = %.6e, Re k = %.5f, %d nodes\n", tag, j, round,
                    z.σ[l], y[l], real(z.k[l]), z.nodes)
            flush(stdout)
            done = round >= 3 && abs(y[l] / h - 1) < 1e-3
            h = y[l]
            (done || l in (1, length(y))) && break
            a, b = z.σ[l-1], z.σ[l+1]
        end
    end
    cs = [Dict("sigma" => x.σ, "re_k" => sig.(real.(x.k)), "im_k" => sig.(imag.(x.k)), "closure" => sig.(x.closure),
               "heating" => [sig.(h) for h in x.heating], "channels" => [[sig.(h) for h in M] for M in x.channels],
               "nodes" => x.nodes, "t" => x.t, "warnings" => unique(x.warnings)) for x in calls]
    save(tag, Dict("tag" => tag, "chain" => chain, "spin" => c.axial, "omega" => c.omega, "radius" => c.r,
                   "region" => c.region, "settings" => Dict(string(k) => v for (k, v) in kw), "calls" => cs))
    @printf("%s: %d calls, closure within %.1e\n", tag, length(calls),
            maximum(maximum(abs.(x.closure .- 1)) for x in calls))
    return calls
end


# ---- heating profiles at a few frequencies --------------------------------------------------------------------------

"""
    profiles()

Heating per layer [W] of the chains at the frequencies the page discusses: the mantle relaxation peak and the 0S2 peak
of `spectrum_n2_base` (n2), 1e-9 rad/s (n2), the drag rate of the outer core (m0, 1.3e-5 rad/s) and the semidiurnal tide
M2 = 2(Ω - n) (m2), and the equilibrium tide: the Love number at zero frequency, below `STATIC_SIGMA` (1e-18 rad/s), where
Veitchii solves the static equations of a fluid planet. Writes out/profiles.json.
"""
function profiles()
    c = column()
    d = JSON.parsefile(joinpath(OUT, "spectrum_n2_base.json"))
    s = reduce(vcat, [Float64.(x["sigma"]) for x in d["calls"]])
    y = reduce(vcat, [-Float64.(x["im_k"]) for x in d["calls"]])
    low = s .< 1e-9
    cases = [("relax", "n2", s[low][argmax(y[low])]), ("low", "n2", 1e-9), ("core_drag", "m0", 1.3e-5),
             ("M2", "m2", 2 * (c.axial - c.omega)), ("0S2", "n2", s[argmax(y)])]
    rows = Any[]
    for (name, chain, σ) in cases
        x = solve(joinpath(OUT, "runs", "profiles_$name"), c, [σ, σ * (1 + 1e-9)], chain)
        push!(rows, Dict("name" => name, "chain" => chain, "sigma" => x.σ[1], "re_k" => real(x.k[1]),
                         "im_k" => imag(x.k[1]), "closure" => x.closure[1], "heating" => x.heating[1],
                         "channels" => [M[1] for M in x.channels]))
        @printf("%s (%s) at %.6e rad/s: k2 = %.5f %+.4ei, closure - 1 = %.1e\n", name, chain, x.σ[1], real(x.k[1]),
                imag(x.k[1]), x.closure[1] - 1)
    end
    σ0 = Obliqua.constants.STATIC_SIGMA / 2
    k0 = solve(joinpath(OUT, "runs", "profiles_static"), c, [σ0, σ0 * (1 + 1e-9)], "n2").k[1]
    @printf("equilibrium tide: k2 = %.6f\n", real(k0))
    save("profiles", Dict("radius" => c.r, "region" => c.region, "rows" => rows, "equilibrium_k" => real(k0)))
end


# ---- entry point ----------------------------------------------------------------------------------------------------

# variants of the spectrum: column change (`variant`) and regions without the Coriolis force
const VARIANTS = Dict("base" => ("base", String[]),
                      "core_no_coriolis" => ("base", ["buried_fluid"]),
                      "no_coriolis" => ("base", ["surface_fluid", "buried_fluid", "mush", "solid"]),
                      "stiff_inner_core" => ("stiff_inner_core", String[]),
                      "solid_mush" => ("solid_mush", String[]),
                      "mush_density" => ("mush_density", String[]),
                      "mush_rheology" => ("mush_rheology", String[]),
                      "half_spin" => ("half_spin", String[]),
                      "prem" => ("prem", String[]))

"""
    main(args)

`julia --project examples/veitchii_earth.jl spectrum <chain> [variant]` or `... profiles`, from the repository root.
chain: n2 (degree 2 without rotation), m2 (m = 2, the semidiurnal tides), m0 (m = 0, the long-period tides).
variant: a change of the column or of the Coriolis force that identifies a feature of the spectrum (`VARIANTS`);
profiles needs spectrum_n2_base.json. Every run_tides call writes its netCDF file to out/veitchii_earth/runs/<tag>;
the values the figures need go to out/veitchii_earth/<tag>.json (read by examples/veitchii_earth_plot.py).
"""
function main(args)
    part = args[1]
    if part == "spectrum"
        chain = args[2]; var = length(args) > 2 ? args[3] : "base"
        col, off = VARIANTS[var]
        spectrum("spectrum_$(chain)_$(var)", variant(column(), col); chain = chain, coriolis_off = off)
    elseif part == "profiles"
        profiles()
    else
        error("unknown part $part")
    end
end

# run as a script, not when included (test/test_veitchii_earth.jl)
if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
