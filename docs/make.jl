using Documenter
using DocumenterPages
using DocumenterTools: Themes
using Obliqua

ASSETS_DIR = joinpath(@__DIR__, "src", "assets")

# metadata
footer::String = "Copyright © 2025-Present by the Forming Worlds Lab collaborators. Source code is available under the [MIT](https://opensource.org/license/mit) license. Documentation and assets are available under the [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/) license."

# following https://github.com/JuliaMusic/JuliaMusic_documentation.jl/blob/master/docs/make.jl
# combine style and defs files into single scss files for compilation
for w in ("light", "dark")
    style = read(joinpath(ASSETS_DIR, "style.scss"), String)
    theme = read(joinpath(ASSETS_DIR, "$(w)defs.scss"), String)
    write(joinpath(ASSETS_DIR, "$(w).scss"), style*"\n"*theme)
end

# compile styles into scss files
Themes.compile(joinpath(ASSETS_DIR, "light.scss"),
                joinpath(ASSETS_DIR, "themes/documenter-light.css"))
Themes.compile(joinpath(ASSETS_DIR, "dark.scss"),
                joinpath(ASSETS_DIR, "themes/documenter-dark.css"))

format = Documenter.HTML(
    edit_link = "main",
    collapselevel = 1,
    size_threshold = 300 * 1024,
    size_threshold_warn = 200 * 1024,
    prettyurls = get(ENV, "CI", nothing) == "true",
    assets = [
        "assets/style.css",
        "assets/glyph_tidal.ico",
        "assets/theme-toggle.js",
        "assets/os-tabs.css",
        "assets/os-tabs.js",
    ]
)

# Benchmark results page, from the files of the latest benchmark run (BENCH_RESULTS, BENCH_ABBA; set by the docs
# workflow), else a note that this build has none
include(joinpath(@__DIR__, "..", "bench", "history.jl"))
let res = get(ENV, "BENCH_RESULTS", ""), ab = get(ENV, "BENCH_ABBA", ""), hist = get(ENV, "BENCH_HISTORY", "")
    io = IOBuffer()
    println(io, "# Benchmark results\n")
    # history figure: one point per change of main (bench/history.jl)
    fig = joinpath(ASSETS_DIR, "bench_history.svg")
    n = 0
    if isdir(hist)
        try
            ENV["GKSwstype"] = "100"
            @eval using Plots
            n = Base.invokelatest(plot_history, hist, fig)
        catch err
            @warn "Benchmark history figure not built" exception = err
        end
    end
    if n > 0
        println(io, "## History\n")
        println(io, "![Performance history of main](../assets/bench_history.svg)\n")
        println(io, "One point per change of `main` ($n so far), labelled by its pull request. Top: the time of each ",
                "suite relative to its first entry, the product of the A/B steps against the previous state of ",
                "`main`; each step is measured on one runner, so the curve does not depend on the runner, but its ",
                "noise (a few per cent per step, more for the short cases) adds up along the chain. A suite without ",
                "an A/B step at a change counts as unchanged there. Bottom: the cost of the quick run in calibration ",
                "units, which also moves with the runner.\n")
    end
    println(io, "## Latest change\n")
    println(io, "Results of the quick benchmarks on the latest change of `main` (see [Benchmarking](@ref)). The times ",
            "are those of a shared CI runner: compare cases and versions within a table, not with other machines.\n")
    if isfile(res)
        println(io, run_markdown(JSON.parsefile(res); title = "Quick suites"))
        isdir(ab) && isfile(joinpath(ab, "abba.json")) && println(io, abba_markdown(ab))
    else
        println(io, "This build of the documentation has no benchmark results.")
    end
    write(joinpath(@__DIR__, "src", "how-to-guides", "benchmark_results.md"), String(take!(io)))
end

# Build the docs
makedocs(
    sitename = "Obliqua",
    checkdocs = :none,
    format = format,
    modules = [Obliqua],
    pages = [
        "Home" => "index.md",
        "Get started" => "get_started.md",
        "How-to guides" => [
            "1 - Installation" => "how-to-guides/install.md",
            "2 - Configuration" => "how-to-guides/config_file.md",
            "3 - Usage" => [
                "Overview" => "how-to-guides/usage.md",
                "Running and output" => "how-to-guides/running_output.md",
            ],
            "4 - Stabilise simulations" => "how-to-guides/stabilise_sim.md",
            "5 - Troubleshooting" => "how-to-guides/troubleshooting.md",
            "6 - Testing and profiling" => "how-to-guides/testing.md",
            "7 - Benchmarking" => [
                "Overview" => "how-to-guides/benchmarking.md",
                "Latest results" => "how-to-guides/benchmark_results.md",
            ],
        ],
        "Tutorials" => [
            "1 - 0D Test" => "tutorials/0d_test.md",
            "2 - 1D Test" => "tutorials/1d_test.md",
        ],
        "Reference" => [
            "Overview" => "reference/index.md",
            "0 - Configuring Model" => "reference/configuration-file.md",
            "1 - Forcing Frequency" => "reference/forcing-frequency.md",
            "2 - Rheology" => "reference/rheology.md",
            "3 - Solid-phase" => [
                "Overview" => "reference/solid-phase.md",
                "Solid0d" => "reference/solid/solid0d.md",
                "Solid1d" => "reference/solid/solid1d.md",
                "Solid1d-mush" => "reference/solid/solid1d_mush.md",
                "Solid1d-relax" => "reference/solid/solid1d_relax.md",
                "Solid1d-mush-relax" => "reference/solid/solid1d_mush_relax.md",
                "Solid1d-equil-relax" => "reference/solid/solid1d_equil_relax.md",
                "Fluid1d-relax" => "reference/solid/fluid1d_relax.md",
            ],
            "4 - Mush layer" => "reference/mush-layer.md",
            "5 - Liquid-phase" => "reference/liquid-phase.md",
            "6 - Surface Loading" => "reference/surface-loading.md",
            "7 - Tidal potential" => "reference/tidal-potentials.md",
        ],
        "Explanation" => [
            "Overview" => "explanation/index.md",
            "1 - Technical overview" => "explanation/technical_overview.md",
            "2 - Main loop" => "explanation/main_loop.md",
            "3 - Iterative process" => "explanation/iter_proc.md",
            "4 - Post-processing" => "explanation/post_proc.md",
            "5 - Stabilization techniques" => "explanation/stabilize.md",
            "6 - Frequency tables" => "explanation/frequency_tables.md",
        ],
        "Development" => "development.md",
        "Related codes" => "ecosystem.md",
    ]
)

deploydocs(
    repo = "https://github.com/FormingWorlds/Obliqua.git",
    push_preview=true
)

