const TIER = :integration

using DelimitedFiles, Obliqua, Test

"""
Heating per layer (W/m³ at unit forcing), tidal and load Love number of the layers `r`, `ρ`, `μ`, `K` (from the core
boundary up) over a core with the density `ρc`, shear modulus `μc` and bulk modulus `Kc`. SI units; the moduli are complex
and hold for the forcing frequency `ω`. The solver is "solid1d", "solid1d-relax" or, for the tide only, "fluid1d-relax".
Without `inertia` the inertia terms are 0.
"""
function tidal_response(solver, ω, n, r, ρ, μ, K; ρc=10977., μc=0im, Kc=1e20, core="liquid", inertia=true, strain=:auto)
    dry, mc = zeros(length(ρ)), 4π/3 * r[1]^3 * ρc
    η, inner = fill(1e20, length(ρ)), (mc, ρc, ComplexF64(μc), complex(Kc))      # only the fluid search of the column reads η
    if solver == "solid1d"
        return Obliqua.run_solid1d(ω, ρ, r, η, μ, K, last(r), inner...; core, inertial_terms=inertia, n, ncalc=2000)
    elseif solver == "solid1d-relax"
        g, _ = Obliqua.solid1d.common.get_g(r, ρ, mc)
        heating, _, _, k... = Obliqua.run_solid1d_relax(ω, ρ, r, g, η, μ, K, last(r), inner...; core,
                                                        inertial_terms=inertia, n, dr_min=100, dr_max=1000)
        return heating, k...
    end
    solver == "fluid1d-relax" || throw(ArgumentError("no solver $solver"))
    # no melt (Biot coefficient, porosity and permeability 0): the liquid modulus 1e9 Pa and viscosity 1 Pa s have no effect
    spec = Obliqua.fluid1d_relax.column_spec(ω, r, ρ, ρ, η, μ, K, K, complex(dry), fill(1e9, length(ρ)), 1., dry, dry,
                                             inner...; dr_min=100, dr_max=1000, core, inertial_terms=inertia)
    column = Obliqua.fluid1d_relax.solve_column(spec; n, solid=strain)
    return Obliqua.fluid1d_relax.cell_average(spec.r_grid, column.heating.shear .+ column.heating.bulk, r), column.k
end

"""Tidal and load Love number, see `tidal_response`."""
love_numbers(args...; kwargs...) = tidal_response(args...; kwargs...)[2:end]

const KIND = Dict("tide" => 1, "load" => 2)              # place in the result of `love_numbers`

"""Complex shear modulus (Pa) of each layer from its rigid value (Pa) and its viscosity (Pa s)."""
modulus(law, ω, shear, η) = Obliqua.complex_modulus([ω], complex.(shear), η; material=law, α=0.3, Δ=0.5, ηK_ratio=0.02)[:, 1]

"""
Rows of the table `name` in `test/data` and the Love number of its last 2 columns. The rows must be exactly `cases`, in
this order, so that a lost, repeated or renamed case fails.
"""
function reference_table(name, cases)
    data = readdlm(joinpath(@__DIR__, "data", name), ',', Any; skipstart=1)
    data = map(x -> x isa AbstractString ? String(x) : x, data)
    @test Tuple.(eachrow(data[:, 1:end-2])) == cases
    return eachrow(data), complex.(Float64.(data[:, end-1]), Float64.(data[:, end]))
end

"""
Write the columns `lead` and the real and imaginary parts of the Love numbers of the reference and of each solver for
`test/solid_plots.py`.
"""
function save_love(name, k; lead=zeros(length(k[1]), 0))
    haskey(ENV, "OBLIQUA_PLOT_DIR") || return
    writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], name), [lead reduce(hcat, [[real.(x) imag.(x)] for x in k])], ',')
end

"""
Test the real and imaginary parts of `k` against `ref` with relative limits. The imaginary part of an elastic planet is
round-off, so it has the absolute limit `atol`.
"""
function test_love(k, ref, tol_re, tol_im; atol=1e-14)
    @test real(k) ≈ real(ref) rtol=tol_re
    @test imag(k) ≈ imag(ref) rtol=tol_im atol=atol
end

@testset "Love numbers of a layered planet against ALMA3" begin
    periods = round.(exp10.(range(-9, 2, 10)); sigdigits=8)                                # [kyr]
    cases = [(law, kind, n, period) for law in ("maxwell", "andrade", "burgers") for kind in ("tide", "load")
             for n in 2:3 for period in periods]
    rows, ref = reference_table("alma3.csv", cases)
    r = [3480e3, 5971e3, 6371e3]
    incompressible = fill(complex(1e20), 2)
    love = [zeros(ComplexF64, 120) for _ in 1:2]
    solved = Dict()                                     # one solve gives the tidal and the load Love number
    for (i, (law, kind, n, period)) in enumerate(rows)
        ω = 2π / (period * 1000 * 365.25 * 86400)
        μ = modulus(law, ω, [1.45e11, 0.60e11], [1e19, 1e20])
        @testset "$law, $kind, n=$n, period $period kyr" begin
            for (k_solver, solver, tol) in zip(love, ("solid1d", "solid1d-relax"), ((1e-6, 1e-5), (1e-3, 5e-3)))
                k = get!(solved, (solver, law, n, period)) do
                    love_numbers(solver, ω, n, r, [4518., 3300.], μ, incompressible; inertia=false)
                end
                k_solver[i] = k[KIND[kind]]
                test_love(k_solver[i], ref[i], tol...)
            end
        end
    end
    save_love("alma3.csv", [ref, love...])
end

# the planet of the LNTools tables: layers from the core boundary up
const LN_R, LN_ρ, LN_μ, LN_K = [3480e3, 5000e3, 5971e3, 6371e3], [5000., 4500., 3300.], [2.0e11, 1.4e11, 0.6e11],
                               complex([4.5e11, 3.0e11, 1.3e11])
# frequency and viscosities of the mantle layers from the core up; the first set is elastic with the Maxwell law
const LN_MANTLES = ((1e-4, 1e30, 1e30, 1e30), (1e-4, 1e17, 1e16, 1e18), (1e-6, 1e18, 1e17, 1e20), (1e-9, 1e21, 1e20, 1e22))

@testset "Love numbers of a compressible planet with inertia against LNTools" begin
    static = [(law, m..., 8e11, "liquid", kind, n) for law in ("maxwell", "andrade") for m in LN_MANTLES
              for n in 2:3 for kind in ("tide", "load")]
    core_frequencies = (8e11 => (2e-4, 5e-4), 1e15 => (1e-5, 5e-5, 1e-4, 2e-4, 5e-4))       # bulk modulus [Pa] => [rad/s]
    moving = [("maxwell", ω, 1e17, 1e16, 1e18, Kc, "inertial-liquid", "tide", n) for (Kc, ωs) in core_frequencies
              for ω in ωs for n in 2:3]
    rows, ref = reference_table("lntools_solid.csv", [static..., moving...])
    function table_love(solver, (law, ω, η1, η2, η3, Kc, core, kind, n); inertia=true)
        μ = modulus(law, ω, LN_μ, [η1, η2, η3])
        return love_numbers(solver, ω, n, LN_R, LN_ρ, μ, LN_K; Kc, core, inertia)[KIND[kind]]
    end
    solvers = ("solid1d" => 1e-6, "solid1d-relax" => 1e-3, "fluid1d-relax" => 1e-3)
    love = [fill(complex(NaN, NaN), 46) for _ in solvers]
    for (i, row) in enumerate(rows)
        law, ω, _, _, _, _, core, kind, n = row
        @testset "case $i: $law, $kind, n=$n, $ω rad/s, $core core, $solver" for (k_solver, (solver, tol)) in zip(love, solvers)
            solver == "fluid1d-relax" && core == "liquid" && continue        # it takes a moving core where it can
            solver == "solid1d" && ω == 1e-5 && (tol = 3e-5)             # LNTools itself is less exact here
            k_solver[i] = table_love(solver, row)
            test_love(k_solver[i], ref[i], tol, tol)
        end
    end
    save_love("lntools_solid.csv", [ref, love...])
    # Without the inertia terms the shooting solver is far outside its limit, so the table tests these terms.
    # The columns are the law, ω, the viscosity of the lowest layer, the kind and n.
    i = findfirst(row -> row[[1, 2, 3, 8, 9]] == ["andrade", 1e-4, 1e17, "tide", 2], rows)
    k = table_love("solid1d", rows[i]; inertia=false)
    @test abs(real(k) / real(ref[i]) - 1) > 1e-3
    @test abs(imag(k) / imag(ref[i]) - 1) > 1e-3
    # A static core in place of the moving one is outside the limit too: case 35 at 5e-4 rad/s.
    @test abs(real(table_love("solid1d", [rows[35][1:6]; "liquid"; rows[35][8:9]])) / real(ref[35]) - 1) > 1e-2
end

@testset "Heating of each layer against LNTools" begin
    # The table has the share of each layer in the tidal work, which follows from Im k (Kamata 2023, equation 177).
    data = readdlm(joinpath(@__DIR__, "data", "lntools_heat.csv"), ',', Any; skipstart=1)
    @test Tuple.(eachrow(data[:, 1:5])) == vec([(law, m...) for m in LN_MANTLES[2:4], law in ("maxwell", "andrade")])
    variants = ("solid1d" => :auto, "solid1d-relax" => :auto, "fluid1d-relax" => :stress, "fluid1d-relax" => :displacement)
    share = [zeros(6, 3) for _ in variants]
    volume = 4π/3 .* diff(LN_R.^3)
    for (i, (law, ω, η1, η2, η3, ref...)) in enumerate(eachrow(data)),
        (x, (solver, strain)) in zip(share, variants)
        @testset "$law, $ω rad/s, $solver, strain $strain" begin
            μ = modulus(String(law), ω, LN_μ, [η1, η2, η3])
            shares(n; solver=solver, strain=strain) = begin
                heating, k = tidal_response(solver, ω, n, LN_R, LN_ρ, μ, LN_K; Kc=8e11, strain)
                work = (2n + 1) * last(LN_R) * ω / (8π * Obliqua.constants.G) * -imag(k)
                heating .* volume ./ work
            end
            x[i, :] = shares(2)
            @test sum(x[i, :]) ≈ 1 rtol=1e-3
            # the table has no values of degree 4: the reference is the work, and for each layer the shooting solver
            degree4 = shares(4)
            @test sum(degree4) ≈ 1 rtol=1e-3
            ref4 = solver == "solid1d" ? degree4 : shares(4; solver="solid1d", strain=:auto)
            @testset "layer $j" for j in 1:3
                @test x[i, j] ≈ ref[j] rtol=1e-2
                @test degree4[j] ≈ ref4[j] rtol=1e-2
            end
        end
    end
    haskey(ENV, "OBLIQUA_PLOT_DIR") &&
        writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], "heating.csv"), [data[:, 6:8] reduce(hcat, share[1:3])], ',')
end

@testset "Uniform incompressible sphere against the closed form" begin
    # Efroimsky (2012), equation 3, and k' = k - h with h = (2n + 1)/3 k: 1 + μ̂ divides the fluid limits.
    R, ρ = 6e6, 5e3
    pressure = 4π/3 * Obliqua.constants.G * ρ^2 * R^2
    cases, ref, love = Vector{Float64}[], ComplexF64[], ComplexF64[]
    @testset "$solver, n=$n, rigidity $x, phase $φ" for solver in ("solid1d", "fluid1d-relax"),
                                                        x in (1e-4, 1e-2, 1., 1e3), n in 2:4, φ in (0., 0.3, 1.2)
        μ̂ = x * cis(φ)
        μ = μ̂ * pressure * n / (2n^2 + 4n + 3)
        k = love_numbers(solver, 1e-4, n, [0.1R, 0.5R, R], [ρ, ρ], [μ, μ], fill(complex(1e22), 2);
                         ρc=ρ, μc=μ, Kc=1e22, core="solid", inertia=false)
        push!(cases, [solver == "solid1d", n, x, φ])
        push!(ref, 3 / (2 * (n - 1)) / (1 + μ̂))
        push!(love, k[1])
        atol = iszero(φ) ? 1e-10 : 0.
        test_love(k[1], last(ref), 2e-6, 2e-6; atol)
        solver == "solid1d" && test_love(k[2], -1 / (1 + μ̂), 2e-6, 2e-6; atol)
    end
    save_love("sphere.csv", [ref, love]; lead=stack(cases; dims=1))
end
