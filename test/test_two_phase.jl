const TIER = :slow

using DelimitedFiles, LinearAlgebra, LoggingExtras, Test, Obliqua

"""
Tidal response of a porous mantle over a liquid core, in SI units: the complex Love number and, with `heat`, the
heating profile in W/m³. The porous layer has the melt density `f`, porosity (melt volume fraction) `φ`, Biot
coefficient `α`, melt bulk modulus `Kl` and log10 permeability `logmob`. The melt viscosity is 1 Pa s without the option
`visc_l`, so `logmob` is also the log10 mobility. The layer has the bulk density `bulk` and lies at the surface of a
planet with radius `R` or, with `lid`, below 20 km of rock. `ω` is the forcing frequency. The relaxation solver gives the
result, or the shooting solver with `shoot`, or the solver of the whole column with `column` (Love number only). The
other options go to the solver.
"""
function porous_tide(f, φ, logmob, α, Kl; lid=true, shoot=false, column=false, scales=false, heat=false,
                     R=1821.6e3, ω=4.11e-5, bulk=(1-φ)*3300 + φ*f, opts...)
    r = lid ? [700e3, R-70e3, R-20e3, R] : [700e3, R-300e3, R]
    ρ = lid ? [3300., 3300., 3000.] : [3300., 3300.]
    ρ[2] = bulk
    N = length(ρ)
    melt = fill(3300., N)
    melt[2] = f
    por = zeros(N)
    por[2] = φ
    k = zeros(N)
    k[2] = 10.0^logmob
    biot = zeros(ComplexF64, N)
    biot[2] = α
    Ks = fill(complex(200e9), N)
    Kd = (1 .- biot) .* Ks
    mc = 4π/3 * r[1]^3 * 7640.
    args = (fill(1e30, N), fill(complex(60e9), N), Ks, Kd, por, biot, k,
            last(r), mc, 7640., complex(0.), complex(200e9))
    opts = (; inertial_terms=lid, visc_l=1., bulk_l=Kl, optimize_scales=scales, opts...)
    if shoot
        @assert !lid
        out = Obliqua.run_solid1d_mush(ω, ρ, melt, r, args...; opts..., ncalc=4000)
        return heat ? (out[2], out[1]) : out[2]
    end
    if column
        spec = Obliqua.fluid1d_relax.column_spec(ω, r, ρ, melt, args[1:4]..., biot, fill(Kl, N), 1., por, k,
                                                 args[9:12]...; dr_min=100, dr_max=1000)
        return Obliqua.fluid1d_relax.solve_column(spec).k
    end
    g = Obliqua.constants.G .* (mc .+ cumsum(4π/3 .* diff(r.^3) .* ρ)) ./ r[2:end].^2
    out = Obliqua.run_solid1d_mush_relax(ω, ρ, melt, r, g, args...; opts..., dr_min=100, dr_max=1000)
    return heat ? (out[5], out[1]) : out[5]
end

@testset "Darcy permeability for grains of radius a" begin
    # McKenzie (1984), p. 727, equations 4.3 and 4.4 with K = 1000.
    curves = Vector{Float64}[]
    for a in (1e-3, 1e-2)
        cfg = Dict("interior_energetics" => Dict("grain_size" => a))
        φ = collect(0.:0.001:1.)
        k = Obliqua.interior.get_permeability(φ, cfg)
        push!(curves, k)
        @test iszero(k[1])
        @test all(diff(k) .>= 0)
        @test k[11] ≈ a^2*0.01^3/(1000*0.99^2) rtol=0.003
        @test k[201] ≈ a^2*0.2^5.5/1.4 rtol=0.001
        @test k[end] ≈ 2a^2/9 rtol=0.001
    end
    if haskey(ENV, "OBLIQUA_PLOT_DIR")
        table = hcat(0.:0.001:1., curves...)
        writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], "permeability.csv"), table[2:end, :], ',')
    end
end

@testset "Tidal Love number of a buried porous layer" begin
    data = readdlm(joinpath(@__DIR__, "data", "lntools.csv"), ',', Float64; skipstart=1)
    @test size(data) == (72, 7)
    love = Matrix{Float64}(undef, size(data, 1), 4)    # Re and Im of k: solid1d-mush-relax, then fluid1d-relax
    for (i, (α, Kl, φ, m, f, kr, ki)) in enumerate(eachrow(data))
        @testset "ρl=$f, φ=$φ, log10 mobility=$m, α=$α, Kl=$Kl GPa" begin
            tol = m == -2 ? 0.03 : 0.01
            ks = (porous_tide(f, φ, m, α, Kl*1e9), porous_tide(f, φ, m, α, Kl*1e9; column=true))
            for x in ks
                @test real(x) ≈ kr rtol=0.005
                @test imag(x) ≈ ki rtol=tol
            end
            love[i, :] .= (real(ks[1]), imag(ks[1]), real(ks[2]), imag(ks[2]))
        end
    end
    if haskey(ENV, "OBLIQUA_PLOT_DIR")
        # the LNTools cases followed by the Love numbers of both solvers, for test/porous_plots.py
        writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], "love.csv"), hcat(data, love), ',')
    end
end

@testset "Darcy heat against the mobility of the melt" begin
    # Hay et al. (2025), Fig. 4a: values and inputs of the authors.
    data = readdlm(joinpath(@__DIR__, "data", "hay2025.csv"), ',', Float64; skipstart=1)
    @test size(data) == (206, 4)
    R, ω, e = 1820e3, 4.1e-5, 0.0048
    vol = 4π/3 .* diff([700e3, 1750e3, 1800e3, R].^3)
    tide(α, Kl, m; f=3300., opts...) = porous_tide(f, 0.1, m, α, Kl*1e9; R, ω, bulk=3300., inertial_terms=false, opts...)
    # Heat (W) of a synchronous moon at small eccentricity, as in test_spectrum.jl with GM/a³ = ω².
    power(k) = -21/2 * e^2 * (ω*R)^5 / Obliqua.constants.G * imag(k)
    # Position of a maximum: parabola through the logarithm of the largest value and of its 2 neighbours.
    function peak(x, y)
        i = argmax(y)
        a, b, c = log.(y[i-1:i+1])
        return x[i] + (x[i+1] - x[i]) * (a - c) / (2 * (a - 2b + c))
    end
    heat = [power(tide(α, Kl, m)) for (α, Kl, m, _) in eachrow(data)]
    # Known excess of each peak: the paper has plus signs at the liquid core where Obliqua has minus signs.
    excess = Dict((0.01, 1) => 0.001, (0.01, 10) => 0.002, (0.01, 200) => 0.118,
                  (0.99, 1) => 0.024, (0.99, 10) => 0.085, (0.99, 200) => 0.118)
    @test all(h -> isfinite(h) && h > 0, [data[:, 4]; heat])
    @testset "α=$α, Kl=$Kl GPa" for α in (0.01, 0.99), (Kl, grid) in ((1, -8:0.2:-2), (10, -9:0.2:-2), (200, -9:0.2:-2))
        curve = findall(row -> row[1] == α && row[2] == Kl, eachrow(data))
        m, ref, model = data[curve, 3], data[curve, 4], heat[curve]
        @test m == grid
        @test maximum(model) / maximum(ref) - 1 ≈ excess[α, Kl] atol=0.01
        @test peak(m, model) ≈ peak(m, ref) atol=0.004    # 1 % in mobility
        # Control: the melt density times the porosity misses the published peak.
        top = argmax(ref)
        @test 0 < power(tide(α, Kl, m[top]; f=330.)) < 0.8ref[top]
        # The heat profile holds the work of the tide. The elastic layers get no more than the solver cell across a boundary.
        k, q = tide(α, Kl, m[top]; heat=true)
        work = -5R*ω / (8π*Obliqua.constants.G) * imag(k)
        @test sum(vol .* q) ≈ work rtol=1e-3
        @test all(x -> 0 <= x < 0.003work, (vol .* q)[[1, 3]])
        # Only the ratio of permeability and melt viscosity counts.
        @test imag(tide(α, Kl, m[top] + 1; visc_l=10.)) ≈ imag(k) rtol=1e-9
    end
    if haskey(ENV, "OBLIQUA_PLOT_DIR")
        writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], "darcy_heat.csv"), hcat(data, heat), ',')
    end
end

@testset "Shooting and relaxation for a porous surface layer" begin
    for f in (3300., 2970., 2640.), φ in (0.1, 0.3), m in (-6, -4)
        @testset "ρl=$f, φ=$φ, log10 mobility=$m" begin
            a = porous_tide(f, φ, m, 0.5, 1e10; lid=false, shoot=true)
            b = porous_tide(f, φ, m, 0.5, 1e10; lid=false)
            @test real(a) ≈ real(b) rtol=0.001
            @test imag(a) ≈ imag(b) rtol=0.001
        end
    end
    # The same agreement with the inertia terms.
    a, b = (porous_tide(2640., 0.1, -4, 0.5, 1e10; lid=false, shoot, inertial_terms=true) for shoot in (true, false))
    @test real(a) ≈ real(b) rtol=0.001
    @test imag(a) ≈ imag(b) rtol=0.001
end

@testset "Melt density in a layered mantle" begin
    ρ = [3300., 3100.]
    φ = [0., 0.25]
    args = ([700e3, 1500e3, 1800e3], fill(1e21,2), fill(1e22,2), fill(6e10,2),
            fill(2e11,2), [2e11,1e11], fill(1e10,2), φ, [0.,1e-4])
    prep(melt=zeros(2); opts...) = Obliqua.interior.prepare_profiles(ρ, melt, args...; opts...)
    @test prep().ρ == ρ
    @test_throws "rho_liq" prep(two_phase=true)
    for bad in (nothing, true, 2800., [3000.], [1.,2.,3.], ["3000","2800"],
                Any[3000.,true], [NaN,2800.], [3000.,Inf], [0.,2800.], [3000.,-1.],
                [3000.,12400.], [3000.,nextfloat(12400.)], [3000.,big"1e-400"])
        @test_throws ArgumentError prep(bad; two_phase=true)
    end
    @test_throws ArgumentError Obliqua.common.melt_densities([floatmax()], [0.5], [1.])
    # A one-phase model does not read the melt density.
    @test isequal(prep([NaN, Inf]).ρl, [NaN, Inf])
    @test Obliqua.common.melt_densities(ρ, [0.,1.], ρ) == ρ
    @test_throws ArgumentError Obliqua.common.melt_densities(ρ, [0.,1.], [3300., 3000.])
    # A mixing law can move the bulk density of a pure melt by one rounding step. The layer keeps its bulk density.
    for p in (1., prevfloat(1.), 1 - 1e-12), f in (prevfloat(3100.), 3100., nextfloat(3100.))
        @test Obliqua.common.melt_densities(ρ, [0., p], [3300., f]) == ρ
    end
    for p in (1., 1 - 1e-12), f in (3100 * (1 - 1e-7), 3100 * (1 + 1e-7))
        @test_throws ArgumentError Obliqua.common.melt_densities(ρ, [0., p], [3300., f])
    end
    # A layer has no grains above a porosity of 1 - 1e-9; its two densities can differ by a relative 1e-8.
    for p in (1., 1 - 5e-10)
        @test Obliqua.common.melt_densities([3100.], [p], [3100 * (1 - 5e-9)]) == [3100.]
        @test_throws ArgumentError Obliqua.common.melt_densities([3100.], [p], [3100 * (1 + 2e-8)])
    end
    # Adjacent Float64 values straddle the grain fraction and relative density limits.
    pure = 1 - 1e-9
    outside = 3100 * (1 - 1e-8)
    inside = nextfloat(outside)
    @test Obliqua.common.melt_densities([3100.], [pure], [inside]) == [3100.]
    @test Obliqua.common.melt_densities([3100.], [prevfloat(pure)], [inside]) == [inside]
    @test_throws ArgumentError Obliqua.common.melt_densities([3100.], [1.], [outside])
    # A few grains are enough for the two densities to differ.
    @test Obliqua.common.melt_densities([3100., 3100.], [0.995, 1 - 1e-6], [2640., 2640.]) == [2640., 2640.]
    @test Obliqua.common.melt_densities([3100.], [0.995], [3100 * (1 + 5e-9)]) == [3100 * (1 + 5e-9)]
    for p in (NaN, -Inf, Inf, -eps(), nextfloat(1.0))
        @test_throws ArgumentError Obliqua.common.melt_densities(ρ, [0., p], ρ)
    end
    for f in (2640., 2970., 3300., prevfloat(12400.))
        prf = prep([3000., f]; two_phase=true)
        @test prf.ρl == [3000., f]
        @test prf.ρ == ρ
    end
end

@testset "Dry and undrained surface layers" begin
    r = [700e3, 1521.6e3, 1821.6e3]
    mc = 4π/3 * first(r)^3 * 7640.
    for f in (3300., 2970., 2640.), φ in (0., 0.1, 0.3)
        ρ = [3300., (1-φ)*3300 + φ*f]
        # With no Darcy flux the pressure increment is -α times the volume strain divided by storage.
        Ku = iszero(φ) ? 200e9 : 100e9 + 0.5^2 / (φ/1e10 + (0.5-φ)/200e9)
        b = Obliqua.run_solid1d(4.11e-5, ρ, r, fill(1e30,2), fill(complex(60e9),2),
            complex.([200e9, Ku]), last(r), mc, 7640., complex(0.), complex(200e9);
            ncalc=4000, inertial_terms=false)[2]
        for shoot in (false,true)
            k = porous_tide(f, φ, -Inf, 0.5, 1e10; lid=false, shoot)
            @test k ≈ b rtol=0.005
        end
    end
end

"""Compare the reported condition estimate with the dimensionless matrices of a buried layer."""
function porous_scale_check(f)
    io = IOBuffer()
    tide = with_logger(SimpleLogger(io, Logging.Info)) do
        porous_tide(f, 0.1, -4, 0.99, 1e9; scales=true)
    end
    line = match(r"R0=([\d.e+-]+), M0=([\d.e+-]+), G0=([\d.e+-]+), log10\(cond\(A\)\)=([\d.e+-]+)", String(take!(io)))
    @test !isnothing(line)
    isnothing(line) && return tide
    R, M, G, reported = parse.(Float64, line.captures)
    C = Obliqua.common
    _, _, ω0, ρ0, _, g0, K0, _, _ = C.get_scales(R, M, G)
    grid = C.solver_grid(700e3, 1821.6e3, 100, 1000)
    r = 0.5 .* (grid[1:end-1] .+ grid[2:end])
    mush = (1751.6e3 .< r) .& (r .<= 1801.6e3)
    ρ = ifelse.(mush, 0.9*3300 + 0.1*f, ifelse.(r .> 1801.6e3, 3000., 3300.))
    g, _ = C.get_g(grid, ρ, 4π/3*700e3^3*7640.)
    A6 = zeros(ComplexF64, 6, 6)
    A8 = zeros(ComplexF64, 8, 8)
    worst = maximum(eachindex(r)) do i
        args = (4.11e-5/ω0, r[i]/R, ρ[i]/ρ0, g[i]/g0, complex(60e9/K0), complex(200e9/K0))
        if mush[i]
            C.get_A!(A8, args..., f/ρ0, 1e9/K0, complex((1-0.99)*200e9/K0), complex(0.99),
                     ω0/K0, 0.1, 1e-4/R^2, 2; G0=G, inertial_terms=true)
            log10(cond(A8))
        else
            C.get_A!(A6, args..., 2; G0=G, inertial_terms=true)
            log10(cond(A6))
        end
    end
    @test worst ≈ reported rtol=1e-9
    return tide
end

@testset "Scale optimisation for a dry layer beneath a mush" begin
    for f in (2640., 3300.)
        x = porous_tide(f, 0.1, -4, 0.99, 1e9)
        y = porous_scale_check(f)
        @test y ≈ x rtol=1e-8
    end
end

@testset "Phase masses on refined layers" begin
    r = [3000e3, 4500e3, 6000e3]
    μ = fill(complex(60e9), 2)
    Ks = fill(complex(200e9), 2)
    kl = fill(1e10, 2)
    for (ϕ, f) in (([0.1, 0.9], [4200., 2600.]), ([0., 1.], [9500., 2640.]))
        ρ = (1 .- ϕ) .* 3500 .+ ϕ .* f
        m = Obliqua.common.refine_layers(2, r, ρ, f, fill(1e20, 2), μ, Ks, Ks/2, kl, ϕ,
                                         [0., 1e-4])
        @test m.ϕ ≈ [ϕ[1], 0.75ϕ[1]+0.25ϕ[2], 0.25ϕ[1]+0.75ϕ[2], ϕ[2]]
        @test m.ρ .- m.ϕ .* m.ρl ≈ (1 .- m.ϕ) .* 3500
        @test Obliqua.common.melt_densities(m.ρ, m.ϕ, m.ρl) ≈ m.ρl
    end
end

@testset "Immobile melt at finite porosity" begin
    ρ, f, ϕ = [3168.], [2640.], [0.2]
    ω = 4.11e-5
    R = 1821.6e3
    μ, Ks, Kd = [complex(60e9)], [complex(200e9)], [complex(100e9)]
    Kl, α, k = [1e10], [complex(0.5)], [0.]
    Ku = 100e9 + 0.5^2 / (0.2/1e10 + 0.3/200e9)
    core = (4π/3*700e3^3*7640., 7640., complex(0.), complex(200e9))
    cs = Obliqua.fluid1d_relax.column_spec(ω, [700e3, R], ρ, f, [1e30], μ, Ks, Kd, α, Kl,
                                            1., ϕ, k, core...)
    @test all(==(:solid), cs.types)
    @test all(iszero, cs.ϕ) && all(iszero, cs.α)
    @test all(x -> x ≈ Ku, cs.κs) && cs.κs == cs.κd

    scales(p, bulk, perm=k, melt=f) = Obliqua.common.optimize_scales([R], ρ, melt, [1.8], μ, bulk, Kl, Kd,
        α, [1.], p, perm, ω, 2, [R, cs.M_tot, Obliqua.constants.G])
    dry = scales([0.], [complex(Ku)])
    @test scales(ϕ, Ks) ≈ dry
    @test scales(ϕ, Ks, k, ρ) ≈ dry
    # In a single permeable layer the porous matrix alone sets the condition number.
    @test !isapprox(scales(ϕ, Ks, [1e-4]), scales(ϕ, Ks, [1e-4], ρ))
    @test scales([0.], [complex(Ku)], [1e-4]) ≈ dry
end

@testset "Pure melt at the centre of an odd subdivision" begin
    r = [3000e3, 3901372.20291075, 4374131.167415896, 4800e3]
    ϕ, f = [0.99, 1., 0.99], [3000., 2640., 3300.]
    ρ = (1 .- ϕ) .* 3500 .+ ϕ .* f
    μ, K = fill(complex(60e9), 3), fill(complex(200e9), 3)
    m = Obliqua.common.refine_layers(3, r, ρ, f, fill(1e20, 3), μ, K, K/2, fill(1e10, 3), ϕ,
                                     fill(1e-4, 3))
    @test m.ϕ[5] ≈ 1 && m.ρl[5] ≈ f[2]
    @test Obliqua.common.melt_densities(m.ρ, m.ϕ, m.ρl) ≈ m.ρl
end

@testset "Refined layers next to a pure melt" begin
    # The tolerance between the 2 densities of a pure melt must not give a negative grain density in a sub-layer.
    r, ϕ = [3000e3, 4000e3, 5000e3], [1., 1 - 2e-9]
    μ, K = fill(complex(60e9), 2), fill(complex(200e9), 2)
    ρ = [2640., 2640. + 2e-9*(3300. - 2640.)]
    for shift in (-5e-9, 5e-9)
        f = Obliqua.common.melt_densities(ρ, ϕ, [2640.0*(1 + shift), 2640.])
        m = Obliqua.common.refine_layers(4, r, ρ, f, fill(1e20, 2), μ, K, K/2, fill(1e10, 2), ϕ, fill(1e-4, 2))
        @test Obliqua.common.melt_densities(m.ρ, m.ϕ, m.ρl) ≈ fill(2640., 8) rtol=1e-8
    end
end

@testset "Heat in a porous surface layer" begin
    R = 1821.6e3
    vol = 4π/3 .* diff([700e3, 1521.6e3, R].^3)
    for f in (3300., 2970., 2640.), shoot in (false, true)
        k, q = porous_tide(f, 0.1, -4, 0.5, 1e10; lid=false, shoot, heat=true)
        work = -5*R*4.11e-5/(8π*Obliqua.constants.G)*imag(k)
        @test sum(vol .* q) ≈ work rtol=0.03
    end
end

@testset "Melt density in each tidal response" begin
    ρ = [3300., 3234.]
    r = [700e3, 1521.6e3, 1821.6e3]
    η = fill(1e21, 2)
    φ = [0., 0.1]
    k = [0., 1e-4]
    ω = 4.11e-5
    cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
    cfg["params"]["out"]["path"] = mktempdir()
    o = cfg["orbit"]["obliqua"]
    o["material_mu"] = "maxwell"
    o["material_k"] = "elastic"
    o["visc_l"] = 1.0
    o["module_mushy"] = o["module_fluid"] = "none"
    args = (r, η, η, fill(60e9, 2), fill(200e9, 2), [200e9, 100e9], fill(1e10, 2), φ, k)
    function response(model, melt)
        o["module_solid"] = model
        if model == "fluid1d-relax"
            o["module_mushy"] = o["module_fluid"] = model
            c = Obliqua.read_config(cfg)
            p = Obliqua.interior.prepare_profiles(ρ, melt, args...; two_phase=true)
            b = Obliqua.interior.planet_structure(p, c)
            mod = Obliqua.complex_moduli([ω], p, c, 1)
            s = Obliqua.segment_slices(p, b, mod, c, 1, "fluid", [(1, 2)], model)
            return Obliqua.fluid1d_relax_response(s, p, b, mod, c)(2, ω).k
        end
        out = Obliqua.run_tides(ω, ω, 0.0048, 4.218e8, 1.898e27, ρ, melt, args..., cfg)
        return only(out[5])
    end
    for model in ("solid1d-mush", "solid1d-mush-relax", "fluid1d-relax")
        a, b = response(model, ρ), response(model, [3300., 2640.])
        @test isfinite(a) && isfinite(b)
        @test !isapprox(imag(a), imag(b))
    end
end

@testset "Permeability in a layer with immobile melt" begin
    # Below the porosity threshold the frame traps the melt even for a positive input permeability.
    for (φ, porosity_thresh) in ((0., 1e-5), (1e-6, 1e-5), (0.01, 0.02)), shoot in (false, true)
        dry = porous_tide(2640., φ, -Inf, 0.5, 1e10; lid=false, shoot, porosity_thresh)
        @test porous_tide(2640., φ, -4, 0.5, 1e10; lid=false, shoot, porosity_thresh) == dry
    end
    # A layer without melt is dry at a zero threshold too, in each solver. The frame has a lossy drained modulus.
    for (lid, shoot) in ((true, false), (false, false), (false, true))
        opts = (; lid, shoot, heat=true, porosity_thresh=0.)
        dry = porous_tide(2640., 0., -Inf, 0.5 - 0.01im, 1e10; opts...)
        @test porous_tide(2640., 0., -4, 0.5 - 0.01im, 1e10; opts...) == dry
        # Melt flows in a layer with a melt fraction equal to the threshold.
        porous = porous_tide(2640., 0.01, -4, 0.5, 1e10; opts...)
        @test porous_tide(2640., 0.01, -4, 0.5, 1e10; opts..., porosity_thresh=0.01) == porous
        @test imag(first(porous)) < 0
    end
    args = ([700e3, 1821.6e3], [1e21], [1e21], [6e10], [2e11], [1e11], [1e10], [0.1])
    for perm in ([-1e-6], [NaN], [Inf], Float64[], [0., 0.], [true], ["0.1"], [nothing],
                 [big"1e400"], [-big"1e-400"])
        @test_throws ArgumentError Obliqua.interior.prepare_profiles([3300.], [2640.], args..., perm; two_phase=true)
    end
    @test Obliqua.interior.prepare_profiles([3300.], [0.], args..., [NaN]).ρ == [3300.]     # no melt flow, no use of perm
    # The solvers check a permeability that does not pass through prepare_profiles.
    x, z = [complex(2e11)], [complex(0.)]
    core = (4π/3*700e3^3*7640., 7640., complex(0.), complex(2e11))
    for bad in (-1e-6, NaN, Inf)
        @test_throws "perm" Obliqua.run_solid1d_mush(4.11e-5, [3234.], [2640.], [700e3, 1821.6e3], [1e21], x, x, x,
            [0.1], z, [bad], 1821.6e3, core...)
        @test_throws "perm" Obliqua.run_solid1d_mush_relax(4.11e-5, [3234.], [2640.], [700e3, 1821.6e3], [1.8], [1e21],
            x, x, x, [0.1], z, [bad], 1821.6e3, core...)
        @test_throws "perm" Obliqua.fluid1d_relax.column_spec(4.11e-5, [700e3, 1821.6e3], [3234.], [2640.], [1e21], x, x,
            x, z, [1e10], 1., [0.1], [bad], core...)
    end
    dry = Obliqua.fluid1d_relax.column_spec(4.11e-5, [700e3, 1821.6e3], [3300.], [2640.], [1e21], x, x, x/2,
        [complex(0.5)], [1e10], 1., [0.], [1e-4], core...)
    @test all(==(:solid), dry.types) && dry.κd == dry.κs
    # Melt flows in a column node with a melt fraction equal to the threshold.
    porous = Obliqua.fluid1d_relax.column_spec(4.11e-5, [700e3, 1821.6e3], [3234.], [2640.], [1e21], x, x, x/2,
        [complex(0.5)], [1e10], 1., [0.01], [1e-4], core...; porosity_thresh=0.01)
    @test all(==(:mush), porous.types)
end
