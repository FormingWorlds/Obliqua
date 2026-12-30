const TIER = :unit

using DelimitedFiles, Test
using Obliqua
using SpecialFunctions: gamma

# Tests of the rheologies in Obliqua.complex_modulus: closed forms of every model, the limits that connect them
# (Burgers -> Maxwell and Sundberg-Cooper -> Andrade for Δ -> 0, the relaxed plateau x / (1 + Δ) of Burgers, the
# unrelaxed and relaxed ends), the Debye peak of the Kelvin-Voigt element in the compliance, passivity
# (Im x̃ >= 0 for σ > 0), the reality condition x̃(-σ) = conj(x̃(σ)), the argument checks, and the Kelvin-Voigt
# config keys through run_tides (shear and bulk, one- and two-phase), compared with direct solver calls.

const CM = Obliqua.complex_modulus
const PC = Obliqua.precc

# one layer with modulus x [Pa] and viscosity η [Pa s]: τ_M = η / x = 1e4 s, so σ τ_M spans 1e-4 .. 1e6 below
x0, η0 = 5e10, 5e14
cm(σ, mat; kw...) = CM(collect(Float64, σ), PC[x0], Float64[η0]; material=mat, kw...)[1, :]

@testset "rheology" begin

    σs = 10.0 .^ range(-8, 2; length=41)                   # rad/s
    τM = η0 / x0

    @testset "closed forms" begin
        s = 1im .* σs .* τM
        # Maxwell and Andrade (unchanged forms)
        maxwell = x0 .* s ./ (1 .+ s)
        andrade = x0 .* s ./ (1 .+ s .+ gamma(1.3) .* s .^ 0.7)
        @test cm(σs, "maxwell") ≈ maxwell rtol = 1e-13
        @test cm(σs, "andrade"; α=0.3) ≈ andrade rtol = 1e-13
        # Burgers from its mechanical analogue, independent of the τ_K algebra in the source: spring x, dashpot η and a
        # Kelvin-Voigt element (spring x / Δ parallel to dashpot ηK = r η) in series, so the compliances add
        Δ, r = 0.5, 1e-3
        Jb = 1 / x0 .+ 1 ./ (1im .* σs .* η0) .+ 1 ./ (x0 / Δ .+ 1im .* σs .* (r * η0))
        @test cm(σs, "burgers"; Δ=Δ, ηK_ratio=r) ≈ 1 ./ Jb rtol = 1e-12
        # Sundberg-Cooper: the same plus the Andrade compliance Γ(1+α) (iσ τ_M)^(-α) / x
        Jsc = Jb .+ gamma(1.3) .* s .^ -0.3 ./ x0
        @test cm(σs, "sundberg-cooper"; α=0.3, Δ=Δ, ηK_ratio=r) ≈ 1 ./ Jsc rtol = 1e-12
        if haskey(ENV, "OBLIQUA_PLOT_DIR")      # σ τ_M, then the closed form and the code for each law, for material_plots.py
            own = [cm(σs, law; α=0.3, Δ=Δ, ηK_ratio=r) for law in ("maxwell", "andrade", "burgers", "sundberg-cooper")]
            columns = [f(x) ./ x0 for pair in zip((maxwell, andrade, 1 ./ Jb, 1 ./ Jsc), own) for x in pair for f in (real, imag)]
            writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], "rheology.csv"), [σs .* τM reduce(hcat, columns)], ',')
        end
        # parallel models
        @test cm(σs, "voigt") ≈ x0 .+ 1im .* σs .* η0 rtol = 1e-15
        @test cm(σs, "newton") ≈ 1im .* σs .* η0 rtol = 1e-15
        @test all(cm(σs, "elastic") .== x0) && all(cm(σs, "none") .== x0)
    end

    @testset "limits between models" begin
        # Δ = 0 removes the Kelvin-Voigt element exactly
        @test cm(σs, "burgers"; Δ=0.0) ≈ cm(σs, "maxwell") rtol = 1e-13
        @test cm(σs, "sundberg-cooper"; Δ=0.0, α=0.3) ≈ cm(σs, "andrade"; α=0.3) rtol = 1e-13
        # unrelaxed (σ τ_M = 1e6) and relaxed (σ τ_M = 1e-4) ends of the series models
        for mat in ("maxwell", "andrade", "burgers", "sundberg-cooper")
            hi, lo = cm([1e2], mat)[1], cm([1e-8], mat)[1]
            # Maxwell is off by 1/(σ τ_M) = 1e-6; the Andrade term Γ(1.3) (σ τ_M)^-0.3 still removes ~1.6 %
            @test abs(hi - x0) < (mat == "maxwell" ? 2e-6 : 3e-2) * x0
            @test abs(lo) < 2e-4 * x0
            @test cm([0.0], mat)[1] == 0                   # fully relaxed at zero frequency
        end
        # Voigt is the static elastic solid at σ = 0, Newton has no static strength
        @test cm([0.0], "voigt")[1] == x0 && cm([0.0], "newton")[1] == 0
    end

    @testset "relaxed plateau of Burgers" begin
        # τ_K = ηK Δ / x = 1e-6 * 0.25 * 1e4 s = 2.5e-3 s ≪ 1/σ = 10 s ≪ τ_M = 1e4 s: x̃ -> x / (1 + Δ)
        Δ, r = 0.25, 1e-6
        μp = cm([0.1], "burgers"; Δ=Δ, ηK_ratio=r)[1]
        # corrections are 1/(σ τ_M) = 1e-3 (imaginary) and σ τ_K = 2.5e-4
        @test isapprox(real(μp), x0 / (1 + Δ); rtol = 2e-3)
        # discriminating: the unrelaxed x and the Kelvin-spring x / Δ are both far outside the tolerance
        @test abs(real(μp) - x0) > 0.1 * x0 && abs(real(μp) - x0 / Δ) > x0
        # at the same σ Maxwell is still unrelaxed
        @test isapprox(real(cm([0.1], "maxwell")[1]), x0; rtol = 2e-6)
    end

    @testset "Debye peak of the Kelvin-Voigt element" begin
        # the element adds Δ / (1 + i σ τ_K) to x / x̃: its loss part peaks at σ τ_K = 1 with height Δ / 2
        Δ, r = 0.4, 1e-4
        τK = r * η0 * Δ / x0                               # 0.4 s
        σp = 10.0 .^ range(-2, 2; length=401) ./ τK
        loss = -imag.(x0 ./ cm(σp, "burgers"; Δ=Δ, ηK_ratio=r) .- x0 ./ cm(σp, "maxwell"))
        imax = argmax(loss)
        @test isapprox(σp[imax] * τK, 1.0; rtol = 0.03)    # grid step 1 % in log
        @test isapprox(loss[imax], Δ / 2; rtol = 1e-3)
        # the peak is set by τ_K, not by τ_M (τ_M = 1e4 s would put it 2.5e4 times lower)
        @test σp[imax] * τM > 1e3
    end

    @testset "passivity and reality condition" begin
        σpm = vcat(-reverse(σs), σs)
        for mat in ("maxwell", "andrade", "burgers", "sundberg-cooper", "voigt", "newton"),
            (Δ, r, α) in ((0.2, 0.02, 0.3), (2.0, 1e-5, 0.2))
            μ = cm(σpm, mat; Δ=Δ, ηK_ratio=r, α=α)
            n = length(σs)
            @test all(imag.(μ[n+1:end]) .>= 0)             # dissipation >= 0 for σ > 0
            @test μ[1:n] ≈ conj.(reverse(μ[n+1:end])) rtol = 1e-13
        end
    end

    @testset "edge cases" begin
        # zero unrelaxed modulus (a fluid layer): nothing to relax in the series models
        z = CM([1e-3], PC[0.0], Float64[1e3]; material="burgers")
        @test z[1] == 0
        # zero viscosity (accepted by the interior loader): every series model is fully relaxed, without NaN, and only
        # in that layer
        for mat in ("maxwell", "andrade", "burgers", "sundberg-cooper")
            z = CM([1e-3, 0.0, -1e-3], PC[x0, x0], Float64[0.0, η0]; material=mat, Δ=0.5, ηK_ratio=0.1)
            @test all(iszero, z[1, :])
            @test z[2, :] ≈ cm([1e-3, 0.0, -1e-3], mat; Δ=0.5, ηK_ratio=0.1) rtol = 1e-15
        end
        # infinite viscosity: every series model is elastic at every frequency, without NaN
        for mat in ("maxwell", "andrade", "burgers", "sundberg-cooper")
            e = CM([1e-3, 0.0, -1e-3], PC[x0, x0], Float64[Inf, η0]; material=mat)
            @test all(==(x0), e[1, :])
            @test e[2, :] ≈ cm([1e-3, 0.0, -1e-3], mat) rtol = 1e-15
        end
        # several layers and frequencies keep the (layer, frequency) layout
        M = CM([1e-3, 1e-2, 1e-1], PC[x0, 2x0], Float64[η0, 10η0]; material="burgers")
        @test size(M) == (2, 3)
        @test M[2, 1] ≈ CM([1e-3], PC[2x0], Float64[10η0]; material="burgers")[1]
    end

    @testset "argument checks" begin
        @test_throws ArgumentError cm(σs, "kelvin")
        @test_throws ArgumentError cm(σs, "andrade"; α=0.0)
        @test_throws ArgumentError cm(σs, "sundberg-cooper"; α=1.0)
        @test_throws ArgumentError cm(σs, "burgers"; Δ=-0.1)
        @test_throws ArgumentError cm(σs, "burgers"; ηK_ratio=0.0)
        for mat in ("burgers", "sundberg-cooper")
            @test_throws ArgumentError cm(σs, mat; Δ=-0.1)
            @test_throws ArgumentError cm(σs, mat; ηK_ratio=0.0)
            @test_throws ArgumentError cm(σs, mat; Δ=Inf)
            @test_throws ArgumentError cm(σs, mat; ηK_ratio=Inf)
            @test_throws ArgumentError cm(σs, mat; Δ=NaN)
            # Δ = 0 is allowed (no Kelvin-Voigt element)
            @test all(isfinite, cm(σs, mat; Δ=0.0))
        end
        # the Kelvin-Voigt parameters are not checked for models that do not use them
        @test cm([1.0], "maxwell"; Δ=-1.0)[1] ≈ cm([1.0], "maxwell")[1]
    end

    # Six solid layers (η above the solid | mush interface, so one solid segment). τ_M = η / μ = 1.7e5 s and, with Δ = 0.5 and
    # ηK_ratio = 0.1, τ_K = 8.3e3 s for shear and bulk: at the (2,2,1) frequency of 1e-4 rad/s both elements are active,
    # and swapping the two values (same τ_K, Kelvin compliance 0.1 instead of 0.5) moves k2 well outside the tolerance.
    N = 6
    radius = collect(range(3.4e6, 6.4e6; length=N + 1))
    rho = collect(range(5500.0, 4000.0; length=N))
    visc = fill(1e16, N)
    shear = fill(6e10, N)
    bulk = fill(1.2e11, N)
    ζ = fill(2e16, N)
    omega, axial, ecc, sma, S_mass = 2e-5, 6e-5, 0.01, 3.84e8, 6e24

    function kv_cfg(solid; Δ=0.5, r=0.1)
        cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
        o = cfg["orbit"]["obliqua"]
        o["module_solid"] = solid; o["module_fluid"] = "none"; o["module_mushy"] = "none"
        o["material_mu"] = "sundberg-cooper"; o["material_k"] = "burgers"
        o["kelvin_delta"] = Δ; o["kelvin_eta_ratio"] = r
        return cfg
    end
    # direct solver arguments shared by both solvers: core from [struct] (core_props = "core"), as run_tides builds it
    function core_args(cfg)
        ρc = Float64(cfg["struct"]["core_density"])
        return (radius[end], 4 / 3 * π * radius[1]^3 * ρc, ρc, PC(cfg["struct"]["core_shear"]),
                PC(cfg["struct"]["core_bulk"]))
    end
    solid_kw(cfg) = (s = cfg["orbit"]["obliqua"]["solid"];
                     (ncalc=s["ncalc"], n=2, m=2, core=s["core"], inertial_terms=false, optimize_scales=false))
    k221(out) = out[5][findfirst(==((2, 2, 1)), out[3])]
    relerr(a, b) = abs(a - b) / abs(imag(b))
    σ_of(out) = out[4][findfirst(==((2, 2, 1)), out[3])]

    @testset "Kelvin-Voigt keys through run_tides: solid1d" begin
        cfg = kv_cfg("solid1d")
        out = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, ζ, shear, bulk, copy(bulk),
                                zeros(N), zeros(N), zeros(N), cfg)
        σ = σ_of(out)
        @test isapprox(abs(σ), 1e-4; rtol = 1e-12)                           # 2 axial - omega
        # direct: complex moduli from complex_modulus, passed to the segment solver
        direct(Δμ, rμ, Δκ, rκ) = Obliqua.run_solid1d(σ, rho, radius, visc,
            CM([σ], PC.(shear), visc; material="sundberg-cooper", α=0.3, Δ=Δμ, ηK_ratio=rμ)[:, 1],
            CM([σ], PC.(bulk), ζ; material="burgers", Δ=Δκ, ηK_ratio=rκ)[:, 1],
            core_args(cfg)...; solid_kw(cfg)...)[2]
        kd = direct(0.5, 0.1, 0.5, 0.1)
        @test isapprox(k221(out), kd; rtol = 1e-12)
        @test imag(kd) * sign(σ) < 0                                         # passive
        # discriminating: the values swapped in the shear call or in the bulk call each move k2 by more than 1e-3
        @test relerr(direct(0.1, 0.5, 0.5, 0.1), kd) > 1e-3
        @test relerr(direct(0.5, 0.1, 0.1, 0.5), kd) > 1e-3
        # and the defaults (0.2, 0.02) differ as well, so the keys are read
        out0 = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, ζ, shear, bulk, copy(bulk),
                                 zeros(N), zeros(N), zeros(N), kv_cfg("solid1d"; Δ=0.2, r=0.02))
        @test relerr(k221(out0), kd) > 1e-3
    end

    @testset "Kelvin-Voigt keys through run_tides: two-phase (solid1d-mush-relax)" begin
        cfg = kv_cfg("solid1d-mush-relax")
        o = cfg["orbit"]["obliqua"]; s = o["solid"]
        s["dr_min"] = 1000; s["dr_max"] = 10000
        phi = [0.0, 0.0, 0.02, 0.05, 0.05, 0.02]               # porous upper layers, above porosity_thresh = 1e-5
        perm = Obliqua.interior.get_permeability(phi, cfg)
        bulkd = bulk .* (1 .- phi ./ 0.9)                      # Nur-type frame, so K_d < K_s where porous
        kl = fill(1e10, N)
        out = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, ζ, shear, bulk, bulkd, kl, phi,
                                perm, cfg)
        σ = σ_of(out)
        R, m_core, ρc, μ_core, κ_core = core_args(cfg)
        g = Obliqua.G .* (cumsum(4π / 3 .* (radius[2:end] .^ 3 .- radius[1:end-1] .^ 3) .* rho) .+ m_core) ./
            radius[2:end] .^ 2
        # two-phase: elastic grain modulus, material_k on the drained frame, Biot coefficient 1 - κd / κ
        function direct(Δκ, rκ)
            μc = CM([σ], PC.(shear), visc; material="sundberg-cooper", α=0.3, Δ=0.5, ηK_ratio=0.1)[:, 1]
            κc = PC.(bulk)
            κdc = CM([σ], PC.(bulkd), ζ; material="burgers", Δ=Δκ, ηK_ratio=rκ)[:, 1]
            return Obliqua.run_solid1d_mush_relax(σ, rho, rho, radius, g, visc, μc, κc, κdc, phi, 1 .- κdc ./ κc, perm,
                R, m_core, ρc, μ_core, κ_core; dr_min=1000, dr_max=10000, n=2, m=2, core=s["core"],
                inertial_terms=false, visc_l=Float64(o["visc_l"]), bulk_liq=kl,
                porosity_thresh=Float64(s["porosity_thresh"]), optimize_scales=false, patch=false)[5]
        end
        kd = direct(0.5, 0.1)
        @test isapprox(k221(out), kd; rtol = 1e-12)
        @test imag(kd) * sign(σ) < 0                                         # passive
        @test relerr(direct(0.1, 0.5), kd) > 1e-3                            # swap in the drained-frame call
    end

    @testset "frequency tables across the Kelvin-Voigt peak (fluid1d-relax)" begin
        # the table fits k(σ) with rational functions: with τ_K inside the forcing range it has to resolve the Debye peak
        function run_tab(tables)
            cfg = kv_cfg("fluid1d-relax"; Δ=1.0, r=0.1)
            o = cfg["orbit"]["obliqua"]
            o["module_mushy"] = "fluid1d-relax"; o["module_fluid"] = "fluid1d-relax"
            o["material_mu"] = "burgers"; o["material_k"] = "elastic"; o["enforce_ec"] = true
            o["s_min"] = "none"; o["s_max"] = "none"
            o["tables"] = tables; o["table_prior"] = false
            o["solid"]["dr_min"] = 10000; o["solid"]["dr_max"] = 100000
            return Obliqua.run_tides(omega, axial, 0.6, sma, S_mass, rho, rho, radius, visc, ζ, shear, bulk, copy(bulk),
                                     fill(1e10, N), zeros(N), zeros(N), cfg)
        end
        direct, table = run_tab(false), run_tab(true)
        σ = abs.(direct[4])
        τK = 1.0 * 0.1 * visc[1] / shear[1]
        @test minimum(σ[σ .> 0]) * τK < 1 < maximum(σ) * τK                  # the peak lies inside the spectrum
        @test isapprox(table[2], direct[2]; rtol = 2e-3)                     # total power, table_rtol_k = 1e-3
        @test maximum(abs.(table[1] .- direct[1])) < 2e-2 * maximum(direct[1])   # heating, table_rtol_h = 1e-2
    end

    @testset "Kelvin-Voigt config keys are checked at the config read" begin
        run_kv(; kw...) = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, ζ, shear, bulk,
                                            copy(bulk), zeros(N), zeros(N), zeros(N), kv_cfg("solid0d"; kw...))
        # the error is an ArgumentError that names the config key
        function key_error(key; kw...)
            err = try run_kv(; kw...); nothing catch e; e end
            return err isa ArgumentError && occursin("orbit.obliqua.$key", err.msg)
        end
        for bad in (Inf, -Inf, NaN, true, "0.2", -0.1)
            @test key_error("kelvin_delta"; Δ=bad)
            @test key_error("kelvin_eta_ratio"; r=bad)
        end
        @test key_error("kelvin_eta_ratio"; r=0.0)                          # the viscosity ratio must be > 0
        # valid edge values: Δ = 0 (no Kelvin-Voigt element, Sundberg-Cooper = Andrade) and integer TOML values
        out_d0 = run_kv(; Δ=0, r=1)
        @test all(isfinite, out_d0[5]) && isfinite(out_d0[2])
        cfg_a = kv_cfg("solid0d"); cfg_a["orbit"]["obliqua"]["material_mu"] = "andrade"
        out_a = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, ζ, shear, bulk, copy(bulk),
                                  zeros(N), zeros(N), zeros(N), cfg_a)
        @test isapprox(out_d0[5], out_a[5]; rtol = 1e-12)
        # the keys are optional: without them the defaults (0.2, 0.02) are used
        cfg_n = kv_cfg("solid0d"); delete!(cfg_n["orbit"]["obliqua"], "kelvin_delta")
        delete!(cfg_n["orbit"]["obliqua"], "kelvin_eta_ratio")
        out_n = Obliqua.run_tides(omega, axial, ecc, sma, S_mass, rho, rho, radius, visc, ζ, shear, bulk, copy(bulk),
                                  zeros(N), zeros(N), zeros(N), cfg_n)
        @test out_n[5] == run_kv(; Δ=0.2, r=0.02)[5]
        @test relerr(out_n[5][1], run_kv()[5][1]) > 1e-3
    end
end
