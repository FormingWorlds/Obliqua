const TIER = :slow

# Tests of the gas piece through run_tides (src/atmosphere.jl, the gas keys of src/config.jl, forced_response with
# o.gas, the interior's share of the work in src/driver.jl and src/output.jl): the settings and the atmosphere argument
# are checked; on a stiff mantle the air adds the load of its ground pressure to k at low frequency, 4πG R ρ_s / (5g)
# (δp_s = ρ_s U in the static limit), the Lamb wave shows near (6 Γ1 Rs T)^1/2 / R, and enforce_ec gives the interior
# its share of the tidal work only.

using Test
using Obliqua
using Obliqua.constants

@testset "gas through run_tides" begin
    json = joinpath(RES_DIR, "interior_data", "test_mantle_mush_full_test.json")
    cfg0 = Obliqua.open_config(joinpath(TEST_DIR, "test.toml"))
    omega, _, ecc, sma, S_mass, rho, radius, _ = Obliqua.load.load_interior_mush_full(json, false)
    # a stiff elastic mantle without melt (μ = K = 1e13 Pa) on the liquid core of the test interior
    N = length(rho)
    visc, shear, bulk, phi, perm = fill(1e30, N), fill(1e13, N), fill(1e13, N), zeros(N), fill(1e-30, N)
    z, bulk_liq = zeros(N), fill(1e9, N)
    R = radius[end]
    M = 4π / 3 * radius[1]^3 * cfg0["struct"]["core_density"] + sum(4π / 3 .* diff(radius .^ 3) .* rho)
    g = G * M / R^2
    mass = rho .* 4π / 3 .* diff(radius .^ 3)

    # isothermal air at 250 K: its ground density, the load of δp_s = ρ_s U and the Lamb frequency of degree 2
    T0, Rs, ps = 250.0, 287.0, 1e5
    x = collect(0:0.25:16)
    atm = Dict{String,Any}("p" => ps .* exp.(-x), "T" => fill(T0, length(x)), "Rs" => Rs, "gamma" => 1.4)
    load = 4π * G * R * (ps / (Rs * T0)) / (5g)
    σL = sqrt(6 * 1.4 * Rs * T0) / R

    # a new output folder per run: every grid then starts from the same coarse grid (none from a previous call), so
    # the runs with and without air share their interior grid and the small Δk is not lost to grid_tol
    gas_keys = Dict{String,Any}("enabled" => true, "cooling" => 1e-5, "drag" => 5e-6, "drag_radial" => 5e-6)
    function config(; gas = true, ec = false, inertial = true, model = "veitchii", keys = gas_keys)
        c = deepcopy(cfg0); o = c["orbit"]["obliqua"]
        o["s_min"] = o["s_max"] = 1; o["m"] = [2]; o["enforce_ec"] = ec
        o["module_solid"] = o["module_mushy"] = o["module_fluid"] = model
        o["solid"]["inertial_terms"] = inertial
        o["veitchii"] = gas ? Dict{String,Any}("gas" => copy(keys)) : Dict{String,Any}()
        c["params"]["out"]["path"] = mktempdir()
        return c
    end
    # mode (2, 2, 1) at σ = 2 axial - omega
    tides(σ, c; kw...) = Obliqua.run_tides(omega, (σ + omega) / 2, ecc, sma, S_mass, rho, rho, copy(radius), visc, z,
                                           shear, bulk, bulk, bulk_liq, phi, perm, c; kw...)
    message(f) = try f(); "" catch e; sprint(showerror, e) end

    @testset "settings and the atmosphere argument" begin
        c = Obliqua.read_config(config())
        @test c.gas == (cooling = 1e-5, drag = 5e-6, drag_radial = 5e-6, x_top = 15.0, per_H = 20.0, law = :fixed_p)
        @test Obliqua.read_config(config(gas = false)).gas === nothing
        @test occursin("veitchii", message(() -> Obliqua.read_config(config(model = "fluid1d-relax"))))
        @test occursin("inertial_terms", message(() -> Obliqua.read_config(config(inertial = false))))
        @test occursin("missing `orbit.obliqua.veitchii.gas.cooling`",
                       message(() -> Obliqua.read_config(config(keys = delete!(copy(gas_keys), "cooling")))))
        with(k, v) = config(keys = merge(gas_keys, Dict(k => v)))
        @test occursin("rate >= 0", message(() -> Obliqua.read_config(with("drag", -1.0))))
        @test occursin("x_top", message(() -> Obliqua.read_config(with("x_top", 0.0))))
        @test Obliqua.read_config(config(keys = merge(gas_keys, Dict("x_top" => "profile")))).gas.x_top === :profile

        b = (R = R, M_enc = [M])
        @test Obliqua.gas_setup(nothing, nothing, b) === nothing
        @test occursin("enabled` is false", message(() -> Obliqua.gas_setup(atm, nothing, b)))
        @test occursin("needs the `atmosphere`", message(() -> Obliqua.gas_setup(nothing, c.gas, b)))
        @test occursin("\"T\"", message(() -> Obliqua.gas_setup(merge(atm, Dict("T" => fill(T0, 3))), c.gas, b)))
        gin = merge(c.gas, (cooling = :input,))
        @test occursin("\"cooling\"] is missing", message(() -> Obliqua.gas_setup(atm, gin, b)))
        @test occursin(">= 0", message(() -> Obliqua.gas_setup(merge(atm, Dict("cooling" => fill(-1e-5, length(x)))),
                                                                 gin, b)))
    end

    @testset "the air's load and the Lamb wave" begin
        dk(σ) = tides(σ, config(); atmosphere = atm)[5][1] - tides(σ, config(gas = false))[5][1]
        # static limit: δp_s = ρ_s U at the ground, whose load adds 4πG R ρ_s / (5g) to k (measured 1.0012 of it at
        # 0.1 σ_L); the same air without inertia gave 0.973, and no air 0
        d1 = dk(0.1σL)
        @test abs(real(d1) / load - 1) < 1e-2
        # the Lamb wave: at σ_L the air's part of -Im k is 8.3 times the static load, and above it the response turns
        # over (Re Δk = -0.54 load at 1.5 σ_L); without inertia -Im Δk stayed at 0.10 load and Re Δk at +0.88 load
        @test -imag(dk(σL)) / load > 5
        @test real(dk(1.5σL)) / load < -0.3
        # the cooling profile of the atmosphere reaches the gas law: a constant profile gives the constant rate's k, and
        # twice the rate moves k at σ_L by far more than that rounding
        kc = tides(σL, config(); atmosphere = atm)[5][1]
        kin(rate) = tides(σL, config(keys = merge(gas_keys, Dict("cooling" => "input")));
                          atmosphere = merge(atm, Dict("cooling" => fill(rate, length(x)))))[5][1]
        @test abs(kin(1e-5) - kc) < 1e-12 * abs(kc)
        @test abs(kin(2e-5) - kc) > 1e-5 * abs(kc)
    end

    @testset "the interior's share of the tidal work" begin
        # at σ_L the air takes nearly all the work: the interior heating with enforce_ec (its share of the work) equals
        # the heating as solved, and stays far below the work, which a rescaling to the whole work would give
        rn = tides(σL, config(); atmosphere = atm)
        re = tides(σL, config(ec = true); atmosphere = atm)
        Hn, He = sum(rn[1] .* mass), sum(re[1] .* mass)
        @test re[2] == rn[2]                                     # the tidal work of the same Love number
        @test abs(He / Hn - 1) < 1e-3
        @test He < 0.2 * re[2]
    end
end
