const TIER = :unit

# Tests of the configuration key registry (src/config.jl): the example configurations against the registry,
# defaults, the keys each configuration needs, and the error contract of config_value and check_config.

using Test
using Obliqua

@testset "config keys" begin
    all_opts = Obliqua.open_config(joinpath(RES_DIR, "config", "all_options.toml"))
    test_cfg = Obliqua.open_config(joinpath(TEST_DIR, "test.toml"))

    @testset "example configurations use registered keys only" begin
        @test isempty(Obliqua.unknown_config_keys(all_opts))
        @test isempty(Obliqua.unknown_config_keys(test_cfg))
        # a misspelt key is reported with its path
        cfg = deepcopy(test_cfg)
        cfg["orbit"]["obliqua"]["fluid"]["visc_fluidd"] = 1e8
        @test Obliqua.unknown_config_keys(cfg) == ["orbit.obliqua.fluid.visc_fluidd"]
    end

    @testset "all_options.toml sets every required key, with allowed values" begin
        for k in Obliqua.CONFIG_KEYS
            t = Obliqua.config_table(all_opts, k.section)
            present = t !== nothing && haskey(t, k.name)
            k.default isa Obliqua.Required && @test present
            if present && k.allowed !== nothing
                @test t[k.name] in k.allowed
            end
        end
        # every registry entry is unique
        @test length(Obliqua.CONFIG_INDEX) == length(Obliqua.CONFIG_KEYS)
    end

    @testset "config_value: configured value, default, errors" begin
        cfg = deepcopy(test_cfg)
        @test Obliqua.config_value(cfg, "orbit.obliqua.solid", "dr_min") == 300
        # optional keys absent from test.toml take the registry default
        @test !haskey(cfg["orbit"]["obliqua"]["fluid"], "visc_fluid")
        @test Obliqua.config_value(cfg, "orbit.obliqua.fluid", "visc_fluid") == 1e8
        @test Obliqua.config_value(cfg, "orbit.obliqua", "hansen_tail_tol") == 1e-6
        # a missing required key is a KeyError, also when its whole table is missing
        delete!(cfg["orbit"]["obliqua"], "min_frac")
        @test_throws KeyError Obliqua.config_value(cfg, "orbit.obliqua", "min_frac")
        delete!(cfg["orbit"]["obliqua"], "mushy")
        @test_throws KeyError Obliqua.config_value(cfg, "orbit.obliqua.mushy", "b_width")
        # reading an unregistered key is a programming error
        @test_throws ArgumentError Obliqua.config_value(cfg, "orbit.obliqua", "not_a_key")
    end

    @testset "conditional keys: context, check_config, read_config" begin
        cfg = deepcopy(test_cfg)
        ctx = Obliqua.check_config(cfg)
        # test.toml: solid1d, interp, fluid1d; adaptive spectrum; andrade shear; core moduli from [struct]
        @test ctx.models == ("solid1d", "interp", "fluid1d") && ctx.spectrum == "adaptive"
        @test "andrade" in ctx.materials && ctx.core_props == "core"
        need(name, c) = Obliqua.needed(Obliqua.CONFIG_INDEX[(name[1], name[2])], c)
        @test need(("orbit.obliqua.solid", "ncalc"), ctx)            # solid1d shoots
        @test need(("orbit.obliqua.solid", "dr_min"), ctx)           # solid1d at zero frequency (equilibrium tide)
        @test !need(("orbit.obliqua.solid", "dr_min"), merge(ctx, (models = ("solid0d", "interp", "fluid1d"),)))
        @test need(("orbit.obliqua.fluid", "H_R"), ctx)              # fluid1d
        @test !need(("orbit.obliqua", "N_sigma"), ctx)               # adaptive spectrum
        @test !need(("struct", "core_density"), merge(ctx, (core_props = "mantle",)))
        @test !need(("interior_energetics", "grain_size"), ctx)      # read by the caller's interior functions

        # alpha is needed by the materials with an Andrade term, in shear or bulk, and by no other
        for mat in Obliqua.MATERIALS
            andr = mat in ("andrade", "sundberg-cooper")
            @test need(("orbit.obliqua", "alpha"), merge(ctx, (materials = (mat, "elastic"),))) == andr
            @test need(("orbit.obliqua", "alpha"), merge(ctx, (materials = ("elastic", mat),))) == andr
        end
        # the Kelvin-Voigt keys are optional, with the defaults of the registry
        @test Obliqua.read_config(cfg).kelvin_delta == 0.2 && Obliqua.read_config(cfg).kelvin_eta_ratio == 0.02

        # an unneeded key may be absent: read as nothing, no error
        o = cfg["orbit"]["obliqua"]
        o["module_solid"] = "solid0d"
        delete!(o["solid"], "dr_min"); delete!(o, "N_sigma")
        c = Obliqua.read_config(cfg)
        @test c.dr_min === nothing && c.N_σ === nothing && c.ncalc == 100
        @test c.core_density == cfg["struct"]["core_density"]
        @test length(c.interfaces) == 2 && c.interfaces[1].value == 5e13
        # without a context the same key is a KeyError
        @test_throws KeyError Obliqua.config_value(cfg, "orbit.obliqua.solid", "dr_min")

        # every missing needed key and every disallowed value in one error
        o["module_solid"] = "solid1d-relax"                         # now dr_min is needed
        delete!(o, "interfaces")
        o["material_k"] = "kelvin"
        o["store_3D"] = "false"                                     # string booleans are allowed
        err = try Obliqua.check_config(cfg); nothing catch e; e end
        @test err isa ArgumentError
        @test occursin("orbit.obliqua.solid.dr_min", err.msg) && occursin("orbit.obliqua.interfaces", err.msg)
        @test occursin("\"kelvin\"", err.msg) && !occursin("store_3D", err.msg)
        @test !occursin("ncalc", err.msg)                           # still present, so not reported
        @test_throws ArgumentError Obliqua.read_config(cfg)
    end

    @testset "unknown keys are each reported once, string booleans are read as booleans" begin
        cfg = deepcopy(test_cfg)
        o = cfg["orbit"]["obliqua"]
        o["cap_ln"] = true; o["visc_sus"] = 5e13; o["visc_lus"] = 5e5
        o["solid"]["inertial_terms"] = "false"
        io = IOBuffer()
        c = Base.CoreLogging.with_logger(() -> (Obliqua.read_config(cfg); Obliqua.read_config(cfg)), Base.CoreLogging.SimpleLogger(io))
        log = String(take!(io))
        for k in ("cap_ln", "visc_sus", "visc_lus")
            @test count("unknown key `orbit.obliqua.$k`", log) == 1
        end
        @test occursin("interface from solid to mush", log) && occursin("interface from mush to fluid", log)
        @test c.inertial_terms === false
        # one of the two old viscosities is not enough: the error says what replaces them
        delete!(o, "interfaces"); delete!(o, "visc_lus")
        err = try Obliqua.check_config(cfg); nothing catch e; e end
        @test err isa ArgumentError && occursin("replaces visc_sus and visc_lus", err.msg)
    end

    @testset "phase viscosities of earlier versions become interfaces, with a warning" begin
        # distinct values, so that a swap of the two keys shows
        cfg = deepcopy(test_cfg)
        o = cfg["orbit"]["obliqua"]
        delete!(o, "interfaces"); o["visc_sus"] = 5e13; o["visc_lus"] = 5e5; o["visc_s"] = 1e22
        before = deepcopy(cfg)
        c = @test_logs (:warn, r"visc_sus and visc_lus are deprecated") match_mode=:any min_level=Base.CoreLogging.Warn Obliqua.read_config(cfg)
        @test cfg == before                                          # the caller's configuration is not changed
        @test c.interfaces == Obliqua.read_config(test_cfg).interfaces
        # solid, mush, fluid, and the two values themselves (strict limits: mush)
        r = collect(range(3e6, 6e6; length = 6))
        @test Obliqua.interior.classify_layers(r, c.interfaces; η = [1e20, 5e13, 1e9, 5e5, 1e2]) == [1, 0, 0, 0, 2]
        # infinite values, as PROTEUS sets them for fluid1d-relax: the whole column is fluid
        o["visc_sus"] = o["visc_lus"] = Inf
        ifs = Obliqua.read_config(cfg).interfaces
        @test all(==(2), Obliqua.interior.classify_layers(r, ifs; η = [1e20, 5e13, 1e9, 5e5, 1e2]))
        # interfaces win over old keys
        o["interfaces"] = test_cfg["orbit"]["obliqua"]["interfaces"]
        @test Obliqua.read_config(cfg).interfaces[1].value == 5e13
    end

    @testset "experimental options are blocked, with the message of each key" begin
        # a test list, as EXPERIMENTAL is empty while no option is blocked: two values of module keys, one whole key
        msg = "blocked for this test"
        list = [Obliqua.ExperimentalOption(Obliqua.SEC_OB, "module_solid", ("veitchii",), msg),
                Obliqua.ExperimentalOption(Obliqua.SEC_OB, "module_fluid", ("veitchii",), msg),
                Obliqua.ExperimentalOption(Obliqua.SEC_VE, "grid_tol", nothing, msg)]
        # every entry names a registered key and, for single values, allowed ones (else it would never fire)
        for e in vcat(Obliqua.EXPERIMENTAL, list)
            k = Obliqua.CONFIG_INDEX[(e.section, e.name)]
            @test e.values === nothing || all(in(k.allowed), e.values)
            @test !isempty(e.message)
        end
        # the example configurations set none of the blocked options
        @test Obliqua.check_experimental(all_opts) === nothing && Obliqua.check_experimental(test_cfg) === nothing
        @test Obliqua.check_experimental(test_cfg, list) === nothing

        check_error(cfg) = try Obliqua.check_experimental(cfg, list); nothing catch err; err end
        # each entry on its own is rejected, with its key and its message
        for e in list
            cfg = deepcopy(test_cfg)
            t = cfg
            for p in split(e.section, "."); t = get!(t, p, Dict{String,Any}()); end
            t[e.name] = e.values === nothing ? Obliqua.CONFIG_INDEX[(e.section, e.name)].default : first(e.values)
            err = check_error(cfg)
            @test err isa ArgumentError
            @test occursin("`$(e.section).$(e.name)`", err.msg) && occursin(e.message, err.msg)
            @test count("\n", err.msg) == 1                          # no other key is reported
        end
        # several at once: all in one error; other values of a module key stay allowed
        cfg = deepcopy(test_cfg)
        o = cfg["orbit"]["obliqua"]
        o["module_solid"] = "veitchii"; o["module_fluid"] = "veitchii"
        err = check_error(cfg)
        @test err isa ArgumentError && occursin("module_solid", err.msg) && occursin("module_fluid", err.msg)
        @test !occursin("module_mushy", err.msg)
        o["module_solid"] = "solid1d"; o["module_fluid"] = "fluid0d"
        @test check_error(cfg) === nothing
        # Veitchii and its keys pass read_config
        o["module_solid"] = o["module_mushy"] = o["module_fluid"] = "veitchii"
        o["veitchii"] = Dict{String,Any}("grid_tol" => 1e-3, "profile" => "layers")
        c = Obliqua.read_config(cfg)
        @test c.veitchii.grid_tol ≈ 1e-3 && c.veitchii.profile === :layers
        # Coriolis keys: off by default (n_max then unused), on with n_max at least every forcing degree
        @test c.veitchii.coriolis === :none && c.veitchii.n_max == 0
        o["veitchii"]["coriolis"] = "traditional"; o["veitchii"]["n_max"] = 6
        c = Obliqua.read_config(cfg)
        @test c.veitchii.coriolis === :traditional && c.veitchii.n_max === 6 && !c.veitchii.auto_length
        for bad in (1, 6.5, "6", "Auto")
            o["veitchii"]["n_max"] = bad
            @test_throws ArgumentError Obliqua.read_config(cfg)
        end
        # "auto": chain length per frequency class, n_max the longest rung; unused without the Coriolis force
        o["veitchii"]["n_max"] = "auto"
        c = Obliqua.read_config(cfg)
        @test c.veitchii.auto_length && c.veitchii.n_max == 60 == last(Obliqua.Veitchii.RUNGS)
        o["veitchii"]["coriolis"] = "none"
        c = Obliqua.read_config(cfg)
        @test !c.veitchii.auto_length && c.veitchii.n_max == 0
        o["veitchii"]["coriolis"] = "traditional"
        o["veitchii"]["n_max"] = 6; o["veitchii"]["coriolis"] = "radial"
        @test_throws ArgumentError Obliqua.read_config(cfg)
        # fluid classes: the surface fluid's form chosen per piece and no buried fluid by default
        o["veitchii"]["coriolis"] = "none"
        c = Obliqua.read_config(cfg)
        @test c.veitchii.fluid_class === :auto && c.veitchii.buried_class === :off
        o["veitchii"]["fluid_class"] = "inviscid"; o["veitchii"]["buried_class"] = "inviscid"
        c = Obliqua.read_config(cfg)
        @test c.veitchii.fluid_class === :inviscid && c.veitchii.buried_class === :inviscid
        o["veitchii"]["fluid_class"] = "fluid"; o["veitchii"]["buried_class"] = "auto"
        c = Obliqua.read_config(cfg)
        @test c.veitchii.fluid_class === :fluid && c.veitchii.buried_class === :auto
        for (key, bad) in (("fluid_class", "off"), ("fluid_class", "mush"), ("buried_class", "solid"))
            o["veitchii"][key] = bad
            @test_throws ArgumentError Obliqua.read_config(cfg)
            o["veitchii"][key] = "inviscid"
        end
        # Veitchii needs `core` with core_props = "core", not with "mantle" (the seed sphere), which solid1d still needs
        core, props = pop!(o["solid"], "core"), o["solid"]["core_props"]
        nocore() = (e = try Obliqua.read_config(cfg); nothing catch x; x end;
                    e isa ArgumentError && occursin("orbit.obliqua.solid.core`", e.msg))
        o["solid"]["core_props"] = "core"
        @test nocore()
        o["solid"]["core_props"] = "mantle"
        @test Obliqua.read_config(cfg).core === nothing
        o["module_solid"] = "solid1d"
        @test nocore()
        o["module_solid"] = "veitchii"; o["solid"]["core"] = core; o["solid"]["core_props"] = props
        # Coriolis per region: region labels, none by default
        @test Obliqua.read_config(cfg).veitchii.coriolis_off == Symbol[]
        o["veitchii"]["coriolis_off"] = ["buried_fluid", "solid", "buried_fluid"]
        @test Obliqua.read_config(cfg).veitchii.coriolis_off == [:buried_fluid, :solid]
        for bad in (["core"], ["fluid"], [[1.221e6, 3.48e6]], "buried_fluid", [1])
            o["veitchii"]["coriolis_off"] = bad
            @test_throws ArgumentError Obliqua.read_config(cfg)
        end
        delete!(o["veitchii"], "coriolis_off")
    end
end
