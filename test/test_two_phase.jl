using DelimitedFiles, Test, Obliqua

"""Tidal response of a porous mantle over a liquid core, in SI units."""
function porous_tide(f, φ, logmob, α, Kl; lid=true, shoot=false, scales=false)
    r = lid ? [700e3, 1751.6e3, 1801.6e3, 1821.6e3] : [700e3, 1521.6e3, 1821.6e3]
    ρ = lid ? [3300., 3300., 3000.] : [3300., 3300.]
    ρ[2] = (1-φ)*3300 + φ*f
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
    ω = 4.11e-5
    args = (fill(1e30, N), fill(complex(60e9), N), Ks, Kd, por, biot, k,
            last(r), mc, 7640., complex(0.), complex(200e9))
    opts = (; rho_liq=melt, inertial_terms=lid, visc_l=1., bulk_l=Kl, optimize_scales=scales)
    if shoot
        @assert !lid
        return Obliqua.run_solid1d_mush(ω, ρ, r, args...; opts..., ncalc=4000)[2]
    end
    g = Obliqua.constants.G .* (mc .+ cumsum(4π/3 .* diff(r.^3) .* ρ)) ./ r[2:end].^2
    return Obliqua.run_solid1d_mush_relax(ω, ρ, r, g, args...; opts..., dr_min=100, dr_max=1000)[5]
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
    errors = Matrix{Float64}(undef, size(data, 1), 4)
    for (i, (α, Kl, φ, m, f, kr, ki)) in enumerate(eachrow(data))
        @testset "ρl=$f, φ=$φ, log10 mobility=$m, α=$α, Kl=$Kl GPa" begin
            k = porous_tide(f, φ, m, α, Kl*1e9)
            # LNTools includes the inertia of the melt relative to the grains.
            tol = m == -2 ? 0.03 : 0.01
            @test real(k) ≈ kr rtol=0.005
            @test imag(k) ≈ ki rtol=tol
            errors[i, :] .= (f, m, abs(real(k)/kr - 1), abs(imag(k)/ki - 1))
        end
    end
    if haskey(ENV, "OBLIQUA_PLOT_DIR")
        writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], "errors.csv"), errors, ',')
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
end

@testset "Melt density in a layered mantle" begin
    ρ = [3300., 3100.]
    φ = [0., 0.25]
    args = (ρ, [700e3, 1500e3, 1800e3], fill(1e21,2), fill(1e22,2), fill(6e10,2),
            fill(2e11,2), [2e11,1e11], fill(1e10,2), φ, [0.,1e-4])
    prep(;opts...) = Obliqua.interior.prepare_profiles(args...; opts...)
    @test prep().ρ == ρ
    @test_throws "rho_liq" prep(two_phase=true)
    for bad in (nothing, true, 2800., [3000.], [1.,2.,3.], ["3000","2800"],
                Any[3000.,true], [NaN,2800.], [3000.,Inf], [0.,2800.], [3000.,-1.],
                [3000.,12400.], [3000.,nextfloat(12400.)])
        @test_throws ArgumentError prep(two_phase=true,rho_liq=bad)
    end
    @test isnothing(prep(rho_liq=[NaN, Inf]).ρl)
    @test Obliqua.common.melt_densities(ρ, [0.,1.], ρ) == ρ
    @test_throws ArgumentError Obliqua.common.melt_densities(ρ, [0.,1.], [3300., 3000.])
    for p in (NaN, -Inf, Inf, -eps(), nextfloat(1.0))
        @test_throws ArgumentError Obliqua.common.melt_densities(ρ, [0., p], ρ)
    end
    for f in (2640., 2970., 3300., prevfloat(12400.))
        prf = prep(two_phase=true,rho_liq=[3000., f])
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

@testset "Scale optimisation for a dry layer beneath a mush" begin
    for f in (2640., 3300.)
        x = porous_tide(f, 0.1, -4, 0.99, 1e9)
        y = porous_tide(f, 0.1, -4, 0.99, 1e9; scales=true)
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
        m = Obliqua.common.refine_layers(2, r, ρ, fill(1e20, 2), μ, Ks, Ks/2, kl, ϕ,
                                         [0., 1e-4]; rho_liq=f)
        @test m.ϕ ≈ [ϕ[1], 0.75ϕ[1]+0.25ϕ[2], 0.25ϕ[1]+0.75ϕ[2], ϕ[2]]
        @test m.ρ .- m.ϕ .* m.ρl ≈ (1 .- m.ϕ) .* 3500
        @test Obliqua.common.melt_densities(m.ρ, m.ϕ, m.ρl) == m.ρl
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
    cs = Obliqua.fluid1d_relax.column_spec(ω, [700e3, R], ρ, [1e30], μ, Ks, Kd, α, Kl,
                                            1., ϕ, k, core...; rho_liq=f)
    @test all(==(:solid), cs.types)
    @test all(iszero, cs.ϕ) && all(iszero, cs.α)
    @test all(x -> x ≈ Ku, cs.κs) && cs.κs == cs.κd

    scales(p, bulk) = Obliqua.common.optimize_scales([R], ρ, f, [1.8], μ, bulk, Kl, Kd,
        α, [1.], p, k, ω, 2, [R, cs.M_tot, Obliqua.constants.G])
    @test scales(ϕ, Ks) ≈ scales([0.], [complex(Ku)])
end
