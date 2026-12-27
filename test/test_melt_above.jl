# Tests of a melt above a solid (models/melt_above.jl and the stacking in segments.jl): the solid carries the pressure
# of the melt and its surface moves, against the exact solution for a homogeneous solid below a uniform melt.

using Test
using Obliqua
using Test.Random: Xoshiro
using DelimitedFiles: writedlm

"""
Exact solution: homogeneous incompressible Maxwell solid (4500 kg/m3 in most rows) of radius a below a uniform melt up to
R = 6400 km, with the friction rate sR on the horizontal flow; no inertia of the solid. Both heats in units of -Im k.
Columns: n, a [m], density of solid and melt [kg/m3], shear modulus [Pa], viscosity [Pa s], frequency [rad/s], friction
rate [1/s], Re k, Im k, heat of the melt, heat of the solid.
"""
const MELT_CASES = [
    (2, 6399360.0, 4500., 4000., 6e10, 1e18, 1e-5,    0.,   1.5986276478e+00, -1.5808532013e-05,  0.0000000000e+00,  1.5808532013e-05),
    (2, 6080000.0, 4500., 4000., 6e10, 1e18, 1e-5,    0.,   1.2066627405e+00, -1.2637204767e-04,  0.0000000000e+00,  1.2637204767e-04),
    (2, 3840000.0, 4500., 3600., 6e10, 1e18, 1e-5,    0.,   1.3252118573e+00, -1.9525496539e-05,  0.0000000000e+00,  1.9525496539e-05),
    (3, 5120000.0, 4500., 4000., 6e10, 1e17, 1e-4,    0.,   6.8019397861e-01, -6.1621544929e-06,  0.0000000000e+00,  6.1621544929e-06),
    (2, 6336000.0, 4500., 4000., 6e10, 1e18, 1e-5,    1e-4, 1.1824435469e+00, -2.7935407427e-02,  2.7773491369e-02,  1.6191605863e-04),
    (2, 5760000.0, 4500., 4000., 6e10, 1e18, 1e-5,    1e-4, 1.2384688740e+00, -3.4220840668e-03,  3.3309501772e-03,  9.1133889625e-05),
    (2, 3968000.0, 4500., 3600., 6e10, 1e18, 1e-5,    1e-4, 1.3099789193e+00, -1.2308669457e-03,  1.2068289919e-03,  2.4037953794e-05),
    (2, 5120000.0, 4500., 4300., 6e10, 1e15, 1e-5,    1e-5, 1.4187495786e+00, -8.3499176502e-03,  2.2129343161e-04,  8.1286242186e-03),
    (4, 5440000.0, 4500., 3000., 1e11, 1e16, 3e-5,    1e-4, 3.4536962260e-01, -1.3072398858e-03,  4.0149825219e-04,  9.0574163359e-04),
    (2, 5760000.0, 4500., 4000., 6e10, 1e18, -1e-5,   1e-4, 1.2384688740e+00,  3.4220840668e-03, -3.3309501772e-03, -9.1133889625e-05),
    (2, 5760000.0, 4500., 4499., 6e10, 1e18, 1e-6,    1e-6, 1.4993977691e+00, -4.9692558873e-06,  4.9639334341e-06,  5.3224531293e-09),
    (2, 4480000.0, 3300., 3000., 6e10, 1e19, 2.66e-6, 1e-5, 1.3827900598e+00, -5.8021824879e-05,  5.5290328897e-05,  2.7314959816e-06),
]

const MA = Obliqua.melt_above

"""Write the rows for a validation plot (test/melt_plots.py) if the environment variable OBLIQUA_PLOT_DIR gives a folder."""
plot_table(name, rows) = haskey(ENV, "OBLIQUA_PLOT_DIR") && writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], name), rows, ',')

const RP = 6.4e6                                    # planet radius of these tests [m]

maxwell(μ, η, σ) = μ * im * σ * η / (μ + im * σ * η)

"""Love numbers (k, h, k', h') of a homogeneous incompressible sphere of radius `a`, density `ρ` and rigidity `μ`."""
function sphere(n, a, ρ, μ)
    k, k_L, h, h_L = Obliqua.solid0d.compute_solid_lovenumbers(complex(μ), 4π / 3 * ρ * a^3, a, n)
    return ComplexF64.((k, h, k_L, h_L))
end

"""Melt layers on a solid of radius `r[1]` and mean density `ρs`, the lowest `n_frozen` of them a frozen mush."""
function melt_on(ρs, r, ρ; n_frozen=0, R=r[end])
    return (r = Float64.(r), ρ = Float64.(ρ), frozen = eachindex(ρ) .<= n_frozen, g = 4π / 3 * Obliqua.G * ρs * r[1], R = R)
end

heats(x) = (-imag(x.solid), -imag(x.melt))

"""
    pair_run(labels, r, ρ, μ, η, σ; n, σR, solid, mush, fluid, core, kw...) -> NamedTuple

One mode of degree `n` at the frequency `σ` through `run_tides`, for layers labelled s (solid), m (mush) and f (melt)
with the boundaries `r` [m], densities `ρ` [kg/m3], Maxwell solids of shear modulus `μ` [Pa] and viscosity `η` [Pa s]
(above `solid_from`), and the bulk viscosity `ζ` [Pa s] for a bulk modulus that is not elastic.
Returns the Love number `k`, the heat of each layer in units of -Im k, `heat`, the parts of the segments in k, `parts`,
their own load Love numbers, `loads`, and the heating maps, `maps`.
"""
function pair_run(labels, r, ρ, μ, η, σ; n=2, σR=1e-4, solid="solid0d", mush="none", fluid="fluid0d", core=ρ[1],
                  enforce=false, ζ=1e30, material_k="elastic", solid_from=5e13, options...)
    cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
    ob = cfg["orbit"]["obliqua"]
    ob["module_solid"], ob["module_mushy"], ob["module_fluid"] = solid, mush, fluid
    ob["material_mu"], ob["enforce_ec"], ob["min_frac"] = "maxwell", enforce, 1e-6
    ob["material_k"], ob["interfaces"][1]["value"] = material_k, solid_from
    m = 2 + isodd(n)                                # n + m odd has no forcing without obliquity
    ob["n"], ob["m"] = [n], [m]
    ob["s_min"] = ob["s_max"] = m - Int(sign(σ))    # frequency (m - s) ω
    ob["fluid"]["sigma_R"], ob["fluid"]["sigma_R_inf"] = σR, σR / 10
    for (key, value) in options
        table = key in (:sigma_R_inf, :sigma_R_prf, :H_R) ? ob["fluid"] : ob["solid"]
        table[String(key)] = value
    end
    cfg["struct"]["core_density"] = core
    N, ω = length(ρ), abs(σ)
    melt, mushy = [l == 'f' for l in labels], [l == 'm' for l in labels]
    visc = [l == 'f' ? 1. : l == 'm' ? min(η, 1e10) : η for l in labels]
    porosity = melt .+ (occursin("mush", mush) ? 0.2 : 0.) .* mushy
    ρl = [p == 1 ? x : 0.95x for (p, x) in zip(porosity, ρ)]
    return mktempdir() do dir
        cfg["params"]["out"]["path"] = dir
        H, P, _, freq, k = Obliqua.run_tides(ω, ω, 0.1, 1.5e10, 1.99e30, ρ, ρl, r, visc, fill(ζ, N), μ .* ones(N),
            fill(1.5e11, N), [0 < p < 1 ? 1.2e11 : 1.5e11 for p in porosity], fill(1e10, N), porosity, 1e-9 .* mushy, cfg)
        @assert only(freq) ≈ σ
        data = Obliqua.NCDataset(joinpath(dir, "0_obliqua.nc")) do ds
            segments(name) = complex.(ds[name][1, :, 1], ds[name][1, :, 2])
            (parts = segments("knms_T"), loads = segments("knms_L"),
             maps = [ds["P_T_s_glb_" * c][1, 1, 1, :] for c in ("μ", "κ", "l", "f", "d")])
        end
        (k = only(k), heat = H .* ρ .* diff(r .^ 3) .* (4π / 3) ./ P .* -imag(only(k)), data...)
    end
end

"""Love number and the heat of the solid and of the melt for a homogeneous Maxwell solid below a uniform melt, `pair_run`."""
function two_layers(n, a, ρs, ρm, μ, η, σ, σR)
    r = vcat(range(0.2a, a, length=5), range(a, RP, length=9)[2:end])           # core and solid of one material
    x = pair_run("ssss" * "f"^8, r, [fill(ρs, 4); fill(ρm, 8)], μ, η, σ; n=n, σR=σR)
    return x.k, sum(x.heat[1:4]), sum(x.heat[5:end])
end

@testset "Homogeneous solid below a uniform melt" begin
    for (i, (n, a, ρs, ρm, μ, η, σ, σR, k_re, k_im, melt, solid)) in enumerate(MELT_CASES)
        @testset "case $i" begin
            k, h_solid, h_melt = two_layers(n, a, ρs, ρm, μ, η, σ, σR)
            @test real(k) ≈ k_re rtol=1e-6
            @test imag(k) ≈ k_im rtol=1e-6
            @test h_solid ≈ solid rtol=1e-6
            @test h_melt ≈ melt rtol=1e-6 atol=1e-6 * abs(k_im)
        end
    end
end

@testset "A melt of the density of the solid hides its floor" begin
    # static limit: the pressure of the melt balances the tide on the solid, so the solid keeps its shape
    k, solid, _ = two_layers(2, 4.48e6, 4500., 4500., 6e10, 1e18, 1e-9, 0.)
    k0, alone, _ = two_layers(2, 4.48e6, 4500., 4000., 6e10, 1e18, 1e-9, 0.)
    @test real(k) ≈ 1.5 rtol=1e-6
    @test alone > 0 && abs(solid) < 1e-6 * alone
end

# ---- the coupled solution, melt_above.couple --------------------------------------------------------------------------

"""
    uniform_melt(n, a, R, N, ρs, ρ, σ, σR; tide=1, load=0) -> (k, h, solid, melt)

Closed form for one uniform melt of any depth on a solid with the Love numbers `N` and the mean density `ρs`, for a tide
and a thin load on its surface. `h` is the gravity times the relief of the surface.
"""
function uniform_melt(n, a, R, N, ρs, ρ, σ, σR; tide=1., load=0.)
    k, h, k_L, h_L = N
    q, c, G4 = a / R, 4π * Obliqua.G / (2n + 1), 4π / 3 * Obliqua.G
    g_a = G4 * ρs * a
    g_R = g_a * q^2 + G4 * ρ * (R^3 - a^3) / R^2
    za, zR = c * a * ρ / g_a, c * R * ρ / g_R
    w, κ, l = -σ^2 + im * σ * σR, sqrt(0.25 + n * (n + 1) * σ / (σ - im * σR)), log(R / a)
    u, ct, sh = w * R / (n * (n + 1)), κ / tanh(κ * l), κ / sinh(κ * l)
    # pressure potential χ at the surface and at the floor for unit g times relief of surface (T) and floor (S)
    top_T, top_S = u * (ct + 0.5) / g_R, -u * q^1.5 * sh / g_a
    low_T, low_S = u * sh / sqrt(q) / g_R, -u * q * (ct - 0.5) / g_a
    M = [1+za*h                                    1+za*h_L                                       -q^n*zR
         -za*(1+k-h-low_S*h)                       1-za*(1+k_L-h_L-low_S*h_L)                     za*low_T
         -q^(n+1)*(k-za*h)+top_S*h                 -q^(n+1)*(k_L-za*h_L)+top_S*h_L                1-zR+top_T]
    E, L, T = M \ [q^n * (tide + load), 0, tide + load - load / zR]
    S = h * E + h_L * L
    χ_R, χ_a = top_T * T + top_S * S, low_T * T + low_S * S
    solid = -q * imag(conj(E + L) * (k * E + k_L * L) - conj(L) * S)
    # friction: integral of |χ|^2 dr, χ r^(1/2) between its two end values
    χ(z) = exp(-z / 2) * (χ_R * sinh(κ * (z + l)) - sqrt(q) * χ_a * sinh(κ * z)) / sinh(κ * l)
    steps = 2000
    simpson = sum((i in (0, steps) ? 1 : isodd(i) ? 4 : 2) * abs2(χ(-l * i / steps)) * R * exp(-l * i / steps) for i in 0:steps)
    melt = c * n * (n + 1) * ρ * σ * σR / (R * abs2(w)) * simpson * l / 3steps
    return (k = T + χ_R + load / zR - tide - load, h = T, solid = solid, melt = melt)
end

@testset "Uniform melt of any depth, with and without friction" begin
    for n in (2, 3), depth in (1e-4, 1e-2, 0.1, 0.4), ratio in (0.7, 0.9, 0.98), σR in (0., 1e-5, 1e-4, 1e-3), σ in (1e-5, -1e-4)
        a, ρs = (1 - depth) * RP, 4500.
        N = sphere(n, a, ρs, maxwell(6e10, 1e18, σ))
        reference = uniform_melt(n, a, RP, N, ρs, ratio * ρs, σ, σR)
        for layers in (1, 7)
            x = MA.couple(N, melt_on(ρs, range(a, RP, length=layers + 1), fill(ratio * ρs, layers)), σ, σR, n)
            solid, melt = heats(x)
            @test x.solid + x.melt ≈ reference.k rtol=1e-9
            @test solid ≈ reference.solid rtol=1e-7
            @test melt ≈ reference.melt rtol=1e-7
            @test solid + melt ≈ -imag(reference.k) rtol=1e-6
        end
    end
end

# Melts of several densities on a homogeneous solid (4500 kg/m3, 60 GPa, 1e18 Pa s), from one linear system for the
# pressures and the reliefs of all boundaries. Columns: n, σ, boundaries over R, densities, frozen layers, σR, Re k, Im k,
# heat of the solid, heat of the melt.
const LAYERED_CASES = [
    (2, 1e-5, [0.9, 0.95, 1], [4000., 3920.], 0, 1e-6, 1.232708946531e+00, -1.245258914643e-04, 9.109178284325e-05, 3.343410862109e-05),
    (3, 1e-4, [0.7, 0.85, 1], [4100., 3280.], 0, 1e-3, 6.316679029157e-01, -2.708945735425e-02, 2.066503501109e-07, 2.708925070390e-02),
    (2, 1e-4, [0.6, 0.72, 0.9, 1], [4200., 3900., 3550.], 0, 1e-5, 1.364839936945e+00, -1.275599134659e-03, 2.157712965446e-07, 1.275383363362e-03),
    (3, 1e-5, [0.83, 0.88, 0.92, 1], [4250., 4100., 3500.], 0, 1e-3, 6.552676880493e-01, -4.729242174823e-03, 2.596000969396e-06, 4.726646173853e-03),
    (2, -1e-5, [0.75, 0.78, 0.85, 1], [4210., 4000., 3400.], 0, 1e-4, 1.268342154588e+00, 1.825946901422e-03, -1.112083543584e-05, -1.814826065986e-03),
    (4, 1e-4, [0.55, 0.8, 1], [4300., 3800.], 0, 1e-5, 4.614558636958e-01, -8.614188783668e-05, 4.763805961688e-10, 8.614141145608e-05),
    (2, 1e-5, [0.8, 0.85, 1], [4300., 3800.], 1, 1e-4, 1.198130872819e+00, -2.327285606941e-03, 8.972738566737e-05, 2.237558221274e-03),
    (3, 2e-5, [0.7, 0.74, 0.78, 0.9, 1], [4400., 4200., 3900., 3700.], 2, 1e-4, 6.622648249022e-01, -7.408607415157e-04, 1.299850113740e-06, 7.395608914019e-04),
]

@testset "Melt in layers of different density, with a frozen mush" begin
    for (n, σ, r, ρ, n_frozen, σR, k_re, k_im, solid, melt) in LAYERED_CASES
        N = sphere(n, r[1] * RP, 4500., maxwell(6e10, 1e18, σ))
        x = MA.couple(N, melt_on(4500., r .* RP, ρ; n_frozen=n_frozen), σ, σR, n)
        @test x.solid + x.melt ≈ complex(k_re, k_im) rtol=1e-10
        @test collect(heats(x)) ≈ [solid, melt] rtol=1e-8
        @test heats(x)[1] ≈ solid rtol=1e-8
    end
end

@testset "Limits of the coupled solution" begin
    σ, σR, μ = 1e-5, 1e-4, maxwell(6e10, 1e18, 1e-5)
    for n in (2, 3), a in (0.6RP, 0.95RP)
        N = sphere(n, a, 4500., μ)
        # a melt without mass: the solid alone, seen from R
        x = MA.couple(N, melt_on(4500., [a, RP], [1e-7]), σ, σR, n)
        @test x.solid + x.melt ≈ N[1] * (a / RP)^(2n + 1) rtol=1e-6
        @test heats(x)[1] ≈ -imag(N[1]) * (a / RP)^(2n + 1) rtol=1e-6
        @test x.E ≈ (a / RP)^n rtol=1e-6
        # a rigid solid: the melt alone, and no heat in the solid
        x = MA.couple(ntuple(_ -> complex(0.), 4), melt_on(4500., [a, RP], [4000.]), σ, σR, n)
        @test x.melt ≈ uniform_melt(n, a, RP, (0, 0, 0, 0), 4500., 4000., σ, σR).k rtol=1e-9
        @test iszero(x.solid)
        # a surface below the planet radius, as below a solid lid: the same as a layer of almost no density on top
        b = 0.97RP
        x = MA.couple(N, melt_on(4500., [a, b], [4000.]; R=RP), σ, σR, n)
        y = MA.couple(N, melt_on(4500., [a, b, RP], [4000., 1e-6]), σ, σR, n)
        @test x.solid ≈ y.solid rtol=1e-6
        @test x.melt ≈ y.melt rtol=1e-6
        @test x.E ≈ y.E rtol=1e-6
        @test x.L ≈ y.L rtol=1e-6
        # negative frequency: complex conjugate
        N_minus = sphere(n, a, 4500., maxwell(6e10, 1e18, -σ))
        x, y = (MA.couple(M, melt_on(4500., [a, RP], [4000.]), s, σR, n) for (M, s) in ((N, σ), (N_minus, -σ)))
        @test x.solid ≈ conj(y.solid) && x.melt ≈ conj(y.melt)
    end
    # an elastic solid has no heat, exactly
    x = MA.couple(sphere(2, 0.8RP, 4500., 6e10), melt_on(4500., [0.8RP, RP], [4000.]), σ, σR, 2)
    @test iszero(imag(x.solid)) && heats(x)[2] > 0
end

@testset "Part of the melt counted with the solid below it" begin
    # uniform melt cut at b: solid and lower part give the four Love numbers of the floor of the upper part. This floor is
    # fluid, and the force 1 + k - h on the upper part is small.
    for n in (2, 3), (σ, σR) in ((1e-5, 1e-4), (1e-6, 1e-5), (-1e-4, 1e-4)), a in (0.5RP, 0.9RP), ρ in (3500., 4450.)
        ρs, b = 4500., (a + RP) / 2
        N = sphere(n, a, ρs, maxwell(6e10, 1e17, σ))
        tide = uniform_melt(n, a, b, N, ρs, ρ, σ, σR)
        load = uniform_melt(n, a, b, N, ρs, ρ, σ, σR; tide=0., load=1.)
        floor_numbers = ComplexF64.((tide.k, tide.h, load.k, load.h))
        @test load.k ≈ tide.k - tide.h rtol=1e-9
        @test abs(1 + tide.k - tide.h) < 0.3
        mean_ρ = (ρs * a^3 + ρ * (b^3 - a^3)) / b^3
        x = MA.couple(floor_numbers, melt_on(mean_ρ, [b, RP], [ρ]), σ, σR, n)
        whole = MA.couple(N, melt_on(ρs, [a, b, RP], [ρ, ρ]), σ, σR, n)
        @test x.solid + x.melt ≈ whole.solid + whole.melt rtol=1e-9
        @test sum(heats(x)) ≈ sum(heats(whole)) rtol=1e-7
        @test abs(heats(x)[1]) > abs(heats(whole)[1])
    end
end

@testset "Uniform melt from a thin layer to a deep ocean" begin
    # rows: 0 for run_tides or 1 for the closed form, friction rate, density ratio, a/R, Re k, heat of the solid and the melt
    σ, rows = 1e-5, Vector{Float64}[]
    for σR in (0., 1e-5, 1e-4, 1e-3), ratio in (0.7, 0.9, 0.98)
        exact(a) = uniform_melt(2, a * RP, RP, sphere(2, a * RP, 4500., maxwell(6e10, 1e18, σ)), 4500., ratio * 4500., σ, σR)
        for a in (0.6, 0.8, 0.9, 0.96, 0.99, 0.997, 0.999, 0.9999)
            k, solid, melt = two_layers(2, a * RP, 4500., ratio * 4500., 6e10, 1e18, σ, σR)
            x = exact(a)
            @test k ≈ x.k rtol=1e-6
            @test imag(k) ≈ imag(x.k) rtol=1e-5
            @test solid ≈ x.solid rtol=1e-5
            @test melt ≈ x.melt rtol=1e-5 atol=1e-6 * x.solid
            push!(rows, [0, σR, ratio, a, real(k), solid, melt])
        end
        for a in 1 .- 10 .^ range(-4, log10(0.4), length=25)
            x = exact(a)
            push!(rows, [1, σR, ratio, a, real(x.k), x.solid, x.melt])
        end
    end
    plot_table("depth.csv", rows)
end

@testset "Static tide of a body with a surface ocean (Beuthe 2015)" begin
    # Beuthe (2015, Icarus 248, 109), Eqs 118 to 121: incompressible mantle of radius y R below an ocean of ξ times the
    # mean density; h2 at the surface and the relief of the mantle h_m, for the rigidity m = μ / (ρ g R)
    R, ρ_mean = 1560.8e3, 3013.
    g = 4π / 3 * Obliqua.G * ρ_mean * R
    function closed_form(y, ξ, m)
        A = 5 / 19 * (1 - ξ) * (2 + 3y^5 - (2 - 5y^3 + 3y^5) * ξ)
        B = 1 / 19 * (1 - ξ) * (10 - (16 - 25y^3 + 9y^5) * ξ + 3 * (2 - 5y^3 + 3y^5) * ξ^2)
        D = B + (5 - 3ξ) * y^4 * m
        return (A + 5y^4 * m) / D, 25 / 19 * y^4 * (1 - ξ) / D
    end
    function solve(y, ξ, μ)
        a, ρ = y * R, ξ * ρ_mean
        ρs = (ρ_mean - ρ) / y^3 + ρ
        N = sphere(2, a, ρs, μ)
        melt = melt_on(ρs, [a, R], [ρ])
        x = MA.couple(N, melt, 0., 0., 2)
        return 1 + x.solid + x.melt, (N[2] * x.E + N[4] * x.L) * g / melt.g
    end
    for y in (0.3, 0.6, 0.89, 0.999), ξ in (0.05, 0.33, 0.8), μ in (0., 1e8, 4e9, 4e10, 1e13)
        h, h_m = solve(y, ξ, μ)
        expected = closed_form(y, ξ, μ / (ρ_mean * g * R))
        @test real(h) ≈ expected[1] rtol=1e-9
        @test real(h_m) ≈ expected[2] rtol=1e-9
    end
    rigidity = 10 .^ range(8.5, 11.5, length=61)
    plot_table("beuthe.csv", [[μ, real.(solve(0.89, 0.33, μ))..., closed_form(0.89, 0.33, μ / (ρ_mean * g * R))...] for μ in rigidity])
    # printed in section 4.5 for 40 and 4 GPa: relief of the mantle over that of the surface, 2.6 and 21 per cent, and h2
    # above that of a rigid mantle, 1.2 and 10 per cent
    for (μ, relief, excess, digit) in ((4e10, 2.6, 1.2, 0.05), (4e9, 21., 10., 0.5))
        h, h_m = real.(solve(0.89, 0.33, μ))
        @test 100h_m / h ≈ relief atol=digit
        @test 100 * (h / (5 / (5 - 3 * 0.33)) - 1) ≈ excess atol=digit
    end
end

@testset "Frozen mush at zero frequency" begin
    # the equilibrium tide: a mush without a model takes part in it like the melt
    N, r, ρ = sphere(2, 0.8RP, 4500., 6e10), [0.8, 0.85, 1] .* RP, [4300., 3800.]
    x, y = (MA.couple(N, melt_on(4500., r, ρ; n_frozen), 0., 1e-4, 2) for n_frozen in (0, 1))
    @test x.melt ≈ y.melt rtol=1e-12
    @test all(iszero, (heats(x)..., heats(y)...))
    # a frequency below 1e-18 rad/s is zero: its square would be 0 too
    @test MA.couple(N, melt_on(4500., r, ρ), 1e-200, 1e-4, 2) == x
end

@testset "Static melt of the density of a relaxed solid" begin
    # the floor cannot be seen: two of the unknowns are not unique, the Love number is that of the homogeneous body
    for n in (2, 3), ρs in (4000., 4500.), lighter in (0., 1e-6, 1.), a in range(0.05RP, 0.97RP, length=60)
        x = MA.couple(sphere(n, a, ρs, 0.), melt_on(ρs, [a, RP], [ρs - lighter]), 0., 1e-4, n)
        @test real(x.solid + x.melt) ≈ 3 / (2 * (n - 1)) rtol=(lighter == 1. ? 1e-3 : 1e-8)
        @test all(iszero, heats(x))
    end
end

@testset "Density at the floor of the melt" begin
    # melt with a slope of density over a soft solid: the result must not depend on the number of layers
    ρ_melt(r) = 4480. - 900. * (r - 0.8RP) / 0.2RP
    N = sphere(2, 0.8RP, 4500., maxwell(6e10, 1e13, 1e-5))
    function solve(layers; floor=true)
        r = collect(range(0.8RP, RP, length=layers + 1))
        ρ = ρ_melt.((r[1:end-1] .+ r[2:end]) ./ 2)
        x = MA.couple(N, melt_on(4500., (floor ? MA.with_floor(r, ρ) : (r, ρ))...), 1e-5, 1e-4, 2)
        return x.solid + x.melt, heats(x)...
    end
    fine = solve(480)
    for layers in (10, 30)
        k, solid, melt = solve(layers)
        @test k ≈ fine[1] rtol=2e-4
        @test solid ≈ fine[2] rtol=5e-3
        @test melt ≈ fine[3] rtol=5e-3
    end
    @test abs(solve(10; floor=false)[2] / fine[2] - 1) > 0.05       # without it the heat of the solid is off
    r, ρ = MA.with_floor([1., 3., 4.], [10., 7.])
    @test r ≈ [1, 1 + 2e-6, 3, 4] && ρ ≈ [12, 10, 7]
    @test MA.with_floor([1., 3.], [10.]) == ([1., 3.], [10.])
    # only the 2 lowest pairs count: the melt above them can be uniform
    @test first(MA.with_floor([1., 3., 4., 5., 6.], [10., 7., 5., 5.])[2]) ≈ 12
    # a density step just above the lowest layer: the slope of the layers above it; no slope without a density that
    # falls with height
    @test MA.with_floor([1., 2., 3., 4.], [10., 7., 6.8])[2] ≈ [10.1, 10, 7, 6.8]
    @test MA.with_floor([1., 2., 3., 4.], [10., 9.8, 7.])[2] ≈ [10.1, 10, 9.8, 7]
    for ρ in ([10., 11., 7.], [10., 9., 12.], [10., 30.], [10., 10.])
        r = collect(1.:length(ρ)+1)
        @test MA.with_floor(r, ρ) == (r, ρ)
    end
end

@testset "Random columns" begin
    # log distances from every limit, both signs of the frequency: no negative heat, no NaN, no error
    rng = Xoshiro(7)
    decade(low, high) = 10^(low + (high - low) * rand(rng))
    for i in 1:3000
        n, layers = rand(rng, 2:5), rand(rng, 1:39)
        R = decade(5.5, 7.5)
        a, ρs = R * (1 - decade(-5, -0.05)), decade(3, 4.2)
        σ, σR = decade(-8, -3) * rand(rng, (-1, 1)), i % 5 == 0 ? 0. : decade(-10, 2)
        lowest = ρs * (1 - decade(-6, -0.1) * rand(rng, (1, 1, -1)))
        ρ = lowest .* sort(0.8 .+ 0.2 .* rand(rng, layers), rev=true)
        N = sphere(n, a, ρs, maxwell(decade(7, 13), decade(10, 24), σ))
        x = MA.couple(N, melt_on(ρs, range(a, R, length=layers + 1), ρ; n_frozen=i % 3 == 0 ? layers ÷ 3 : 0), σ, σR, n)
        solid, melt = heats(x) .* sign(σ)
        @test isfinite(x.solid + x.melt) && solid >= 0 && melt >= 0
    end
end

@testset "Wrong Love numbers of the solid" begin
    good = sphere(2, 0.8RP, 4500., maxwell(6e10, 1e18, 1e-5))
    k, h, k_L, h_L = good
    melt = melt_on(4500., [0.8RP, RP], [4000.])
    solve(N; n=2) = MA.couple(ComplexF64.(N), melt, 1e-5, 1e-4, n; advice="do this")
    @test collect(heats(solve(good))) ≈ collect(heats(solve((k, h, k_L * (1 + 1e-4), h_L)))) rtol=1e-2
    @test_throws "break k' = k - h at 1.0e-5 rad/s: do this" solve((k, h, 1.02k_L, h_L))
    # an error of k' that the potential hardly shows, and the heat does
    @test_throws "break k' = k - h at 1.0e-5 rad/s: do this" solve((k, h, k_L + 1e-3im, h_L))
    @test_throws "are not finite at 1.0e-5 rad/s: do this" solve((k, h, NaN, h_L))
    @test_throws "give energy to the tide at 1.0e-5 rad/s: do this" solve(conj.(good))
    @test_throws "give energy to the tide" solve((conj(k), 1e6 * conj(h), conj(k) - 1e6 * conj(h), 1e6 * conj(h_L)))
    # a melt of one layer from near the centre to the surface is too thick for the friction integral of a high degree
    @test_throws "is not the tidal work" MA.couple(sphere(12, 0.01RP, 4500., 6e10), melt_on(4500., [0.01RP, RP], [4000.]), 1e-5, 1e-4, 12)
    @test_throws "n >= 2" solve(good; n=1)
    for σR in (-1e-4, NaN, Inf)
        @test_throws "friction rate" MA.couple(good, melt, 1e-5, σR, 2)
    end
    # a floor that yields to any load carries none: k' has no effect
    @test solve((k, h, 1.1k_L, 1e6 * h_L)).solid ≈ solve((k, h, k_L, 1e6 * h_L)).solid rtol=1e-2
    # a negative heat below the error of a 1D solver is zero
    x = solve(complex.(real.(good), -1e-3 .* imag.(good)))
    @test iszero(heats(x)[1]) && heats(x)[2] > 0
end

@testset "Limits of the checks of the solid" begin
    # one input just inside each limit runs, one just outside stops
    σ, melt = 1e-5, melt_on(4500., [0.8RP, RP], [4000.])
    elastic, soft = sphere(2, 0.8RP, 4500., 6e10), sphere(2, 0.8RP, 4500., maxwell(6e10, 1e16, σ))
    wrong_load(N, δ) = (N[1], N[2], N[3] + δ, N[4])
    solve(N; σR=1e-4) = MA.couple(ComplexF64.(N), melt, σ, σR, 2)
    work(N, x) = 0.8 * sum(abs, (abs2(x.E + x.L), abs2(x.E + x.L) - abs2(x.E), abs2(x.L)) .* (N[1], N[2], N[4]))
    x, y = solve(elastic), solve(soft)

    @testset "potential at the floor, no friction and no heat that shows the error" begin
        z = solve(elastic; σR=0.)
        δ = 1e-3 * (abs(z.E) + abs(z.L)) / abs(z.L)
        @test all(iszero, heats(solve(wrong_load(elastic, 0.9δ); σR=0.)))
        @test_throws "break k' = k - h" solve(wrong_load(elastic, 1.1δ); σR=0.)
    end

    @testset "heat of the solid, viscosity $η Pa s" for η in (1e16, 3e14)
        # at 3e14 Pa s the two forces are out of phase: the size of their product is 1.15 times its real part
        N = sphere(2, 0.8RP, 4500., maxwell(6e10, η, σ))
        z = solve(N)
        δ = im * (1e-2 * sum(heats(z)) + 1e-6 * work(N, z)) / (0.8 * abs(real(conj(z.E + z.L) * z.L)))
        @test sum(heats(solve(wrong_load(N, 0.95δ)))) ≈ sum(heats(z)) rtol=0.02
        @test_throws "break k' = k - h" solve(wrong_load(N, 1.05δ))
    end

    @testset "heat of a stiff solid without friction, below the round-off of the work" begin
        stiff = sphere(2, 0.8RP, 4500., maxwell(6e10, 1e24, σ))
        z = solve(stiff; σR=0.)
        δ = 1e-6im * work(stiff, z) / (0.8 * abs(real(conj(z.E + z.L) * z.L)))
        @test sum(heats(solve(wrong_load(stiff, 0.9δ); σR=0.))) == sum(heats(z)) < 1e-8
        @test_throws "break k' = k - h" solve(wrong_load(stiff, 1.1δ); σR=0.)
    end

    @testset "elastic solid with k' off by $δ, as with coarse cells" for δ in (-1e-4, 1e-4)
        z = solve(wrong_load(elastic, δ))
        @test iszero(heats(z)[1])
        @test heats(z)[2] ≈ heats(x)[2] rtol=1e-2
        @test heats(solve(wrong_load(elastic .+ 1e-12im, δ)))[2] ≈ heats(x)[2] rtol=1e-2
    end

    @testset "negative heat" begin
        gives(f) = complex.(real.(soft), -f .* imag.(soft))
        limit = 1e-6 * work(soft, y) / heats(y)[1]
        @test iszero(heats(solve(gives(0.8limit)))[1])
        @test_throws "give energy to the tide" solve(gives(1.3limit))
    end

    @testset "sum of the heats" begin
        # the friction integral of degree 5 in one layer is off by 1.5e-6 above 0.003 R and by 0.7e-6 above 0.004 R
        ball(a, layers=1; σR=1e-5) = MA.couple(sphere(5, a * RP, 4500., 6e10),
                                               melt_on(4500., exp.(range(log(a * RP), log(RP), length=layers+1)), fill(4000., layers)), 1e-4, σR, 5)
        @test_throws "use thinner layers at the bottom of the melt or a lower degree" ball(0.003)
        @test heats(ball(0.004))[2] ≈ heats(ball(0.004, 2))[2] rtol=1e-6
        @test heats(ball(0.003, 2))[2] > 0
        # a small heat may be off by 1e-12 of 1 + k: 1.4e-5 of the heat above 0.001 R, for a friction rate up to 2.0e-8 1/s
        @test heats(ball(0.001; σR=1.6e-8))[2] ≈ heats(ball(0.001, 4; σR=1.6e-8))[2] rtol=2e-5
        @test_throws "use thinner layers" ball(0.001; σR=2.5e-8)
    end

    @testset "range of the reference page: $frozen frozen layers" for (frozen, a, largest_k, slowest) in ((0, 0.1, 300, -12), (3, 0.3, 10, -9))
        # the round-off is largest for a friction rate near the frequency and a solid with a large k
        for η in 10. .^ (6:6:24), σ in 10. .^ (slowest:-4), σR in (0., σ, 1e-2), melt in (0.2, 0.01, 0.001), large in (false, true)
            N = sphere(5, a * RP, 4500., maxwell(6e10, η, σ))
            large && (N = largest_k / abs(N[1]) .* N)
            r = RP .* [range(a, 1 - melt, length=4); 1]
            x = MA.couple(N, melt_on(4500., r, [4400., 4300., 4200., 3000.]; n_frozen=frozen), σ, σR, 5)
            @test all(>=(0), heats(x))
        end
    end
end

# ---- whole runs ------------------------------------------------------------------------------------------------------

const SOLIDS_1D = ("solid1d", "solid1d-relax", "solid1d-mush", "solid1d-mush-relax")

"""Boundaries [m] and densities of a layered planet: solid up to `a`, a mush of `n_mush` layers up to `b`, melt up to `c`."""
function planet(; a=0.8RP, b=a, c=RP, n_solid=20, n_mush=0, n_melt=6, ρ=(4800., 4200., 4100., 3700.))
    r = vcat(range(0.5RP, a, length=n_solid + 1), n_mush > 0 ? range(a, b, length=n_mush + 1)[2:end] : Float64[],
             range(b, c, length=n_melt + 1)[2:end])
    slope(lo, hi, n) = collect(range(lo, hi, length=n))
    return r, vcat(slope(ρ[1], ρ[2], n_solid), slope(ρ[2], ρ[3], n_mush), slope(ρ[3], ρ[4], n_melt))
end

"""The melt of `pair_run` in layers, as `couple` takes it, for a core of the density `core`."""
function melt_of(r, ρ, core, n_below; n_frozen=0, R=r[end], n_top=length(ρ))
    M = 4π / 3 * (core * r[1]^3 + sum(ρ[1:n_below] .* diff(r[1:n_below+1] .^ 3)))
    parts = n_frozen > 0 ? [n_below+1:n_below+n_frozen, n_below+n_frozen+1:n_top] : [n_below+1:n_top]
    faces, density, frozen = [r[n_below+1]], Float64[], Bool[]
    for (i, cells) in enumerate(parts)
        f, d = MA.with_floor(r[first(cells):last(cells)+1], ρ[cells])
        append!(faces, f[2:end]); append!(density, d); append!(frozen, fill(i < length(parts), length(d)))
    end
    return (r = faces, ρ = density, frozen = frozen, g = Obliqua.G * M / r[n_below+1]^2, R = R), M
end

@testset "Frozen mush between a solid and a melt" begin
    σ, σR, core = 1e-5, 1e-4, 8000.
    r, ρ = planet(; b=0.85RP, n_mush=4)
    melt, M = melt_of(r, ρ, core, 20; n_frozen=4)
    k, k_L, h, h_L = Obliqua.solid0d.compute_solid_lovenumbers(maxwell(6e10, 1e18, σ), M, r[21], 2)
    x = MA.couple((k, h, k_L, h_L), melt, σ, σR, 2)
    y = pair_run("s"^20 * "m"^4 * "f"^6, r, ρ, 6e10, 1e18, σ; σR=σR, core=core)
    @test y.k ≈ x.solid + x.melt rtol=1e-10
    @test y.parts ≈ [x.solid, 0, x.melt] rtol=1e-10
    @test sum(y.heat[1:20]) ≈ heats(x)[1] rtol=1e-10
    @test all(iszero, y.heat[21:24])
    @test y.loads ≈ [k_L, 0, 0] rtol=1e-10
    # interp spreads heat of its neighbours over the mush, on top of the coupled solution
    z = pair_run("s"^20 * "m"^4 * "f"^6, r, ρ, 6e10, 1e18, σ; σR=σR, core=core, mush="interp")
    @test z.parts[[1, 3]] ≈ [x.solid, x.melt] rtol=1e-10
    @test sum(z.heat[21:24]) ≈ -imag(z.parts[2]) rtol=1e-6
    @test imag(z.k) < imag(y.k)
end

@testset "Heat of a 1D solid below a melt" begin
    # the strain of the solid under the tide and the load together against the work of the two forces, without rescaling
    σ, core = 1e-5, 8000.
    r, ρ = planet()
    for solid in SOLIDS_1D, η in (1e16, 1e18)
        x = pair_run("s"^20 * "f"^6, r, ρ, 6e10, η, σ; solid=solid, core=core, ncalc=400)
        @test sum(x.heat[1:20]) ≈ -imag(x.parts[1]) rtol=0.02
        @test sum(x.heat[21:26]) ≈ -imag(x.parts[2]) rtol=1e-6
        @test x.parts[2] ≈ pair_run("s"^20 * "f"^6, r, ρ, 6e10, η, σ; solid="solid1d-relax", core=core).parts[2] rtol=1e-3
        @test -imag(x.parts[1]) > 0
    end
    # a stiff solid: its heat is below the numerical error of the real part of k', and falls with the viscosity
    for η in (1e21, 1e23)
        x = pair_run("s"^20 * "f"^6, r, ρ, 6e10, η, 3e-4; solid="solid1d-relax", core=core, σR=1e-3)
        @test sum(x.heat[1:20]) ≈ -imag(x.parts[1]) rtol=0.02
    end
    # melt in the pores of the upper layers: shear, compaction and the flow through the pores
    r, ρ = planet(; b=0.85RP, n_solid=16, n_mush=4)
    x = pair_run("s"^16 * "m"^4 * "f"^6, r, ρ, 6e10, 1e17, σ; solid="solid1d-mush-relax", mush="solid1d-mush-relax", core=core)
    @test length(x.parts) == 2 && minimum(x.maps[3][17:20]) > 0
    @test all(iszero, x.maps[3][1:15]) && minimum(x.maps[1][1:16]) > 0
    @test sum(x.heat[1:20]) ≈ -imag(x.parts[1]) rtol=0.02
    @test sum(x.heat[21:26]) ≈ -imag(x.parts[2]) rtol=1e-6
    # the equilibrium tide has no heat in the solid, and the melt over it dissipates
    r, ρ = planet()
    x = pair_run("s"^20 * "f"^6, r, ρ, 6e10, 1e18, σ; solid="solid1d-equil-relax", core=core, enforce=true)
    @test all(iszero, x.heat[1:20]) && iszero(x.parts[1])
    @test sum(x.heat[21:26]) ≈ -imag(x.k) rtol=1e-10
    # below a uniform melt it is a sphere without rigidity
    for n in (2, 3), a in (0.8, 0.95)
        r = vcat(range(0.2a, a, length=9), range(a, 1, length=5)[2:end]) .* RP
        x = pair_run("s"^8 * "f"^4, r, [fill(4500., 8); fill(4000., 4)], 6e10, 1e18, σ; n=n, solid="solid1d-equil-relax", dr_min=30, dr_max=300)
        @test x.k ≈ uniform_melt(n, a * RP, RP, sphere(n, a * RP, 4500., 0.), 4500., 4000., σ, 1e-4).k rtol=1e-4
    end
end

@testset "Soft solid at a very low frequency" begin
    # |μ| = σ η is below the round-off of the bulk modulus (1.5e11 Pa) for the lower frequencies: the solid is a liquid for
    # these tides, and the planet has the Love number of the equilibrium tide of all its layers
    r, ρ = planet()
    soft(σ; solid="solid1d-relax") = pair_run("s"^20 * "f"^6, r, ρ, 6e10, 1e7, σ; solid, core=8000., solid_from=1e6)
    fluid = soft(1e-9)
    for σ in (1e-12, 1e-14, 1e-16, -1e-14)
        x = soft(σ)
        @test real(x.k) ≈ real(fluid.k) rtol=1e-6
        @test all(isfinite, x.heat) && 0 <= -imag(x.parts[1]) * sign(σ) < 1e-8
    end
    @test real(fluid.k) ≈ real(soft(1e-9; solid="solid1d-equil-relax").k) rtol=1e-3
end

@testset "Soft solid with $bulk, $solid" for (solid, bulk) in (("solid1d-relax", "a bulk modulus that relaxes"),
                                                                 ("solid1d-mush-relax", "elastic grains"))
    # viscosities of 1e7 Pa s leave the moduli at 100 Pa for 1e-5 rad/s and at 1e-6 Pa for 1e-13 rad/s: the solid yields
    # to any load, and the melt moves as over a floor that follows the pressure. Without pores the two-phase solver has
    # the bulk modulus of its grains, which stays elastic, and the shear heat is then larger.
    r, ρ = planet()
    solve(σ; options...) = pair_run("s"^20 * "f"^6, r, ρ, 6e10, 1e7, σ; solid, core=8000., solid_from=1e6,
                                    material_k="maxwell", ζ=1e7, options...)
    for σ in (1e-5, 1e-9, 1e-13)
        x = solve(σ)
        @test x.k ≈ solve(σ; dr_min=30, dr_max=300).k rtol=1e-3
        @test real(x.k) ≈ real(solve(σ; ζ=1e30).k) rtol=1e-3
        @test 0 <= -imag(x.parts[1]) < (solid == "solid1d-relax" ? 1e-8 : 1e-5)
    end
end

@testset "Earth tutorial, periods from 1e-5 to 1e7 years, $bulk bulk modulus" for bulk in ("elastic", "andrade")
    # mantle of 1e22 to 5e6 Pa s with a mush and a melt on top (res/interior_data/1d_test_earth.json)
    ω, axial, ecc, sma, mass, ρ, r, η, μ, K, ϕ, _ = Obliqua.load.load_interior_mush_full(
        joinpath(@__DIR__, "..", "res", "interior_data", "1d_test_earth.json"), false)
    cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
    ob = cfg["orbit"]["obliqua"]
    merge!(ob, Dict("module_solid" => "solid1d-relax", "module_mushy" => "interp", "module_fluid" => "fluid1d", "spectrum" => "full",
                    "n" => [2], "m" => [0, 2], "N_sigma" => 12, "p_min" => -8, "p_max" => 4, "material_k" => bulk))
    ob["interfaces"][1]["value"], ob["interfaces"][2]["value"] = 5e6, 5e4
    cfg["struct"]["core_density"] = 10738.33
    N = length(ρ)
    k = mktempdir() do dir
        cfg["params"]["out"]["path"] = dir
        Obliqua.run_tides(ω, axial, ecc, sma, mass, ρ, zeros(N), r, η, zeros(N), μ, K, K, zeros(N), ϕ, zeros(N), cfg)[5]
    end
    @test length(k) == 12 && all(isfinite, k)
    @test all(<=(0), imag.(k))
    @test real(k[end]) ≈ 0.914 rtol=2e-3         # all layers but the stiffest relaxed
end

@testset "Tide and load of a 1D solid" begin
    # Direct calls of the solvers: `above` receives the Love numbers and returns the amplitudes (E, L)
    σ = 1e-5
    r, ρ = collect(range(0.5RP, 0.8RP, length=11)), collect(range(4800., 4200., length=10))
    m_core = 4π / 3 * 8000. * (0.5RP)^3
    g = Obliqua.G .* (m_core .+ cumsum(4π / 3 .* ρ .* diff(r .^ 3))) ./ r[2:end] .^ 2
    η, μ, K = fill(1e18, 10), fill(maxwell(6e10, 1e17, σ), 10), fill(complex(1.5e11), 10)
    # melt in the pores of the upper layer, for the relaxation solver
    ϕ = [zeros(9); 0.1]
    Kd = [fill(complex(1.5e11), 9); complex(1.0e11, 2e9)]
    α, perm, ρl = 1 .- Kd ./ K, [zeros(9); 1e-8], 0.9 .* ρ
    core = (RP, m_core, 8000., complex(0.), complex(5e11))
    porous = (Kd, ϕ, α, perm)
    dry = (K, zeros(10), zeros(ComplexF64, 10), zeros(10))
    runs = Dict(
        "solid1d" => (above; o...) -> (x = Obliqua.run_solid1d(σ, ρ, r, η, μ, K, core...; ncalc=400, above, o...); (x[1], x[2])),
        "solid1d-relax" => (above; o...) -> (x = Obliqua.run_solid1d_relax(σ, ρ, r, g, η, μ, K, core...; above, o...); (x[1:3]..., x[4])),
        "solid1d-mush" => (above; o...) -> (x = Obliqua.run_solid1d_mush(σ, ρ, ρl, r, η, μ, K, dry..., core...; ncalc=400, above, o...); (x[1], x[2])),
        "solid1d-mush-relax" => (above; o...) -> (x = Obliqua.run_solid1d_mush_relax(σ, ρ, ρl, r, g, η, μ, K, porous..., core...; above, o...); (x[1:4]..., x[5])))
    for (model, run) in runs
        @testset "$model" begin
            numbers = Ref(ntuple(_ -> complex(0.), 4))
            forced(E, L; o...) = run(N -> (numbers[] = N; (E, L, 7im)); o...)
            alone, tide, load = run(nothing), forced(1, 0), forced(0, 1)
            k, h, k_L, h_L = numbers[]
            # the load has unit potential, whatever the scales and the end of the grid
            forced(0, 1; optimize_scales=true)
            @test all(isapprox.(numbers[], (k, h, k_L, h_L); rtol=1e-6))
            @test k ≈ alone[end] rtol=1e-10
            @test tide[end] == 7im
            @test k_L ≈ k - h rtol=(occursin("relax", model) ? 1e-6 : 5e-3)
            # the matrix of the work of tide and load on the solid has no negative eigenvalue
            B = [k k_L; k-h k_L-h_L]
            work = Obliqua.Hermitian((B' - B) / 2im)
            @test minimum(Obliqua.eigvals(work)) >= -1e-3 * maximum(Obliqua.eigvals(work))
            # each channel: the tide alone without the factor R/a, and a quadratic form in (E, L)
            for i in 1:length(alone)-1
                @test tide[i] ≈ alone[i] .* 0.8 rtol=1e-10
                @test forced(2im, 0)[i] ≈ 4 .* tide[i] rtol=1e-10
                @test forced(1, 1)[i] .+ forced(1, -1)[i] ≈ 2 .* (tide[i] .+ load[i]) rtol=1e-8
            end
            @test sum(load[1]) > 0
        end
    end
end

@testset "fluid1d over a solid" begin
    σ, core = 1e-4, 8000.
    r, ρ = planet(; n_melt=30)
    labels = "s"^20 * "f"^30
    reference = pair_run(labels, r, ρ, 6e10, 1e18, σ; core=core)
    for profile in ("uniform", "dynamic", "dynamic_interp")
        x = pair_run(labels, r, ρ, 6e10, 1e18, σ; fluid="fluid1d", core=core, sigma_R_prf=profile, H_R=5e4)
        @test x.k ≈ reference.k rtol=1e-12
        @test sum(x.heat[1:20]) ≈ sum(reference.heat[1:20]) rtol=1e-6
        @test sum(x.heat[21:50]) ≈ -imag(x.parts[2]) rtol=1e-6
        # friction beyond the resonance of the drag: the baseline of sigma_R_inf would lose more than the melt does
        x = pair_run(labels, r, ρ, 6e10, 1e18, σ; fluid="fluid1d", core=core, sigma_R_prf=profile, H_R=5e4, σR=10., sigma_R_inf=1e-4)
        @test sum(x.heat[21:50]) ≈ -imag(x.parts[2]) rtol=1e-6
    end
    # heating maps of the solid at the floor of the melt, both signs of the frequency
    for profile in ("uniform", "dynamic_interp"), s in (1, -1)
        x = pair_run(labels, r, ρ, 6e10, 1e18, s * σ; solid="solid1d-relax", fluid="fluid1d", core=core, sigma_R_prf=profile, H_R=5e4)
        y = pair_run(labels, r, ρ, 6e10, 1e18, s * σ; solid="solid1d-relax", core=core)
        @test x.k ≈ y.k rtol=1e-12
        @test x.parts ≈ y.parts rtol=1e-12
        @test sum(x.heat[21:50]) * s ≈ -imag(x.parts[2]) * s rtol=1e-6
        @test sign(imag(x.k)) == -s && maximum(x.maps[1][1:20]) > 0
    end
end

@testset "Solid lid above a melt on a solid" begin
    σ, σR, core = 1e-5, 1e-4, 8000.
    r, ρ = planet(; c=0.95RP)
    r, ρ = vcat(r, range(0.95RP, RP, length=5)[2:end]), vcat(ρ, fill(3300., 4))
    for n in (2, 3)
        x = pair_run("s"^20 * "f"^6 * "s"^4, r, ρ, 6e10, 1e18, σ; n=n, σR=σR, core=core)
        lid = pair_run("f"^26 * "s"^4, r, ρ, 6e10, 1e18, σ; n=n, σR=σR, core=core).parts[2]
        melt, M = melt_of(r, ρ, core, 20; R=0.95RP, n_top=26)   # without the lid
        k, k_L, h, h_L = Obliqua.solid0d.compute_solid_lovenumbers(maxwell(6e10, 1e18, σ), M, r[21], n)
        y = MA.couple((k, h, k_L, h_L), melt, σ, σR, n)
        @test melt.r[end] ≈ 0.95RP
        @test x.parts[1:2] ≈ [y.solid, y.melt] .* 0.95^(2n + 1) rtol=1e-10
        @test x.parts[3] ≈ lid rtol=1e-10
        @test x.k ≈ sum(x.parts) rtol=1e-12
        @test sum(x.heat[1:20]) ≈ -imag(x.parts[1]) rtol=1e-6
    end
end

@testset "Segments of a melt and its solid" begin
    segment(labels) = [(i, i) for i in eachindex(labels)]
    r = collect(range(3e6, 6e6, length=7))
    b = (g = fill(9., 6), R = 6e6)
    pairs_for(labels, models) = Obliqua.melt_pairs(labels, segment(labels), models,
                                                   (r = r[1:length(labels)+1], ρ = fill(4000., length(labels))), b, 1)
    linked(labels, models) = pairs_for(labels, models) .!== nothing
    @test_logs pairs_for(["solid+mush", "fluid"], ["solid1d-mush-relax", "fluid0d"])
    @test linked(["solid", "fluid"], ["solid0d", "fluid0d"]) == [true, true]
    @test linked(["solid", "fluid"], ["none", "fluid0d"]) == [false, false]
    @test linked(["solid", "fluid"], ["solid0d", "none"]) == [false, false]
    @test linked(["fluid", "solid"], ["fluid0d", "solid0d"]) == [false, false]
    @test linked(["solid+mush", "fluid"], ["solid1d-mush", "fluid1d"]) == [true, true]
    @test linked(["mush", "fluid"], ["solid1d-mush", "fluid0d"]) == [true, true]
    @test linked(["mush", "fluid"], ["interp", "fluid0d"]) == [false, false]
    @test linked(["solid", "mush", "fluid"], ["solid0d", "interp", "fluid0d"]) == [true, false, true]
    @test linked(["solid", "mush", "fluid"], ["none", "none", "fluid0d"]) == [false, false, false]
    x = pairs_for(["solid", "fluid", "solid", "fluid"], ["solid0d", "fluid0d", "solid0d", "fluid0d"])
    @test x[1] === x[2] && x[3] === x[4] && x[1] !== x[3]
    @test x[1].melt.r == r[2:3] && x[3].melt.r == r[4:5]
    x = @test_logs (:warn, r"mush between the melt and the solid has no tidal model \(none\)") pairs_for(
        ["solid", "mush", "fluid"], ["solid0d", "none", "fluid0d"])
    @test x[1] === x[3] && x[1].melt.frozen == [true, false] && x[1].melt.r == r[2:4]
    @test Obliqua.stack_segments([1im 2im 3im; 0 1 2]) == [6im, 3]
    # the error names the solid also when the melt finds it, and there are no numbers before the solid has run
    x = pairs_for(["solid", "fluid"], ["solid1d", "fluid1d"])[2]
    below(N) = (x.numbers[1] = N; Obliqua.pair_links(x, 1, 1e-5, 1e-4, 2)[2](1e-4))
    @test all(isnan, x.numbers[1])
    @test_throws "use solid1d-relax instead of solid1d" below((0.5, 0.8, 0.3, -1))
    advice(model) = pairs_for(["solid", "fluid"], [model, "fluid0d"])[1].advice
    @test occursin("smaller cells (dr_min, dr_max)", advice("solid1d-relax"))
    @test occursin("profiles of the solid", advice("solid0d")) && !occursin("cells", advice("solid0d"))
end

@testset "Unstable solid below a melt" begin
    # soft layers at the top of the solid: the shooting method gives wrong load numbers, the run names the relaxation solver
    r, ρ = planet(; n_solid=40)
    μ = [fill(6e10, 30); fill(1., 16)]
    run(solid) = pair_run("s"^40 * "f"^6, r, ρ, μ, 1e16, 1e-5; solid=solid, core=8000., ncalc=400)
    err = try run("solid1d"); nothing catch e; e end
    @test err isa DomainError && occursin("use solid1d-relax instead of solid1d", err.msg)
    @test imag(run("solid1d-relax").k) < 0
end
