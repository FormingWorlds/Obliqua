# Tests of a melt above a solid (models/melt_above.jl and the stacking in segments.jl): the solid carries the pressure
# of the melt and its surface moves, against the exact solution for a homogeneous solid below a uniform melt.

using Test
using Obliqua

# Exact solution: homogeneous incompressible Maxwell solid (4500 kg/m3 in most rows) of radius a below a uniform melt
# up to R = 6400 km, with the friction rate sR on the horizontal flow; no inertia of the solid. Both heats in units of
# -Im k. Columns: n, a [m], density of solid and melt [kg/m3], shear modulus [Pa], viscosity [Pa s], frequency [rad/s],
# friction rate [1/s], Re k, Im k, heat of the melt, heat of the solid.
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

"""
    pair_run(labels, r, ρ, μ, η, σ; n, σR, solid, mush, fluid, core, kw...) -> NamedTuple

One mode of degree `n` at the frequency `σ` through `run_tides`, for layers labelled s (solid), m (mush) and f (melt)
with the boundaries `r` [m], densities `ρ` [kg/m3], Maxwell solids of shear modulus `μ` [Pa] and viscosity `η` [Pa s].
Returns the Love number `k`, the heat of each layer in units of -Im k, `heat`, the parts of the segments in k, `parts`,
and the heating maps, `maps`.
"""
function pair_run(labels, r, ρ, μ, η, σ; n=2, σR=1e-4, solid="solid0d", mush="none", fluid="fluid0d", core=ρ[1],
                  enforce=false, ϕ=0.2, options...)
    cfg = Obliqua.open_config(joinpath(@__DIR__, "test.toml"))
    ob = cfg["orbit"]["obliqua"]
    ob["module_solid"], ob["module_mushy"], ob["module_fluid"] = solid, mush, fluid
    ob["material_mu"], ob["enforce_ec"], ob["min_frac"] = "maxwell", enforce, 1e-6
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
    porosity = melt .+ (occursin("mush", mush) ? ϕ : 0.) .* mushy
    ρl = [p == 1 ? x : 0.95x for (p, x) in zip(porosity, ρ)]
    return mktempdir() do dir
        cfg["params"]["out"]["path"] = dir
        H, P, _, freq, k = Obliqua.run_tides(ω, ω, 0.1, 1.5e10, 1.99e30, ρ, ρl, r, visc, fill(1e30, N), fill(μ, N),
            fill(1.5e11, N), fill(1.2e11, N), fill(1e10, N), porosity, 1e-9 .* mushy, cfg)
        @assert only(freq) ≈ σ
        data = Obliqua.NCDataset(joinpath(dir, "0_obliqua.nc")) do ds
            part = ds["knms_T"][1, :, :]
            (parts = complex.(part[:, 1], part[:, 2]),
             maps = [ds["P_T_s_glb_" * c][1, 1, 1, :] for c in ("μ", "κ", "l", "f", "d")])
        end
        (k = only(k), heat = H .* ρ .* diff(r .^ 3) .* (4π / 3) ./ P .* -imag(only(k)), data...)
    end
end

"""Love number and the heat of the solid and of the melt for a homogeneous Maxwell solid below a uniform melt, `pair_run`."""
function two_layers(n, a, ρs, ρm, μ, η, σ, σR; nl=8, R=6.4e6, options...)
    r = vcat(range(0.2a, a, length=5), range(a, R, length=nl + 1)[2:end])       # core and solid of one material
    x = pair_run("ssss" * "f"^nl, r, [fill(ρs, 4); fill(ρm, nl)], μ, η, σ; n=n, σR=σR, options...)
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
