const TIER = :integration

using DelimitedFiles, Obliqua, Test

const R = 6371e3    # planet radius (m)

"""
Tidal Love number of degree 2 of `fluid1d-relax` for a mantle and a surface ocean between the radii `r` (m), over a core.
`ρ` (kg/m³), `μ` and `K` (Pa) are the values of the mantle and the ocean, `drag` is the friction rate (s⁻¹) in the ocean.
"""
function column_love(ω, r, ρ, μ, K; ρc, μc=0im, Kc, core="liquid", drag=0., dr=(100, 1000))
    dry, η = zeros(2), [1e30, 1e-3]
    mods = ComplexF64[μ, 1im * ω * last(η)]
    # no melt (Biot coefficient, porosity and permeability 0): the liquid modulus 1e9 Pa and viscosity 1 Pa s have no effect
    spec = Obliqua.fluid1d_relax.column_spec(ω, r, ρ, ρ, η, mods, complex(K), complex(K), complex(dry), fill(1e9, 2), 1., dry, dry,
                                             4π/3 * r[1]^3 * ρc, ρc, ComplexF64(μc), complex(Kc);
                                             σ_R=drag, dr_min=dr[1], dr_max=dr[2], core)
    return Obliqua.fluid1d_relax.solve_column(spec; n=2).k
end

"""Depth (m) of the ocean floor on the face of the solver grid that is nearest to `depth`. The solver moves the floor to it."""
function floor_on_face(r_core, depth, dr)
    faces = Obliqua.fluid1d_relax.solver_grid(r_core, R, dr...)
    return R - Float64(faces[argmin(abs.(faces .- (R - depth)))])
end

"""
Tidal Love number of degree 2 of a thin ocean on a rigid body: Farhat et al. (2025), equation 28, without crust and without
deformation of the mantle. `H` is the depth (m) and `g` the surface gravity (m/s²). `ξ` is 3/5 of the ocean density over the
mean density of the planet, and `drag` the friction rate (s⁻¹).
"""
function thin_ocean(ω, H, g, ξ, drag)
    σ² = 6g * H / R^2
    return -ξ * σ² / (ω * (ω - im * drag) - (1 - ξ) * σ²)
end

"""Store the rows of a comparison in the folder OBLIQUA_PLOT_DIR, for `fluid_plots.py`."""
store(name, rows) = haskey(ENV, "OBLIQUA_PLOT_DIR") &&
    writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], name), permutedims(reduce(hcat, rows)), ',')

@testset "Surface ocean without friction against LNTools" begin
    data = readdlm(joinpath(@__DIR__, "data", "lntools_ocean.csv"), ','; skipstart=1)
    @test size(data) == (16, 5) && allunique(eachrow(data[:, 1:4]))
    love(ω, depth, dr) = column_love(ω, [3480e3, R - depth, R], [4500., 3300.], 1.4e11, [3e11, 1e11]; ρc=10977., Kc=8e11, dr)
    rows = map(eachrow(data)) do (dr_min, dr_max, depth, ω, ref)
        dr = Int.((dr_min, dr_max))
        @test floor_on_face(3480e3, depth, dr) ≈ depth rtol=1e-12
        k = love(ω, depth, dr)
        @testset "$dr m, $(round(Int, depth / 1e3)) km, $ω rad/s" begin
            @test real(k) ≈ ref rtol=1e-5
            @test abs(imag(k)) < 1e-9
        end
        [depth, ω, ref, real(k)]
    end
    # control: 1 % more depth changes k by more than the limit
    @test abs(real(love(3e-4, 1.01 * data[3, 3], (400, 4000))) / data[3, 5] - 1) > 1e-3
    store("ocean.csv", rows)
end

@testset "Thin ocean with friction against Farhat et al. (2025)" begin
    ρ, ρ_rock = 3000., 5500.
    rows = Vector{Float64}[]
    for depth in (10e3, 50e3), ω in (3e-5, 1e-4, 3e-4), drag in (1e-6, 1e-4, 1e-3)
        H = floor_on_face(3000e3, depth, (100, 1000))
        M = 4π/3 * ((R - H)^3 * ρ_rock + (R^3 - (R - H)^3) * ρ)
        ratio, g = ρ / (M / (4π/3 * R^3)), Obliqua.constants.G * M / R^2
        ref = thin_ocean(ω, H, g, 3/5 * ratio, drag)
        @testset "$(round(Int, H / 1e3)) km, $ω rad/s, friction $drag 1/s" begin
            k0 = Obliqua.run_fluid0d(ω, [ρ], [R - H, R], ratio, R; sigma_R=drag, g_top=g)[2]
            @test k0 ≈ ref rtol=1e-12
            # a rigid mantle and an incompressible ocean, as the equation has
            k1 = column_love(ω, [3000e3, R - H, R], [ρ_rock, ρ], 1e16, [1e18, 1e16]; ρc=ρ_rock, μc=1e16, Kc=1e18, core="solid", drag)
            @test k1 ≈ ref rtol=1e-3
            push!(rows, [H, ω, drag, reim(ref)..., reim(ComplexF64(k0))..., reim(k1)...])
        end
    end
    store("thin_ocean.csv", rows)
end
