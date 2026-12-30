const TIER = :integration

using DelimitedFiles, Obliqua, Test

const R = 6371e3          # planet radius (m)
const R_CORE = 3480e3     # core radius of the planets of LNTools (m)

"""
Solution of degree 2 of `fluid1d-relax` for solid layers and a surface ocean with the boundary radii `r` (m), at the
frequency `ω` (rad/s). `ρ` (kg/m³) and `K` (Pa) are the density and bulk modulus of the layers with the ocean as the last
one, `μ` (Pa) is the shear modulus of the solid layers, and `drag` the friction rate (s⁻¹) in the ocean. `ρc` (kg/m³), `μc`,
`Kc` (Pa) and `core` describe the core. A porous layer has the drained bulk modulus `Kd` (Pa), the porosity `φ`, the
permeability `k` (m²), and melt with the density `ρl` (kg/m³), the viscosity `ηl` (Pa s) and a bulk modulus of 10 GPa.
"""
function column_solution(ω, r, ρ, μ, K; ρc, μc=0im, Kc, core="liquid", drag=0., dr=(100, 1000), Kd=K, φ=zero(ρ),
                     k=zero(ρ), ρl=ρ, ηl=1., options...)
    η = [fill(1e30, length(μ)); 1e-3]      # viscosity (Pa s) of the solid layers and of the ocean
    spec = Obliqua.fluid1d_relax.column_spec(ω, r, ρ, ρl, η, ComplexF64[μ; 1im * ω * last(η)], K, Kd, 1 .- Kd ./ K,
                                             fill(1e10, length(ρ)), ηl, φ, k, 4π/3 * r[1]^3 * ρc, ρc, μc, Kc;
                                             σ_R=drag, dr_min=dr[1], dr_max=dr[2], core, options...)
    return Obliqua.fluid1d_relax.solve_column(spec; n=2)
end

"""Tidal Love number of `column_solution`."""
column_love(args...; options...) = column_solution(args...; options...).k

"""Depth (m) of the face of the solver grid that is nearest to `depth`. The solver moves a layer boundary to it."""
function depth_on_face(r_core, depth, dr)
    faces = Obliqua.fluid1d_relax.solver_grid(r_core, R, dr...)
    return R - Float64(argmin(face -> abs(face - (R - depth)), faces))
end

"""
Tidal Love number of degree 2 of a thin ocean on a rigid body: Farhat et al. (2025), equation 28, without crust and without
deformation of the mantle. `ω` is the tidal frequency (rad/s), `H` the depth (m) and `g` the surface gravity (m/s²). `ξ` is
3/5 of the ocean density over the mean density of the planet, and `drag` the friction rate (s⁻¹).
"""
function thin_ocean(ω, H, g, ξ, drag)
    ω0² = 6g * H / R^2
    return -ξ * ω0² / (ω * (ω - im * drag) - (1 - ξ) * ω0²)
end

"""Store the rows of a comparison in the folder OBLIQUA_PLOT_DIR, for `fluid_plots.py`."""
store(name, rows) = haskey(ENV, "OBLIQUA_PLOT_DIR") &&
    writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], name), stack(rows; dims=1), ',')

"""Rows of the table `name` in `test/data`, whose first columns must be exactly `cases`, in this order."""
function reference_rows(name, cases)
    data = readdlm(joinpath(@__DIR__, "data", name), ',', Float64; skipstart=1)
    @test size(data, 1) == length(cases) && all(isapprox.(data[:, 1:length(cases[1])], stack(cases; dims=1); rtol=1e-12))
    return eachrow(data)
end

@testset "Fluid references" begin
    @testset "Surface ocean without friction against LNTools" begin
        cases = [[dr..., depth_on_face(R_CORE, depth, dr), ω] for dr in ((400, 4000), (100, 1000)) for depth in (50e3, 200e3)
                 for ω in (1.5e-4, 2e-4, 3e-4, 5e-4)]
        love(ω, depth, dr_min, dr_max) = column_love(ω, [R_CORE, R - depth, R], [4500., 3300.], 1.4e11, [3e11, 1e11]; ρc=10977.,
                                                     Kc=8e11, dr=Int.((dr_min, dr_max)))
        rows = map(reference_rows("lntools_ocean.csv", cases)) do (dr_min, dr_max, depth, ω, ref)
            k = love(ω, depth, dr_min, dr_max)
            @testset "steps from $dr_min m, $(round(Int, depth / 1e3)) km, $ω rad/s" begin
                @test real(k) ≈ ref rtol=1e-5
                @test abs(imag(k)) < 1e-9
            end
            [depth, ω, ref, real(k)]
        end
        # control: about 1 % more depth changes k by more than the limit
        dr_min, dr_max, depth, ω = cases[3]
        @test abs(real(love(ω, 1.01depth, dr_min, dr_max)) / rows[3][4] - 1) > 1e-3
        store("ocean.csv", rows)
    end

    @testset "Ocean on a porous layer against LNTools" begin
        cases = [[φ, mobility, ω] for φ in (0.1, 0.3) for mobility in (1e-6, 1e-5, 1e-4) for ω in (1.5e-4, 2e-4, 3e-4)]
        radii = [R_CORE; R .- depth_on_face.(R_CORE, [150e3, 50e3], Ref((100, 1000))); R]
        @test radii[2:3] ≈ [6220977.06317832, 6320962.86806449] rtol=1e-12         # the radii of the model of LNTools
        K, Kd = [3e11, 2e11, 1e11], [3e11, 2e10, 1e11]
        solution(φ, mobility, ω; ηl=1., options...) =
            column_solution(ω, radii, [4500., (1 - φ) * 3300 + φ * 2700, 2700.], [1.4e11, 6e10], K; ρc=10977., Kc=8e11, Kd,
                            φ=[0, φ, 0], k=[0, ηl * mobility, 0], ρl=[4500., 2700., 2700.], ηl, options...)
        rows = map(reference_rows("lntools_ocean_porous.csv", cases)) do (φ, mobility, ω, re, imaginary)
            k = solution(φ, mobility, ω).k
            @testset "porosity $φ, $mobility m²/(Pa s), $ω rad/s" begin
                @test real(k) ≈ re rtol=1e-3
                @test imag(k) ≈ imaginary rtol=2e-2
                # control: without flow between the ocean and the pores, less than half of the heat is left
                @test 0 < imag(solution(φ, mobility, ω; pores=:closed).k) / imaginary < 0.5
            end
            [φ, mobility, ω, re, imaginary, reim(k)...]
        end
        # only the ratio of the permeability and the melt viscosity counts
        thin, thick = (solution(0.3, 1e-5, 2e-4; ηl) for ηl in (1., 10.))
        @test thick.k ≈ thin.k rtol=1e-9
        @test thick.heating.P_total ≈ thin.heating.P_total rtol=1e-9
        @test thin.closure ≈ 1 rtol=1e-2                                        # heat = work of the tide
        store("ocean_porous.csv", rows)
    end

    @testset "Thin ocean with friction against Farhat et al. (2025)" begin
        ρ, ρ_rock = 3000., 5500.
        rows = Vector{Float64}[]
        for depth in (10e3, 50e3)
            H = depth_on_face(3000e3, depth, (100, 1000))
            M = 4π/3 * ((R - H)^3 * ρ_rock + (R^3 - (R - H)^3) * ρ)
            ratio, g = ρ / (M / (4π/3 * R^3)), Obliqua.constants.G * M / R^2
            ξ = 3/5 * ratio
            resonance = sqrt((1 - ξ) * 6g * H) / R
            # a rigid mantle and an incompressible ocean, as the equation has
            column(ω, drag) = column_love(ω, [3000e3, R - H, R], [ρ_rock, ρ], [1e16], [1e18, 1e16];
                                          ρc=ρ_rock, μc=1e16, Kc=1e18, core="solid", drag)
            # the real part changes its sign at the resonance
            @test real(column(0.9999resonance, 1e-6)) > 0 > real(column(1.0001resonance, 1e-6))
            for ω in (3e-5, 1e-4, resonance, 3e-4), drag in (1e-6, 1e-4, 1e-3)
                ref = thin_ocean(ω, H, g, ξ, drag)
                @testset "$(round(Int, H / 1e3)) km, $ω rad/s, friction $drag 1/s" begin
                    k_shallow = Obliqua.run_fluid0d(ω, [ρ], [R - H, R], ratio, R; sigma_R=drag, g_top=g)[2]
                    @test k_shallow ≈ ref rtol=1e-12
                    @test imag(k_shallow) ≈ imag(ref) rtol=1e-12
                    k_column = column(ω, drag)
                    @test imag(k_column) ≈ imag(ref) rtol=1e-3
                    # in the narrow peak, a shift of the resonance of less than 0.01 % moves the real part by more
                    @test abs(real(k_column - ref)) < (ω == resonance && drag == 1e-6 ? 3e-2 : 1e-3) * abs(ref)
                    push!(rows, [H, g, ξ, ω, drag, imag(ref), imag(k_shallow), imag(k_column)])
                end
            end
        end
        store("thin_ocean.csv", rows)
    end
end
