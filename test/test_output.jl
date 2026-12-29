const TIER = :unit

# Tests of the output stage (src/output.jl): the angular integral of the maps, the power and heating profile of a
# spectrum, and the netCDF file read back.

using Test
using Obliqua
using NCDatasets

@testset "output" begin
    @testset "integral of the maps over the sphere" begin
        nlat, nlon = length(0:Obliqua.res:180), length(0:Obliqua.res:360-0.001)
        M = ones(2, nlat, nlon, 3); M[2, :, :, :] .= 5.0
        I, = Obliqua.integrate_maps(M)
        @test size(I) == (2, 1, 1, 3)
        @test I[1, 1, 1, 1] ≈ 4π rtol=0.015             # discretisation error of the grid of constants.jl
        @test I[2, :, :, :] ≈ 5 .* I[1, :, :, :] rtol=1e-12
    end

    # three modes (the last one static) in two layers, with the heating of each mode set to its tidal work
    nmk = [(2, 2, 1), (2, 0, 1), (2, 2, 2)]
    σ, X = [1e-5, 2e-5, 0.0], [0.1, 0.2, 0.9]
    k = [0.3 - 0.01im, 0.2 - 0.02im, 0.9 + 0.0im]
    R, S_mass, sma = 6.4e6, 2e30, 1.5e10
    r = [3.0e6, 5.0e6, 6.4e6]
    dv = 4π / 3 .* diff(r .^ 3)
    ρ = [5000.0, 3000.0]
    work = [Obliqua.mode_power(2, σ[i], -imag(k[i]), 1.0, R) for i in 1:3]
    prf = [work[i] / sum(dv) for i in 1:3, _ in 1:2]
    maps() = reshape(copy(prf), 3, 1, 1, 2)
    out = (kT = reshape(k, 3, 1), kL = zeros(ComplexF64, 3, 1), prf = prf, mμ = maps(), mκ = 0 .* maps(),
           ml = 0 .* maps(), mf = 0 .* maps(), md = 0 .* maps())
    dir = mktempdir()
    p, b = (N_layers = 2, r = r, ρ = ρ), (R = R, dv = dv)
    c = (store_3D = false, outpath = dir, time = 7.0, enforce_ec = true)
    heat, P, nmk_out, σ_out, k_out =
        Obliqua.output_spectrum(out, k, nmk, σ, X, 3, ["solid"], [(1, 2)], p, b, c, S_mass, sma)

    @testset "power and heating profile of a spectrum" begin
        U2(i) = abs2(Obliqua.potential_amplitude(nmk[i]..., X[i], R, S_mass, sma))
        @test P ≈ work[1] * U2(1) + work[2] * U2(2) rtol=1e-12     # the static mode adds nothing
        @test sum(heat .* ρ .* dv) ≈ P rtol=1e-12                  # profile [W/kg] integrates to the power
        @test (nmk_out, σ_out, k_out) == (nmk, σ, k)
    end

    @testset "Net tidal heating in each shell of a 0D stack" begin
        # Keep the total work constant as the inner shell crosses the round-off limit.
        column = merge(out, (prf = copy(prf),))
        for enforce in (true, false)
            cfg = merge(c, (time = 8.0, enforce_ec = enforce))
            spectrum() = Obliqua.output_spectrum(column, k, nmk, σ, X, 3, ["solid"], [(1, 2)], p, b, cfg, S_mass, sma)
            for fraction in (-9e-11, -1.1e-10)
                column.prf[:, 1] .= fraction .* prf[:, 1]
                column.prf[:, 2] .= (work .- column.prf[:, 1] .* dv[1]) ./ dv[2]
                if fraction > -1e-10
                    @test first(spectrum())[1] < 0
                else
                    @test_throws DomainError spectrum()
                end
            end
        end
    end

    @testset "netCDF file read back" begin
        NCDataset(joinpath(dir, "7_obliqua.nc")) do ds
            @test Array(ds["sigma_range"]) == σ
            @test Array(ds["knms_total"])[:, 1] == real.(k) && Array(ds["knms_total"])[:, 2] == imag.(k)
            @test ds["P_T_blk"][] ≈ P rtol=1e-14
            @test collect(zip(Array(ds["n"]), Array(ds["m"]), Array(ds["k"]))) == nmk
            @test Array(ds["radius"]) == r
        end
    end
end

@testset "check_tidal_power: net power and shell heating" begin
    check(bulk, profile, enforce) = Obliqua.check_tidal_power(bulk, profile, enforce, [profile], [1.])
    @test isnothing(Obliqua.check_tidal_power(4., 4., true, [-1e-10, 4 + 3e-10], [3., 1.]))
    @test_throws DomainError Obliqua.check_tidal_power(0., 0., false, [-1e-30, 1e-30], [1., 1.])
    @test isnothing(check(0., 0., true))
    @test isnothing(check(1., 1 + 9e-11, true))
    @test isnothing(check(1., 2., false))
    @test_throws DomainError check(1., 1 + 2e-10, true)
    @test_throws DomainError check(0., 1e-30, true)
    for invalid in (-1., Inf, NaN)
        @test_throws DomainError check(invalid, 1., false)
        @test_throws DomainError check(1., invalid, false)
    end
end
