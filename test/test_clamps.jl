const TIER = :unit

# Tests of the safeguards on the results: the finite check and the passivity clamp after the stacking (src/segments.jl),
# the rescaling of the heating to the tidal work (src/Obliqua.jl) and the reports of the cap and the rescaling. The Love
# number cap is tested in test_obliqua.jl, the non-negative heating in test_profile_coupling.jl.

using Test
using Obliqua
using Obliqua.constants: G

@testset "clamps" begin
    @testset "finite Love numbers" begin
        nmk, σ = [(2, 2, 1), (2, 0, 0)], [1e-5, 0.0]
        @test Obliqua.check_lovenumbers([0.3 - 0.01im, 1.5 + 0.0im], nmk, σ) === nothing
        for bad in (complex(NaN, 0.0), complex(1.5, NaN), complex(Inf, 0.0), complex(1.5, -Inf))
            @test_throws r"row 2, .*\(2, 0, 0\).* 0\.0 rad/s" Obliqua.check_lovenumbers([0.3 - 0.01im, bad], nmk, σ)
            @test_throws r"row 1, .*\(2, 2, 1\).* 1\.0e-5 rad/s" Obliqua.check_lovenumbers([bad, bad], nmk, σ)
        end
    end

    @testset "passivity clamp" begin
        # dissipative modes (sign(σ) Im k <= 0) pass unchanged, at either sign of the frequency
        k = [0.3 - 0.01im, 0.3 + 0.01im, 0.3 + 0.0im]
        k0 = copy(k)
        @test_logs Obliqua.passivity_clamp!(k, [1e-5, -1e-5, 1e-5], 3)
        @test k == k0
        # a mode that would gain energy keeps Re k and loses Im k
        k = [0.3 + 0.01im, 0.4 - 0.02im, 0.5 - 0.03im]
        @test_logs (:warn, r"Passivity") (:warn, r"Passivity") Obliqua.passivity_clamp!(k, [1e-5, -1e-5, 1e-5], 3)
        @test k == [0.3 + 0.0im, 0.4 + 0.0im, 0.5 - 0.03im]
    end

    @testset "heating rescaled to the tidal work" begin
        R, ω, nmk = 6.4e6, [1e-5, 2e-5, 0.0], [(2, 2, 1), (3, 1, 2), (2, 0, 0)]
        k  = [0.3 - 0.01im, 0.2 - 0.02im, 0.9 + 0.0im]
        dv = [1.0e20, 3.0e20]
        prf = [1.0 2.0; 5.0 1.0; 0.0 0.0]               # the static mode has no heating
        maps = [ones(3, 1, 1, 2) for _ in 1:5]
        ratio0 = prf[1, 1] / prf[1, 2]
        P0 = prf * dv
        f = Obliqua.enforce_energy_conservation!(view(prf, :, :), view(k, :), ω, R, dv, nmk,
                                                 (view(m, :, :, :, :) for m in maps)...)
        for i in 1:2
            work = -(2 * nmk[i][1] + 1) * R * ω[i] / (8π * G) * imag(k[i])
            @test sum(prf[i, :] .* dv) ≈ work rtol=1e-12
            @test f[i] ≈ work / P0[i] rtol=1e-12        # the factor it reports is work over the heating solved
        end
        @test f[3] == 1.0
        @test prf[1, 1] / prf[1, 2] ≈ ratio0 rtol=1e-12  # only the amplitude changes
        @test all(iszero, prf[3, :]) && all(isfinite, maps[1])
    end

    @testset "the cap and the rescaling report what they change" begin
        # n = 2: |Re k| <= 4.5 and |Im k| <= 3; a Love number inside the cap is not counted
        t = zeros(2)
        @test Obliqua.cap_tallied!(t, 0.3 - 0.01im, 2) == 0.3 - 0.01im && t == [0.0, 0.0]
        k = Obliqua.cap_tallied!(t, 5.0 - 4.0im, 2)
        @test k == 4.5 - 3.0im && t[1] == 1.0
        @test t[2] ≈ abs(0.5 - 1.0im) / abs(5.0 - 4.0im) rtol=1e-12     # change relative to |k| before the cap
        @test_logs (:warn, r"cap_LN changed 1 of 3 Love numbers \(largest change 1.75e-01") Obliqua.report_cap(t, 3, "")
        @test_logs Obliqua.report_cap(zeros(2), 3, "x")
        # the rescaling warns past the closure bound of report_checks (1e-2) and names the worst factor
        f = [1.0, 1.005, 0.4, 1.5]
        @test_logs (:warn, r"at 2 of 4 frequencies \(worst 0.40000\)") Obliqua.report_rescale(f, "")
        @test_logs Obliqua.report_rescale([1.0, 1.005, 0.995, 1.0], "")
    end
end
