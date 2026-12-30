const TIER = :unit

using DelimitedFiles, Obliqua, Test
using SpecialFunctions: gamma

@testset "Viscoelastic laws against the sum of compliances" begin
    # The parts of a law in series have the same stress, so their compliances add: the spring 1/μ₀, the damper 1/(iωη),
    # the Andrade creep Γ(1+α)(iωτ)^(-α)/μ₀, and a spring μ₀/Δ parallel to a damper rη (Kelvin-Voigt element).
    μ0, η, Δ, r = 5e10, 5e14, 0.5, 1e-3             # Pa, Pa s
    τ = η / μ0                                      # Maxwell time [s]
    ω = 10.0 .^ range(-8, 2; length=41)             # rad/s
    spring, damper = fill(1 / μ0, 41), 1 ./ (1im .* ω .* η)
    kelvin = 1 ./ (μ0 / Δ .+ 1im .* ω .* r .* η)
    for α in (0.2, 0.3, 0.4)
        creep = gamma(1 + α) / μ0 .* (1im .* ω .* τ) .^ -α
        columns = map(("maxwell"         => spring .+ damper,
                       "andrade"         => spring .+ damper .+ creep,
                       "burgers"         => spring .+ damper .+ kelvin,
                       "sundberg-cooper" => spring .+ damper .+ kelvin .+ creep)) do (law, compliance)
            own = Obliqua.complex_modulus(ω, complex([μ0]), [η]; material=law, α, Δ, ηK_ratio=r)[1, :]
            @testset "$law, α = $α" begin
                for part in (real, imag)
                    @test all(isapprox.(part.(own), part.(1 ./ compliance); rtol=1e-12))
                end
            end
            [real(1 ./ compliance) imag(1 ./ compliance) real(own) imag(own)] ./ μ0
        end
        if α == 0.3 && haskey(ENV, "OBLIQUA_PLOT_DIR")                                  # for material_plots.py
            writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], "rheology.csv"), [ω .* τ columns...], ',')
        end
    end
end
