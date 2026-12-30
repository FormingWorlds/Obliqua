const TIER = :unit

using DelimitedFiles, Obliqua, Test
using SpecialFunctions: gamma

@testset "Viscoelastic laws against the sum of compliances" begin
    # The parts of a law in series have the same stress, so their compliances add: the spring 1/μ₀, the damper 1/(iωη),
    # the Andrade creep Γ(1+α)(iωτ)^(-α)/μ₀, and a spring μ₀/Δ parallel to a damper rη (Kelvin-Voigt element).
    μ0, η, Δ, r = 5e10, 5e14, 0.5, 1e-3             # Pa, Pa s
    τ = η / μ0                                      # Maxwell time [s]
    ω = 10.0 .^ range(-8, 2; length=41)             # rad/s
    spring, damper = 1 / μ0, 1 ./ (1im .* ω .* η)
    kelvin = 1 ./ (μ0 / Δ .+ 1im .* ω .* r .* η)
    worst = zero(ω)                                 # largest relative error of a real or imaginary part
    tables = map((0.2, 0.3, 0.4)) do α
        creep = gamma(1 + α) / μ0 .* (1im .* ω .* τ) .^ -α
        columns = map(("maxwell"         => spring .+ damper,
                       "andrade"         => spring .+ damper .+ creep,
                       "burgers"         => spring .+ damper .+ kelvin,
                       "sundberg-cooper" => spring .+ damper .+ kelvin .+ creep)) do (law, compliance)
            own = Obliqua.complex_modulus(ω, complex([μ0]), [η]; material=law, α, Δ, ηK_ratio=r)[1, :]
            reference = 1 ./ compliance
            for part in (real, imag)
                error = abs.(part.(own) .- part.(reference)) ./ abs.(part.(reference))
                @testset "$law, α = $α, $part" begin @test all(error .< 1e-12) end
                worst .= max.(worst, error)
            end
            [real(reference) imag(reference) real(own) imag(own)] ./ μ0
        end
        hcat(columns...)
    end
    haskey(ENV, "OBLIQUA_PLOT_DIR") &&              # for material_plots.py, the laws with α = 0.3
        writedlm(joinpath(ENV["OBLIQUA_PLOT_DIR"], "rheology.csv"), [ω .* τ tables[2] worst], ',')
end
