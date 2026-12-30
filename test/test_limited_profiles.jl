const TIER = :unit

using Test
using Obliqua.common: face_closure, limited_at, limited_faces

@testset "Material profiles across layer boundaries" begin
    rb = collect(0.0:1000:5000) # m
    rc = (rb[1:end-1] + rb[2:end]) / 2

    @testset "Constant density and a sharp interface" begin
        density = [4000, 4000, 3300, 3300, 3300] # kg/m³
        left, right = limited_faces(rc, rb, density, false)
        @test left == density[1:end-1]
        @test right == density[2:end]
        @test limited_at(density, left, right, false, rc, rb, 1, rb[1]) == first(density)
        @test limited_at(density, left, right, false, rc, rb, 5, rb[end]) == last(density)

        # A density step keeps the viscosity discontinuous at the same face.
        viscosity = 1e17 .* exp.(-[0, 0, 1, 2, 3])
        closure = face_closure(rc, (density, viscosity), (false, true))
        @test closure ≈ [0, 0, 1, 1] rtol = 1e-12
        below, above = limited_faces(rc, rb, viscosity, true, closure)
        @test below[2] ≈ viscosity[2] rtol = 1e-12
        @test above[2] ≈ 1e17 * exp(-0.5) rtol = 1e-12
    end

    @testset "Smooth density and viscosity gradients" begin
        for (profile, logarithmic) in ((r -> 4000 - r / 10, false), (r -> 1e17 * exp(-r / 1000), true))
            v = profile.(rc)
            left, right = limited_faces(rc, rb, v, logarithmic)
            @test left[2:3] ≈ profile.(rb[3:4]) rtol = 1e-12
            @test right[2:3] ≈ left[2:3] rtol = 1e-12
            for x in (2100, 2900)
                @test limited_at(v, left, right, logarithmic, rc, rb, 3, x) ≈ profile(x) rtol = 1e-12
            end
        end
    end

    @testset "A linear gradient across unequal layers" begin
        edges = [0, 400, 1000, 2500, 3000, 5000] # m
        centres = (edges[1:end-1] + edges[2:end]) / 2
        density = 4000 .- centres ./ 10 # kg/m³
        left, right = limited_faces(centres, edges, density, false)
        @test left[2:3] ≈ [3900, 3750] rtol = 1e-12
        @test right[2:3] ≈ [3900, 3750] rtol = 1e-12
    end

    @testset "Partial closure and a change of sign" begin
        # The neighbours each change by 1 across a central jump of 4.
        contrast = [1, 2, 6, 7, 7]
        closure = face_closure(rc, (contrast,), (false,))
        @test closure[2] ≈ 1 / 4 rtol = 1e-12
        left, right = limited_faces(rc, rb, contrast, false, closure)
        @test (left[2] + right[2]) / 2 ≈ 4 rtol = 1e-12
        @test right[2] - left[2] ≈ 3 * (1 - 1 / 4) rtol = 1e-12
        # Neighbour jumps of 1 and 3 give weights of 3 and 1 for the face values 2.5 and 4.5.
        left, right = limited_faces(rc, rb, [1, 2, 6, 9, 9], false)
        @test left[2] ≈ 3 rtol = 1e-12
        @test right[2] ≈ 3 rtol = 1e-12
        signed = [-2, -1, 0, 1, -1]
        @test all(iszero, face_closure(rc, (signed,), (true,)))
        @test limited_faces(rc, rb, signed, true) == (signed[1:end-1], signed[2:end])
    end
end
