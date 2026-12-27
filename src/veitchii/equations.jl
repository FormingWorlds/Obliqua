# Column equations of Veitchii only (included in module Veitchii): the CMB of a static liquid core and the tangential
# Darcy displacement. The slots and face conditions shared with fluid1d_relax are in ../column.jl.

    """
        liquid_core_rows(Ic6, t1) -> (B, K, J, Yc)

    The CMB of a static liquid core as an interface ("Fluid core -> solid, mush or fluid (free slip)").                         # Is this not identical to just calling nullspace on the 6x3 I_C? 
    The core is the 4-state (U, X, Phi, Psi) with its two regular solutions Yc (4x2,
    eq:IC_liquid): columns 1 and 3 of Obliqua's liquid I_C (get_Ic in the 6-slot order U, V, Phi, X, Y, Psi),
    restricted to those components; column 2 of that I_C is the pure tangential slip (V only).

    Conditions on the mantle-side face value y+ = y(r_C) (slots of node type t1) and the core weights a:
        S_c y+ - Yc a = 0     continuity of U, X, Phi, Psi (4 rows)
        e_Y . y+ = 0          free slip: no shear traction on the mantle side (V free)
        e_R . y+ = 0          mush only: closed pores at the CMB (P free)
    written as K y+ + J a = 0 with J (m x 2). Eliminating a with N, a basis of the left null space of J (N J = 0),
    gives B_1 = N K with m - 2 = M/2 rows (3 for a solid/fluid node, 4 for a mush).
    """
    function liquid_core_rows(Ic6, t1::Symbol)
        # rows U (slot 1), X (slot 4), Phi (slot 3), Psi (slot 6) of the 6-slot I_C; columns 1 and 3 (regular solutions)
        Yc = Ic6[[1, 4, 3, 6], [1, 3]]
        sl = node_slots(t1)
        loc(s) = findfirst(==(s), sl)
        rowsK = Vector{Vector{ComplexF64}}(); rowsJ = Vector{Vector{ComplexF64}}()
        for (k, s) in enumerate((SU, SX, SΦ, SΨ))
            # mantle component s minus the core's: y+_s - (Yc a)_k = 0
            v = zeros(ComplexF64, length(sl)); v[loc(s)] = 1
            push!(rowsK, v); push!(rowsJ, -Yc[k, :])
        end
        # free slip (Y = 0) and, for a mush, closed pores (R = 0): conditions on the mantle side only
        extra = t1 === :mush ? (SY, SR) : (SY,)
        for s in extra
            v = zeros(ComplexF64, length(sl)); v[loc(s)] = 1
            push!(rowsK, v); push!(rowsJ, zeros(ComplexF64, 2))
        end
        K = permutedims(reduce(hcat, rowsK)); J = permutedims(reduce(hcat, rowsJ))
        # rows of N span the left null space of J, so N (K y + J a) = N K y = 0 for every core state
        Nl = left_null_rows(J)
        return (B = Nl * K, K = K, J = J, Yc = Yc)
    end


    """
        darcy_y9(k, ω, ϕ, ηl, r, ρl, g, y1, y5, y7, y8)

    Tangential displacement of the melt relative to the matrix, y9, from the tangential component of Darcy's law, with
    y8 = R the radial relative displacement: y9 = i k / (ω ϕ ηl r) (ρl g y1 - ρl y5 + ρl g y8 + y7). The same law as
    `common.darcy_w9` in the flux variables (w9 = ϕ y9, W = ϕ R).
    """
    darcy_y9(k, ω, ϕ, ηl, r, ρl, g, y1, y5, y7, y8) = 1im * k / (ω * ϕ * ηl * r) * (ρl * g * y1 - ρl * y5 + ρl * g * y8 + y7)
