# Radial column equations shared by fluid1d_relax and Veitchii: storage slots, conditions at the faces between node
# classes (solid, mush, fluid) and the left null space used for the core rows. Not for direct execution.

if (abspath(PROGRAM_FILE) == @__FILE__)
    thisfile = @__FILE__
    error("The file '$thisfile' is not for direct execution")
end

module column

    using LinearAlgebra

    export SU, SV, SΦ, SP, SX, SY, SΨ, SR, Y6, Y8, node_slots, unit8
    export interface_conditions, continuity_conditions, interface_step, left_null_rows

    # storage slots: U 1, V 2, Phi 3, P 4, X 5, Y 6, Psi 7, W 8 (W = phi R, the melt flux)
    const SU, SV, SΦ, SP, SX, SY, SΨ, SR = 1, 2, 3, 4, 5, 6, 7, 8

    # get_A permutations: Y[k] is the slot that standard component k (U, V, y3, y4, y5, y6[, P, W]) occupies
    const Y6 = [1, 2, 4, 5, 3, 6]          # 6-state order U, V, Phi, X, Y, Psi
    const Y8 = [1, 2, 5, 6, 3, 7, 4, 8]    # 8-state order U, V, Phi, P, X, Y, Psi, W


    """
        node_slots(t)

    Storage slots carried by a node of type `t`: all eight for a mush, the six non-porous slots [1, 2, 3, 5, 6, 7]
    (U, V, Phi, X, Y, Psi) for a solid or fluid node, and (U, Phi, X, Psi) for an inviscid fluid node (no shear stress,
    V follows from the other states). Each node keeps its own size in the recursion.
    """
    node_slots(t::Symbol) = t === :mush ? collect(1:8) : t === :inviscid ? [SU, SΦ, SX, SΨ] : [SU, SV, SΦ, SX, SY, SΨ]


    """Unit vector e_s of C^8 (8-slot storage order)."""
    unit8(s::Int) = (v = zeros(8); v[s] = 1.0; v)


    """
        interface_conditions(lo, hi; slip=:freeslip, pores=:open) -> (up, low)

    Conditions l . y- = g . y+ (pairs (l, g) of 8-slot vectors) at the face between a node of type `lo` (below) and
    `hi` (above), with the melt flux W = phi R in slot 8 of a mush node. A condition keeps the row of the component
    whose continuity it replaces:

    - `up`  : the M-/2 rows of block row n, i.e. the upper-half slots of the node below: U, V, Phi and, for a mush
              below, slot 4 (P).
    - `low` : the M+/2 rows of block row n+1, i.e. the lower-half slots of the node above: X, Y, Psi and, for a mush
              above, slot 8 (W).

    In total x = (M- + M+)/2 conditions. A one-sided porous pair (P, W) gives one condition, placed in the row of its
    free member: at the top of a mush (slot 4 of block row n) and at its base (slot 8 of block row n+1). Two nodes of
    the same type have no face (every component is continuous, `continuity_conditions`); this throws for them.
    """
    function interface_conditions(lo::Symbol, hi::Symbol; slip::Symbol = :freeslip, pores::Symbol = :open)
        lo !== hi || throw(ArgumentError("interface_conditions: no face between two nodes of type $lo"))
        z8 = zeros(8)
        # continuity of slot s: e_s . y- = e_s . y+ (the row of an ordinary cell, L = G = I)
        cont(s) = (unit8(s), unit8(s))
        rows = Dict(s => cont(s) for s in (SU, SV, SΦ, SX, SY, SΨ))
        # the 4th and 8th rows of block rows n and n+1 are only present for a mush below or above, respectively
        r4 = r8 = nothing
        isfl(t) = t === :fluid || t === :inviscid
        shear(t) = t !== :inviscid                  # carries the tangential pair (V, Y)

        # top of a porous layer (slot 4, block row n)
        if lo === :mush
            if pores === :open && isfl(hi)
                # open pores: pore pressure = fluid pressure, P- + X+ = 0 (P- = -X+, the fluid's sigma_rr)
                r4 = (unit8(SP), -unit8(SX))
                # the melt leaving the pores enters the fluid: U- + W- = U+ (replaces U continuity)
                rows[SU] = (unit8(SU) + unit8(SR), unit8(SU))
            else
                # closed pores: no Darcy flux through the face, W- = 0 (P- is free)
                r4 = (unit8(SR), z8)
            end
        end
        # base of a porous layer (slot 8, block row n+1)
        if hi === :mush
            if pores === :open && isfl(lo)
                # open pores, mirror image: P+ + X- = 0 and U- = U+ + W+
                r8 = (-unit8(SX), unit8(SP))
                rows[SU] = (unit8(SU), unit8(SU) + unit8(SR))
            else
                # closed pores: W+ = 0 (P+ is free)
                r8 = (z8, unit8(SR))
            end
        end
        # free slip at a solid/mush <-> fluid face: zero shear traction on both sides, V may jump; next to an inviscid
        # node always (it has no shear traction and no V to match)
        if (slip === :freeslip && isfl(lo) != isfl(hi)) || !shear(lo) || !shear(hi)
            rows[SV] = (unit8(SY), z8)          # Y- = 0 replaces V continuity (V row of block row n)
            rows[SY] = (z8, unit8(SY))          # Y+ = 0 replaces Y continuity (Y row of block row n+1)
        end
        up = shear(lo) ? [rows[SU], rows[SV], rows[SΦ]] : [rows[SU], rows[SΦ]]
        length(node_slots(lo)) == 8 && push!(up, r4)
        low = shear(hi) ? [rows[SX], rows[SY], rows[SΨ]] : [rows[SX], rows[SΨ]]
        length(node_slots(hi)) == 8 && push!(low, r8)
        return up, low
    end


    """
        continuity_conditions(t) -> (up, low)

    Conditions between two nodes of the same type `t` (a change of drag or material only): every slot continuous, in
    the row layout of `interface_conditions`.
    """
    function continuity_conditions(t::Symbol)
        cont(s) = (unit8(s), unit8(s))
        t === :inviscid && return [cont(SU), cont(SΦ)], [cont(SX), cont(SΨ)]
        mush = length(node_slots(t)) == 8
        up = [cont(s) for s in (mush ? (SU, SV, SΦ, SP) : (SU, SV, SΦ))]
        low = [cont(s) for s in (mush ? (SX, SY, SΨ, SR) : (SX, SY, SΨ))]
        return up, low
    end


    """
        interface_step(C, D, up, low, slo, shi) -> (Ĉu, D̂u, Ĉl, D̂l)

    Cell equation of a face with conditions (up, low): C^ = L C_n, D^ = G D_{n+1}, with L and G
    restricted to the active slots slo (node below) and shi (node above). The rows of `up` form the part that goes
    into block row n (u) and the rows of `low` the part that goes into block row n+1 (l).
    """
    function interface_step(C, D, up, low, slo, shi)
        # stack the condition vectors, restricted to the active slots of each side, into matrices
        mat(cs, k, sl) = permutedims(reduce(hcat, [c[k][sl] for c in cs]))
        Lu, Gu, Ll, Gl = mat(up, 1, slo), mat(up, 2, shi), mat(low, 1, slo), mat(low, 2, shi)
        # l . y- = g . y+ with y- = C y_n, y+ = -D y_{n+1}  =>  (l C) y_n + (g D) y_{n+1} = 0
        return Lu * C, Gu * D, Ll * C, Gl * D
    end


    """
        left_null_rows(J; strict=true) -> Matrix

    Rows spanning the left null space of the full-column-rank matrix J (B J = 0, as `permutedims(nullspace(transpose(J)))`),
    computed from J with every column scaled to unit norm. The scaling leaves the null space unchanged; without it the
    regular core solutions of a small core at high degree, whose norms differ by about (r_C / R)^n, fall below the rank
    tolerance of `nullspace` and the core gets one row too many. If J has lost rank: an error, or `nothing` with
    `strict = false`.
    """
    function left_null_rows(J::AbstractMatrix; strict::Bool = true)
        Js = J ./ transpose([max(norm(c), floatmin(Float64)) for c in eachcol(J)])
        B = permutedims(nullspace(transpose(Js)))
        size(B, 1) == size(J, 1) - size(J, 2) && return B
        strict || return nothing
        error("left_null_rows: core solutions of rank $(size(J, 1) - size(B, 1)) instead of $(size(J, 2))")
    end

end
