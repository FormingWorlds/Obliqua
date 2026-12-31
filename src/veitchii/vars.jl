# Change of variables of a point of the column (included in module Veitchii): the physical state, the stored state of
# a node and the variables of its cells.

"""
    PointVars

Change of variables at one point of a column. Every class stores its physical state y (slot order) at its nodes and
uses it in its cells, except the inviscid class: its nodes store the dynamic pressure D = a U - ρ Phi - X (a = ρ g) in
the slot of X, and its cells use Psi~ = Psi + c U (c = 4 pi G ρ), in every spheroidal block (U, Phi, X or D, Psi).
Fields non-dimensional; `nb` blocks carry the change, and `nb = 0` is the identity (`NOVARS`), which does no
arithmetic. The maps, used at every site that crosses between the three:
- `physical(v, z)`: y of a stored state z;
- `tocell(v, z)`, `tostored(v, w)`: the cell variables w of z, and back;
- `stored_rows!(v, R)`: rows acting on y rewritten in place to act on z (R T, X = a U - ρ Phi - D);
- `cell_rows!(v, R)`: rows acting on w rewritten in place to act on z (R S, Psi~ = Psi + c U);
- `stored_embedding!(v, E)`: a map onto w turned in place into a map onto z.
"""
struct PointVars
    ρ::Float64
    a::Float64
    c::Float64
    nb::Int
end

"The identity change of variables, of a class that stores its physical state."
const NOVARS = PointVars(0.0, 0.0, 0.0, 0)

"""
    point_vars(cls, mt, ch, sc) -> PointVars

Change of variables of a point of class `cls` and material `mt` in a chain `ch` (or degree) with scales `sc`.
"""
point_vars(cls::Symbol, mt, ch, sc) =
    cls === :inviscid ? PointVars(inviscid_coeffs(mt, sc)..., nblocks(as_chain(ch))) : NOVARS

function physical(v::PointVars, z::AbstractVector)
    v.nb == 0 && return z
    y = copy(z)
    for b in 1:v.nb
        o = 4(b - 1)
        y[o+3] = v.a * z[o+1] - v.ρ * z[o+2] - z[o+3]
    end
    return y
end

function tocell(v::PointVars, z::AbstractVector)
    v.nb == 0 && return z
    y = Vector{ComplexF64}(z)
    for b in 1:v.nb
        o = 4(b - 1); y[o+4] += v.c * y[o+1]
    end
    return y
end

function tostored(v::PointVars, w::AbstractVector)
    v.nb == 0 && return w
    y = Vector{ComplexF64}(w)
    for b in 1:v.nb
        o = 4(b - 1); y[o+4] -= v.c * y[o+1]
    end
    return y
end

function stored_rows!(v::PointVars, R::AbstractMatrix; offset::Int = 0)
    for b in 1:v.nb
        o = offset + 4(b - 1)
        @views R[:, o+1] .+= v.a .* R[:, o+3]
        @views R[:, o+2] .-= v.ρ .* R[:, o+3]
        @views R[:, o+3] .*= -1
    end
    return R
end

function cell_rows!(v::PointVars, R::AbstractMatrix)
    for b in 1:v.nb
        o = 4(b - 1)
        @views R[:, o+1] .+= v.c .* R[:, o+4]
    end
    return R
end

function stored_embedding!(v::PointVars, E::AbstractMatrix)
    for b in 1:v.nb
        o = 4(b - 1); E[o+4, :] .-= v.c .* E[o+1, :]
    end
    return E
end
