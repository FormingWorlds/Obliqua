# Nodes on cell faces between the breakpoints of the column (included in module Veitchii).
#
# Every breakpoint is a node. Where the class or the drag changes, the breakpoint carries two nodes at the same radius,
# one per side, joined by the interface conditions (a "link" of zero length). Inside a piece the nodes follow a spacing
# law: the exponential law of Obliqua's grid (dr_min at the surface, dr_max at the CMB), so that at equal
# dr_min / dr_max the node count is that of the present grid plus the breakpoints.

"""
    exp_coordinate(r, rC, R, a) -> ξ

Coordinate of Obliqua's exponential grid: r = R + (r_C - R) (exp(a ξ) - 1) / (exp(a) - 1), ξ = 0 at R and 1 at r_C,
a = log(dr_max / dr_min).
"""
exp_coordinate(r, rC, R, a) = log1p((R - r) / (R - rC) * expm1(a)) / a
exp_radius(ξ, rC, R, a) = R + (rC - R) * expm1(a * ξ) / expm1(a)

"""
    FaceGrid

Node radii (`r`), the piece of each node, and for each gap i -> i+1 whether it is a link (two nodes at one radius, an
interface) or a cell. `types` is the class of each node's piece.
"""
struct FaceGrid
    r::Vector{Float64}
    piece::Vector{Int}
    types::Vector{Symbol}
    link::Vector{Bool}
end

"""
    face_grid(pieces, dr_min, dr_max; min_cells=1) -> FaceGrid

Nodes on the faces of cells inside each piece, spaced by the exponential law of Obliqua's grid (the number of cells of
a piece is its share of that grid's cell count, at least `min_cells`, with the cells uniform in the grid coordinate),
and a double node wherever two neighbouring pieces differ in class, drag or bulk treatment. Other neighbouring pieces
share their breakpoint node: the material is continuous there (a kink of the interpolation).
"""
function face_grid(pieces::Vector{ColumnPiece}, dr_min::Real, dr_max::Real; min_cells::Int = 1)
    check_arg(dr_max > dr_min > 0, "face_grid: need dr_max > dr_min > 0, got $dr_min, $dr_max")
    rC, R = pieces[1].lo, pieces[end].hi
    a = log(dr_max / dr_min)
    # cells of the exponential grid over the whole column (N faces, N - 1 cells)
    Ncell = Int(ceil((R - rC) / dr_min * a / (exp(a) - 1))) - 1
    r = Float64[]; pc = Int[]; link = Bool[]
    for (j, P) in enumerate(pieces)
        ξlo, ξhi = exp_coordinate(P.lo, rC, R, a), exp_coordinate(P.hi, rC, R, a)
        nc = max(min_cells, Int(ceil((ξlo - ξhi) * Ncell - 1e-9)))
        xs = [exp_radius(ξlo + (ξhi - ξlo) * q / nc, rC, R, a) for q in 0:nc]
        xs[1] = P.lo; xs[end] = P.hi
        if j == 1
            append!(r, xs); append!(pc, fill(j, nc + 1)); append!(link, fill(false, nc))
        else
            Q = pieces[j-1]
            if same_treatment(Q, P)
                # shared node at a kink: continue from the last node
                append!(r, xs[2:end]); append!(pc, fill(j, nc)); append!(link, fill(false, nc))
            else
                # interface (treatment change or profile step): a second node at the breakpoint, joined by a link
                push!(link, true)
                append!(r, xs); append!(pc, fill(j, nc + 1)); append!(link, fill(false, nc))
            end
        end
    end
    types = [pieces[q].cls for q in pc]
    return FaceGrid(r, pc, types, link)
end

"""
    cell_faces(fg) -> (r_cells, cells)

Cell boundaries of the face grid without the zero-length links (for heating profiles and `cell_average`), and the
index i of the gap i -> i+1 of each cell.
"""
function cell_faces(fg::FaceGrid)
    cells = [i for i in 1:length(fg.r)-1 if !fg.link[i]]
    rcell = vcat(fg.r[cells[1]], [fg.r[i+1] for i in cells])
    return rcell, cells
end
