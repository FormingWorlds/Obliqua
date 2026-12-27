# Kinds of the gaps of a face grid (included in module Veitchii). The gap rows (`face_gap_rows`, `slaved_gap_rows`)
# decide the kind of every gap and store it with the data its heating and its midpoint value need; `cell_heating`,
# `cell_stage` and `cell_cost` dispatch on the kind. The fitted kind is defined with its rule (test/veitchii_fitted.jl).

"""
    GapCell

Kind of a gap i -> i+1 of the face grid, with the data of its heating (`cell_heating`) and of its midpoint value in
the error estimate (`cell_stage`).
"""
abstract type GapCell end

"Interface between two pieces: link rows, no width."
struct LinkCell <: GapCell end

"Hermite-Simpson cell on the full state, material at the midpoint."
struct PlainCell <: GapCell end

"Trapezoidal cell on the full state (`cell_rule = :trapezoid`)."
struct TrapezoidCell <: GapCell end

"Inviscid cell, condensed in the variables (U, Phi, D, Psi~) with the cell's density slope (inviscid.jl)."
struct InviscidCell <: GapCell end

"""
    SlavedCell

Cell between two slaved nodes: Hermite-Simpson on the reduced state (slots `slow`), with the slaving maps (`Ha`, `Hm`,
`Hb`) and reduced matrices (`Ba`, `Bm`, `Bb`) of the cell at a, m and b, class `cls` and non-dimensional size `h`.
"""
struct SlavedCell <: GapCell
    cls::Symbol
    h::Float64
    slow::Vector{Int}
    fast::Vector{Int}
    Ha::Matrix{ComplexF64}
    Hm::Matrix{ComplexF64}
    Hb::Matrix{ComplexF64}
    Ba::Matrix{ComplexF64}
    Bm::Matrix{ComplexF64}
    Bb::Matrix{ComplexF64}
end

"""
    EndCell

Cell between a slaved node and a full one (`decoupled_cell`): the slaved cell's data, the reduced matrices at a, m and
b (`Ba`, `Bm`, `Bb`) and the end layer of each full node (`ea`, `eb`; `nothing` at a slaved node, `end_layer`).
"""
struct EndCell{EA,EB} <: GapCell
    cls::Symbol
    h::Float64
    slow::Vector{Int}
    fast::Vector{Int}
    Ha::Matrix{ComplexF64}
    Hm::Matrix{ComplexF64}
    Hb::Matrix{ComplexF64}
    Ba::Matrix{ComplexF64}
    Bm::Matrix{ComplexF64}
    Bb::Matrix{ComplexF64}
    ea::EA
    eb::EB
end

"Cell between two slaved inviscid nodes: the slaved cell's data `s` and c = 4 pi G rho at a, m, b (Psi~ = Psi + c U)."
struct InvSlavedCell <: GapCell
    s::SlavedCell
    c::NTuple{3,Float64}
end

"Inviscid end cell (`decoupled_cell` on the cell variables): the end cell's data `e` and c = 4 pi G rho at a, m and b."
struct InvEndCell{E<:EndCell} <: GapCell
    e::E
    c::NTuple{3,Float64}
end

"""
    cell_heating(c, fs, sol, i, ch, ω; layer_tol, T=nothing) -> 4 channels

Heating of gap i (shear, bulk, Darcy, drag; W per |U_T|^2) by the rule of its kind. A rule built on Simpson's rule
fills the 4 x 5 matrix `T` if given: r^2 times the densities at the lower node, the middle and the upper node, and the
end layers at the two nodes. The other rules leave it as it is.
"""
cell_heating(::PlainCell, fs, sol, i::Int, ch, ω::Real; layer_tol::Real = 1e-12, T = nothing) =
    fs.pieces[fs.grid.piece[i+1]].cls === :fluid ? fluid_cell_heating(fs, sol, i, ch, ω; T = T) :
    simpson_cell_heating(fs, sol, i, ch, ω; T = T)
function cell_heating(::TrapezoidCell, fs, sol, i::Int, ch, ω::Real; layer_tol::Real = 1e-12, T = nothing)
    fs.pieces[fs.grid.piece[i+1]].cls === :inviscid && return inviscid_cell_heating(fs, sol, i, ch, ω)
    return midpoint_cell_heating(fs, sol, i, ch, ω)
end
cell_heating(::InviscidCell, fs, sol, i::Int, ch, ω::Real; layer_tol::Real = 1e-12, T = nothing) =
    inviscid_cell_heating(fs, sol, i, ch, ω)
cell_heating(c::SlavedCell, fs, sol, i::Int, ch, ω::Real; layer_tol::Real = 1e-12, T = nothing) =
    slaved_cell_heating(fs, sol, i, c, ch, ω; T = T)
cell_heating(c::EndCell, fs, sol, i::Int, ch, ω::Real; layer_tol::Real = 1e-12, T = nothing) =
    decoupled_cell_heating(fs, sol, i, c, ch, ω; T = T)
cell_heating(c::InvSlavedCell, fs, sol, i::Int, ch, ω::Real; layer_tol::Real = 1e-12, T = nothing) =
    inviscid_slaved_heating(fs, sol, i, c, as_chain(ch), ω)
cell_heating(c::InvEndCell, fs, sol, i::Int, ch, ω::Real; layer_tol::Real = 1e-12, T = nothing) =
    inviscid_end_heating(fs, sol, i, c, as_chain(ch), ω)

"""
    cell_stage(c, fs, sol, i, ch) -> non-dimensional full state

Value of the solution of gap i at its midpoint by the rule of its kind (the prolongation of the error estimate).
"""
cell_stage(::Union{PlainCell,TrapezoidCell}, fs, sol, i::Int, ch; scratch = nothing) =
    simpson_stage(fs, sol, i, ch; scratch = scratch)
cell_stage(::InviscidCell, fs, sol, i::Int, ch; scratch = nothing) = inviscid_stage(fs, sol, i, ch; scratch = scratch)
cell_stage(c::SlavedCell, fs, sol, i::Int, ch; scratch = nothing) = slaved_stage(sol, i, c)
cell_stage(c::EndCell, fs, sol, i::Int, ch; scratch = nothing) = decoupled_stage(sol, i, c)
cell_stage(c::InvSlavedCell, fs, sol, i::Int, ch; scratch = nothing) = inviscid_slaved_stage(sol, i, c)
cell_stage(c::InvEndCell, fs, sol, i::Int, ch; scratch = nothing) = inviscid_end_stage(sol, i, c)

"""
    cell_cost(c, fitted_cost) -> Float64

Relative cost of gap i in the grid adaptation: 0 for a link, `fitted_cost` for a fitted cell, 1 otherwise.
"""
cell_cost(::GapCell, fitted_cost::Real) = 1.0
cell_cost(::LinkCell, fitted_cost::Real) = 0.0
