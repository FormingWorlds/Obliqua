# Veitchii: tidal response of the whole interior (solid, mush and fluid layers from the core to the surface) in one
# radial column on face nodes, for a forcing of degree n at frequency σ. Not for direct execution.
#
# The column is the relaxation problem of fluid1d_relax (van Dijk et al. 2026) on a different discretisation: nodes on
# the cell faces with the class boundaries located exactly, slaved cells in the mush and fluid runs (the fast compaction
# and drag shear modes eliminated per cell), and a grid adapted to a tolerance on Im k and the heating. One call returns
# the Love number and the heating per layer and channel (shear, bulk, Darcy, drag); run_tides combines calls over the
# tidal spectrum (driver.jl, segments.jl).
#
# Files:
#   material.jl   interior profile at any radius, class pieces (fluid, mush, solid), material at a point
#   grid.jl       face grid of the pieces
#   cells.jl      cell equations (trapezoid, Hermite-Simpson), scales, interface links
#   cellkinds.jl  kinds of the gaps (link, plain, slaved, end, ...) and the dispatch of their heating and midpoint value
#   chain.jl      node matrices and links of a chain of degrees
#   coriolis.jl   rotating chains: toroidal blocks and the Coriolis coupling
#   inviscid.jl   inviscid fluid nodes: tangential motion eliminated, four states per degree
#   sweep.jl      block recursion (Henyey) over the nodes
#   work.jl       storage reused across the solves of a column (matrices by size, elimination storage)
#   solve.jl      face_spec, core and surface rows, face_solve
#   seed.jl       seed sphere at the bottom of a core-resolved column: mass, core solution and toroidal rows
#   heating.jl    heating per channel, energy closure
#   slaved.jl     slaved runs of mush (optionally fluid) nodes, decoupled end cells, and the gap rows of the production rule
#   adapt.jl      error estimate and grid adaptation
#   static.jl     equilibrium tide of a fluid column (the static response)
#   forced.jl     response to a unit forcing at one frequency, adapted grid per output folder
#   degrees.jl    chain length per forcing frequency: classes, band rungs and their state per output folder
#   gas.jl        gas class: hydrostatic ideal-gas piece above the ground, gas law, top conditions
#   gasheat.jl    slaved gas cells under a heating source: the particular part of the fast states

if (abspath(PROGRAM_FILE) == @__FILE__)
    thisfile = @__FILE__
    error("The file '$thisfile' is not for direct execution")
end

module Veitchii

    using ..constants
    using ..common
    using ..column
    using ..common.helper: check_arg, check_option, tidal_work

    using LinearAlgebra
    using Printf
    using SpecialFunctions: AmosException

    export face_spec, face_solve, rotating_chain, face_solve_column, adapt_nodes, with_nodes, forced_response, column_grid,
           heated_response
    export gas_profile, with_gas, gas_surface, gas_heating_work

    include("material.jl")
    include("grid.jl")
    include("vars.jl")
    include("cells.jl")
    include("cellkinds.jl")
    include("chain.jl")
    include("coriolis.jl")
    include("inviscid.jl")
    include("sweep.jl")
    include("work.jl")
    include("solve.jl")
    include("seed.jl")
    include("heating.jl")
    include("slaved.jl")
    include("invslaved.jl")
    include("turning.jl")
    include("adapt.jl")
    include("static.jl")
    include("forced.jl")
    include("formchoice.jl")
    include("degrees.jl")
    include("gas.jl")
    include("gasheat.jl")

end
