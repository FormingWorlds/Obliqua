```@meta
CollapsedDocStrings = true
```

# Veitchii L3: discretisation and error control

The forms chosen in [L2](@ref "Veitchii L2: where a reduction is used") become one block system on the nodes of a
grid. This level states the cells and how the grid is adapted.

## Nodes, cells and links

- **Nodes on cell faces.** The unknowns are the states at the nodes. Every class boundary (solid, mush, fluid) and
  every face where the profile steps is a node. An interface is a pair of nodes at one radius, a **link**, joined by
  the interface conditions (continuity, free slip, open or closed pores). The core-mantle boundary or seed and the
  surface are nodes too.
- **Gas nodes.** The nodes of a gas piece are the levels of its profile below `x_top`, plus `x_top`. Each gap between
  two levels is cut evenly into cells no wider than `1/per_H` scale heights (`with_gas`, default `per_H = 20`). The
  gas grid is not adapted (below): its cells stay as the levels and `per_H` set them.
- **Cells.** Between two nodes of one piece the equations are integrated by a Hermite-Simpson cell: the cubic
  through the two node states and their derivatives, with the material at the cell midpoint. Its error falls as h⁴ in
  the cell size h where the solution is smooth.

| Cell kind | Between | Carries |
| :--- | :--- | :--- |
| plain | two full nodes of a solid, mush or viscous fluid | the full state, Hermite-Simpson |
| inviscid | two full inviscid nodes | (U, Φ, D, Ψ̃), Hermite-Simpson on the cell's own density slope |
| gas | two full gas nodes | (U, Φ, D, Ψ̃) with the gas law and the heating source, Hermite-Simpson |
| slaved | two slaved nodes | x, Hermite-Simpson on x′ = B x |
| end | a full and a slaved node | the layer in closed form and x |
| link | two nodes at one radius | the interface conditions |

**Heating.** Each kind integrates its dissipation in its own way: Simpson's rule on the node states (solid, mush),
the derivative of the quadratic (viscous fluid), the energy flux through the faces (full and end inviscid cells), and
Simpson's rule on the rebuilt states (slaved inviscid cells). A gas cell of any kind takes the energy flux through its
faces: the drag by Simpson's rule on the motion (in an end cell with the layer in closed form), and the rest, the
radiative damping, in the bulk channel. Under heating the work of the heating on the motion is added back to it
(`gas_cell_work`). In an end cell that work is Simpson's rule on the states of the slow manifold plus the layer in
closed form: the divergence of the layer integrates to its jump in U, of order 1/σ under heating, and Simpson's rule
on the node values put the heating work of the test gas 7.7e-2 low at 4 cells per scale height
(`heated_end_work`).

!!! details "Evidence: the heating rule of inviscid cells"
    On the molten and PREM columns from 1e-6 to 1e-13 rad/s, each inviscid heating rule is the more accurate of the two in
    the cells it is used for (against the grid with its cells cut in four), wherever those cells carry more than 1e-4 of
    the heating: the face flux on full cells at 1e-6 and 1e-7 rad/s (2 to 10 times closer), Simpson's rule on slaved cells
    from 1e-9 rad/s down (60 to 2000 times closer), where the flux of a slaved node is a small difference of large terms.

## Goal-oriented grid adaptation

The scales of a tidal response differ by orders of magnitude across a planet and move with the frequency. A uniform grid
fine enough for the finest layer wastes nodes everywhere else, and a cell across a kink of the profile converges at an
order that depends on where the kink sits. The user wants a few numbers (k, Im k, the heating) to a tolerance, so the
grid is adapted to the error in those **goals**: the residual of the solution in a finer discretisation, weighted by
the adjoint (the sensitivity of the goal to each equation).

`face_error_estimate` compares the solution on the grid G with a grid G2 that halves
every cell and also splits it at the kinks inside it, so that the cells of G2 are smooth:

1. The solution on G is carried to G2: node values are kept, and a new midpoint takes the cell's own fourth-order
   stage value.
2. Its residual in the equations of G2, weighted by the adjoint of k on G2 (one transposed banded solve), gives
   k(G) − k(G2) exactly, as the problem is linear. The part that comes from one cell of G is that cell's share of the
   error. The total heating gets its shares the same way.
3. `target_sizes` splits a cell with share η and cost w into n ∝ (η / w)^(1/5) cells (the error of a fourth-order
   cell falls as n⁻⁴), scaled so that the predicted error meets `grid_tol` for each goal: |k|, Im k and the total
   heating. A cell takes the smallest size any goal asks for, at least `hmin` = 10 m. A column without dissipation
   (Im k zero to rounding) is adapted to |k| alone.
4. `adapt_nodes` repeats this from a coarse start (`coarse_start`: steps of at most 1/128 of the column in every
   piece), three passes, then estimates the result again and refines (never coarsens) while the estimate is above
   `grid_tol`, at most `GRID_CHECKS` = 3 times. The log gives the estimated error of the returned grid and warns when
   it is above `grid_tol`.

The goals are estimated at up to five frequencies across the spectrum of a call (`goal_frequencies`), and at the
frequency of the largest |Im k| of each kind of chain in the previous call (`PEAKS`), where Im k is most sensitive. With
rotation the estimate uses chains up to degree 6 (`GRID_NMAX`). The grid of one call starts the next call of the same
output folder.

!!! details "Example: grids that follow the physics"
    The figure below shows the node spacing that Veitchii chooses for two test columns at three frequencies
    each (median cell sizes from the same grids):

    - In the mush test column (a solid mantle with thin mush layers at its base and under an inviscid ocean), the solid
      takes cells of about 85 km at 10⁻⁴ and 10⁻⁸ rad/s and 43 km at 10⁻¹² rad/s. The mush layers take cells of 2 to 5 km,
      down to 13 m at their edges, and the ocean cells of 16 km.
    - In the molten column (a solid inner core under a magma ocean), the inner core needs ever finer cells as the
      frequency falls: 109 km at 10⁻⁶ rad/s, 24 km at 10⁻⁹ rad/s and 4 km at 10⁻¹² rad/s, where it holds 242 of the 335
      nodes. The magma ocean above it keeps cells of about 75 km at every frequency, with single nodes at the knots of its
      profile and at the zeros of its buoyancy frequency.

    ```@raw html
    <div class="vx-fig">
    <img class="display-light-only" src="../../assets/veitchii/veitchii_grids.svg" alt="Node spacing of the adapted grids of the mush test column and the molten column at three frequencies each.">
    <img class="display-dark-only" src="../../assets/veitchii/veitchii_grids_dark.svg" alt="Node spacing of the adapted grids of the mush test column and the molten column at three frequencies each.">
    </div>
    ```

    **How to read the plot.** Each line is one adapted grid (`grid_tol = 1e-3`, degree 2, no rotation), the spacing of
    each cell drawn at its radius on a log scale. Shaded bands mark the inviscid fluid, and the narrow mush layers of panel (a)
    sit at 3472 to 3520 km and 5305 to 5335 km. The deep dips of single cells are nodes close to a knot of the profile, a
    class boundary or a zero of N². The node counts include both nodes of every link.

!!! details "Example: how close the estimate is to the true error"
    **Why halving alone fails.** A uniform grid fine enough for the finest layer wastes nodes everywhere else, and a cell
    across a kink of the profile converges at an order that depends on where the kink sits in it: halving such a cell can
    remove almost none or most of its error. On a column of 30 layers whose kinks are not nodes (test\_veitchii, "nodes at
    profile steps"), halving alone reads 0.60 of the error of a grid that then misses `grid_tol = 1e-5` by a factor 1.22.

    ```@raw html
    <div class="vx-fig">
    <img class="display-light-only" src="../../assets/veitchii/veitchii_convergence.svg" alt="Relative error of Im k2 against the number of nodes for uniform and adapted grids on the mush test column at 1e-8 rad/s, with the estimated error of each adapted grid.">
    <img class="display-dark-only" src="../../assets/veitchii/veitchii_convergence_dark.svg" alt="Relative error of Im k2 against the number of nodes for uniform and adapted grids on the mush test column at 1e-8 rad/s, with the estimated error of each adapted grid.">
    </div>
    ```

    **How to read the plot.** The mush test column at σ = 10⁻⁸ rad/s, degree 2. The reference is the grid adapted at
    `grid_tol = 1e-7` with every cell cut in three (1720 nodes, 1.5e-8 from the grid itself). Squares: uniform
    grids of 30 to 4000 nodes. Filled circles: grids adapted at `grid_tol` from 1e-1 to 1e-6 (labels), open circles: the
    error each of them estimates for itself.

    **What the plot shows.**

    - At `grid_tol = 1e-3`, the adapted grid has 77 nodes and is 1.1e-4 off, while a uniform grid needs about 1000 nodes for
      2.1e-4.
    - The uniform grids converge irregularly (120 nodes are worse than 60): their cells cross the kinks of the profile at
      random positions.
    - From `grid_tol = 1e-1` to 1e-5 the estimate is 1.1 to 4 times the true error, so it errs on the safe side. At
      `grid_tol = 1e-6` it reads 2.2e-7 against a true 4.9e-7: an underestimate by a factor 2.2, still within the
      tolerance.

## Frequencies

The frequencies of one call are not all solved on separate grids: one grid serves the whole spectrum of the call, and
the response is solved at a subset of the frequencies and interpolated by a rational function (see
[Frequency tables](@ref)). The frequencies of a table run on the Julia threads (`julia -t N`), and the result does not
depend on their number.

## Devices at this level

| Device | Level | Cause | Code | Decided by |
| :--- | :--- | :--- | :--- | :--- |
| Hermite-Simpson cells, links at class boundaries and steps | L3 | resolution | `cells.jl` | fourth order |
| Nodes where the matrix jumps or a fast scale vanishes | L3 | breakdown | `singular_points` | class boundaries, steps, inviscid knots, zeros of N² |
| Heating by cell kind | L3 | cancellation | `cell_heating` | Simpson (solid, mush), the derivative of the quadratic (viscous fluid), the face flux (full and end inviscid cells), Simpson on the rebuilt states (slaved inviscid cells) |
| Heating of a cell split at a layer face | L3 | resolution | `layer_heating` | quadratic, volume fallback |
| Heating work of a heated end cell, the layer in closed form | L3 | fast scales | `heated_end_work` | a heated end cell |
| Error estimate against the halved grid, size rule | L3 | resolution | `face_error_estimate`, `target_sizes` | goals \|k\|, Im k and the heating; halved grid split at the profile kinks; p = 4 |
| Goal frequencies, peaks, grid chains | L3 | resolution | `goal_frequencies`, `PEAKS` | up to five per span and the peaks of \|Im k\|; chains to `GRID_NMAX` = 6 |
| Start grid, passes, checks | L3 | resolution | `coarse_start`, `column_grid` | steps of at most 1/`START_CELLS` (1/128) of the column; 2 + 1 passes; at most `GRID_CHECKS` = 3 refinements while above `grid_tol` |
| Cell size floor, merged radii | L3 | magnitude | `hmin` = 10 m, `merge_tol` = 1 m | fixed |

## Functions

The functions of this level (grid, cells, error estimate and degree chains), from `grid.jl`, `cells.jl`, `cellkinds.jl`, `adapt.jl`, `degrees.jl` in `src/veitchii/`.

```@autodocs
Modules = [Obliqua.Veitchii]
Pages = ["veitchii/grid.jl", "veitchii/cells.jl", "veitchii/cellkinds.jl", "veitchii/adapt.jl", "veitchii/degrees.jl"]
```
