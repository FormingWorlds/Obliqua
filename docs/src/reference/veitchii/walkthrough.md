# Veitchii: a column step by step

This page follows one column through the six levels. The column and its numbers are made up to show the steps, not
computed. The level pages give the measured cases.

**The column.** A planet partway through the solidification of its magma ocean: a liquid core below 3480 km, a solid
lower mantle to 5000 km, a mush front to 5300 km, and a fully molten ocean up to the surface at 6371 km. It is forced
at degree 2 and σ = 10⁻¹⁰ rad/s, slowly enough for a planet close to synchronous spin. Rotation is off.

## L0: what is solved

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="../../assets/veitchii/veitchii_w0.svg" alt="Viscosity of the illustrative column against radius, with its knots and the threshold that makes a layer fluid-like, and the three classes that follow from it.">
<img class="display-dark-only" src="../../assets/veitchii/veitchii_w0_dark.svg" alt="Viscosity of the illustrative column against radius, with its knots and the threshold that makes a layer fluid-like, and the three classes that follow from it.">
</div>
```

- **Classes.** The viscosity falls below `visc_fluid` above 5300 km, so the ocean is fluid-like. The layers just below
  it are porous, so they form a mush. The rest of the mantle is solid ([Classes and drag](@ref)).
- **Rows.** The liquid core gives the rows at 3480 km. The free surface gives the rows at 6371 km. The two class
  boundaries become links, each with its interface conditions.
- **States.** A solid node carries six states (U, V, X, Y, Φ, Ψ), a mush node eight (with P and W). An inviscid ocean
  node carries four, (U, Φ, D, Ψ), with the dynamic pressure D in place of X.
- **Profile.** The limited profile is linear between the layer centres. Each centre is a knot (diamonds), where the
  slope of the profile jumps.

## L1: what may be left out

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="../../assets/veitchii/veitchii_w1.svg" alt="Local rates of the fast pairs and of the slow states along the illustrative column at 1e-10 rad/s.">
<img class="display-dark-only" src="../../assets/veitchii/veitchii_w1_dark.svg" alt="Local rates of the fast pairs and of the slow states along the illustrative column at 1e-10 rad/s.">
</div>
```

- The slow states change on the scale of the planet, about 10⁻⁶ per metre.
- In the mush, the compaction pair (P, W) changes a thousand times faster. In the ocean, the buoyancy pair (U, D)
  does too, except near a zero of N² at 6000 km, where it falls to zero.
- A cell of 75 km resolves a pair up to |λ| ≈ 5 × 10⁻⁵ per metre (the green line). Both fast pairs are far above it,
  so they are candidates for slaving. The solid has no fast pair at this frequency.

## L2: where it is left out

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="../../assets/veitchii/veitchii_w2.svg" alt="The forms of the illustrative column: full and slaved nodes, end cells, links and the bridged zero.">
<img class="display-dark-only" src="../../assets/veitchii/veitchii_w2_dark.svg" alt="The forms of the illustrative column: full and slaved nodes, end cells, links and the bridged zero.">
</div>
```

- **The ocean's form.** Its shear share is far below 0.1 `grid_tol`, so it stays inviscid.
- **The mush.** Its interior nodes pass the node and cell tests and are slaved. An end cell at each side joins them to
  the full nodes next to the links.
- **The ocean.** The first candidate end cell, from 5300 to 5500 km, is too short for its layer to decay by e⁻¹⁵,
  so the junction moves one node inward. The end cell runs from 5500 to 5750 km and the slaved stretch from 5750 to
  6250 km. The surface node stays full, with an end cell below it.
- **The zero of N².** It is a node. Its anchor cells converge, so it is bridged and the stretch runs through it.
- **The solid.** It is not a slaved class, so its nodes stay full.

## L3: on which grid

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="../../assets/veitchii/veitchii_w3.svg" alt="The grid of the illustrative column: the coarse start, the estimated error share of each cell, and the adapted grid.">
<img class="display-dark-only" src="../../assets/veitchii/veitchii_w3_dark.svg" alt="The grid of the illustrative column: the coarse start, the estimated error share of each cell, and the adapted grid.">
</div>
```

1. The grid starts with steps of at most 1/128 of each piece (fewer are drawn here).
2. The column is solved on that grid and on the grid with every cell halved, at each goal frequency. The difference,
   weighted by the adjoint of each goal, gives every cell its share of the error.
3. Cells whose share is above their part of `grid_tol` are split, most where the share is largest: at the edges of the
   mush and at the base of the ocean.
4. After two passes, a third from the new grid, and checks while the estimate is above `grid_tol`, the log reports
   the grid, for example `Veitchii grid: 140 nodes (tolerance 1e-03, estimated error 4.2e-04, 5 frequencies,
   3 passes) in 2.10 s`.

## L4: how it is solved

The rows of every gap, the core and the surface form one block-bidiagonal system. One Henyey sweep with pivoting
eliminates it from the core to the surface, and back substitution gives the node states. Slaved nodes get their fast
states back from y = (x, H x), the ocean nodes their tangential motion from D. For a column of this size (the molten
test column at 10⁻⁹ rad/s has 140 nodes and 500 unknowns) the sweep takes about 0.1 ms.

## L5: when to distrust it

- **Energy closure.** The heating summed over every cell, end cell and the core is compared with the tidal work
  −pref Im k. A closure off by more than 1e-2 is a warning.
- **Grid error.** A grid whose estimate is still above `grid_tol` after its checks is a warning in the log.
- **Precision.** At 10⁻¹⁰ rad/s Im k is about eight decades below Re k in a molten column. One rounding of k is then
  about 5 × 10⁻⁸ of Im k, and every full inviscid cell adds about a tenth of that. Here most of the ocean is slaved, which keeps the rounding
  of Im k well below that.
