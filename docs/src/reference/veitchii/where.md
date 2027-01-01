```@meta
CollapsedDocStrings = true
```

# Veitchii L2: where a reduction is used

[L1](@ref "Veitchii L1: reduction") states the reductions. This level decides, piece by piece, node by node and cell
by cell, where each holds, and what joins the pieces where the form changes.

```@raw html
<div class="vx-flow">
<div class="vx-head">Per fluid piece (<code>fluid_class = "auto"</code>)</div>
<div class="vx-row"><div class="vx-box vx-l2">Would its shear stress change the goals by more than 0.1 <code>grid_tol</code>?</div><div class="vx-right">→</div><div class="vx-box vx-l0">yes: viscous form</div></div>
<div class="vx-down">↓ <span class=vx-lab>no</span></div>
<div class="vx-row"><div class="vx-box vx-l0">inviscid form</div><div></div><div></div></div>
<div class="vx-head">Per node and cell of a slaved class (mush, inviscid)</div>
<div class="vx-row"><div class="vx-box vx-l1">node test: does the map H converge?</div><div class="vx-right">→</div><div class="vx-box vx-l3">no: full node, the run splits</div></div>
<div class="vx-down">↓ <span class=vx-lab>yes</span></div>
<div class="vx-row"><div class="vx-box vx-l1">cell test: does B converge, with |λ(B)| h ≤ 4?</div><div class="vx-right">→</div><div class="vx-box vx-l3">no: the run splits</div></div>
<div class="vx-down">↓ <span class=vx-lab>yes</span></div>
<div class="vx-row"><div class="vx-box vx-l2">slaved stretch: cells on x′ = B x</div><div></div><div></div></div>
<div class="vx-head">Where a stretch ends: the junction</div>
<div class="vx-cols"><div><div class="vx-box vx-l2">end of a run<br>(boundary, link, full nodes)</div><div class="vx-down">↓</div><div class="vx-box vx-l2 dashed">J1: end cell, its layer decays by e⁻¹⁵, else the end moves</div></div><div><div class="vx-box vx-l2">knot of the profile<br>(A′ jumps)</div><div class="vx-down">↓</div><div class="vx-box vx-l2 dashed">J0: one map per side</div></div><div><div class="vx-box vx-l2">zero of N²<br>(turning point)</div><div class="vx-down">↓</div><div class="vx-box vx-l2 dashed">J0: bridge if its anchor cells converge, else J1: split</div></div><div><div class="vx-box vx-l2">failed node or<br>cell test</div><div class="vx-down">↓</div><div class="vx-box vx-l2 dashed">J1: split, full nodes in the gap</div></div></div>
</div>
```

## Fluid form per piece

With `fluid_class = "auto"` (the default), and with `buried_class = "auto"`, every fluid piece is solved in the
inviscid form unless its shear stress would change the response by more than `MODEL_SHARE = 0.1` of `grid_tol`. Such
a piece is solved in the viscous form (class fluid). The change is estimated per piece from the inviscid solution,
without a viscous solve, as a share of the total heating (`shear_shares`, `formchoice.jl`):

- interior cells: the shear heating b that the fluid's μ gives the inviscid motion. Its part from the gradient of the
  tangential motion, b\_g = σ|μ| Σ L|V′|² / 2 per volume, counts as b\_g / (1 + q) with
  q = |μ| Σ L|V′|² / (|c\_t| Σ L|V|²) = (δ\_v / ℓ)² and c\_t = ρ(iσσ\_R − σ²): first order where the viscous layer δ\_v
  is thinner than the scale ℓ of the tangential motion, and bounded by the drag where it is wider. The radial strain
  is resisted by the bulk modulus and gravity, not by c\_t, and is kept to first order.
- free ends (the surface, a liquid core, a free-slip face): the drag heating of the inviscid end layer times
  q / (1 + q), q = |μ|κ² / |c\_t|, per spheroidal degree: the jump of its V across the end cell on its own layer,
  whose decay κ is the fast eigenvalue of that degree's block of the inviscid matrix at the end node, with the density
  slope of the end cell. In a rotating chain the fastest layer is that of the highest degree. Applied to the jump of
  the forced degree it gave 0.4 of the measured change in a soft mush column (below), against 1.0 to 1.7 per degree.
- tied ends, where the viscous form is welded (a solid core, a viscous or auto fluid piece next to it, a solid or mush
  with `slip = "noslip"`): the viscous layer of thickness about (|μ| / |c\_t|)^1/2 that closes the jump of the
  tangential motion there.

!!! details "Evidence: how well the share predicts the change"
    |μ| stands for Im μ, so the share bounds the change of Im k and of |k|. The chart compares it with the measured
    change of Im k between the two forms, where that change is above the noise of the viscous reference.

    ```@raw html
    <div class="vx-fig">
    <img class="display-light-only" src="../../assets/veitchii/veitchii_share.svg" alt="Estimated shear share against the measured change of Im k between the viscous and the inviscid form, per test case.">
    <img class="display-dark-only" src="../../assets/veitchii/veitchii_share_dark.svg" alt="Estimated shear share against the measured change of Im k between the viscous and the inviscid form, per test case.">
    </div>
    ```

    **How to read the plot.** One bar per test case: the range of the estimate divided by the measured change over the
    frequencies and grids of that case. The green band is the factor 10 that `MODEL_SHARE` leaves.

    **What the plot shows.**

    - Fluid pieces of a viscous melt (the first three rows) are predicted within a factor 2.
    - The soft mush column reaches 0.17 at 10⁻¹⁰ rad/s, near the edge of the band. Its viscous reference needs its
      fluid runs slaved, or steps of 10 m at the ends of the fluid pieces. With full runs on steps of 0.7 to 1.4 km it
      closes its energy only to 0.18 to 100 at 10⁻⁸ and 10⁻¹⁰ rad/s.
    - An over-read only makes a piece viscous. At 10⁻⁶ rad/s the share of the soft mush column depends on the grid
      (0.020 to 0.15 of the heating on grids that all resolve Im k, 9.4 times the change on its adapted grid).
    - In the mush test state the change is above the noise of the grids (cells cut in three against nine) only at
      10⁻⁶ rad/s (4.6e-4 of Im k) and at 10⁻¹² rad/s without rotation (6.6e-6 against a noise of 1.3e-6).

The grid adaptation decides the form per goal frequency. Each of its error estimates already solves every goal, and the
pieces whose share is above the budget become viscous for that goal, and stay viscous for the rest of the grid build.
The estimated error of the grid includes the model error the choice leaves, the largest share of the pieces left
inviscid (`model_share`, at most 0.1 `grid_tol`). A check refines the grid to `grid_tol` less that share, and a check
whose estimates were made before a piece turned viscous is followed by another. A response starts in the form of the
goal nearest to its frequency (in log σ) and is solved once more if its own share asks for another viscous piece. A
response far outside the goal band that needs a viscous piece no goal needed is solved on a grid that was not adapted
to that piece. Where every piece stays inviscid, the grid and its cost are those of `fluid_class = "inviscid"`: in the
molten test column with its own melt viscosity, 84 and 327 nodes at 1e-4 and 1e-12 rad/s, against 419 at 1e-4 rad/s
with `"fluid"`, where Im k is within 1.6e-5 of the viscous solution.

## Slaved runs

Inside a run of nodes of one class in `slave_classes` (by default mush and inviscid), a node whose map converges keeps
only its slow states, and the cell between two such nodes is a Hermite-Simpson cell of x′ = B x.

- **Node test** (`node_convergence!`). One Newton-like step from H0, with H′ from the neighbouring nodes
  (`fstep`, which contracts by about |λ(B)| / |λ(A22 − H A12)|), then up to `order` = 6 steps. The node is slaved
  when two changes in a row are at most `tol` = 1e-4.
- **Cell test** (`stretch_converge`). The three maps of a cell (its ends and midpoint) are iterated together, H′
  from their quadratic, until B changes by at most `stop` = 1e-6, and the cell passes if the change is within `tol` and
  its kept modes are resolved (|λ(B)| h ≤ `resolve` = 4). A run that fails a node or a cell test splits there into
  stretches, with full nodes in the gap.
- **One map per node** (`stretch_maps`). The maps of a slaved range are solved together, so that a node shared by two
  cells has one map. With a map per cell the energy flux jumped at shared nodes, by up to 4e-5 of the tidal power on a
  stratified shell at 10⁻⁶ rad/s. At a knot of the profile, where A′ jumps, each side keeps its own map.

A gas piece is a run of inviscid nodes from the ground link to the top node, and is slaved as an inviscid fluid is.
Under a heating source its slaved ranges also carry the particular part of [L1](@ref "Veitchii L1: reduction"), and
a heated range may not contain a bridged zero of N².

## Junctions

Every node where a slaved run changes is one of two junctions. At a **free-layer junction (J1)** the outside
imposes the full state, and the layer decaying into the stretch has free amplitudes: an end cell. At a **zero-layer
junction (J0)** no layer is excited, to exponential accuracy: one map per side ([L1](@ref "Veitchii L1: reduction")).

| Where slaving changes | Junction | Device |
| :--- | :--- | :--- |
| end of a run at the core, seed or surface | J1 | end cell (`end_layer`) |
| class boundary or profile step | J1 | a link and an end cell on each side |
| failed node or cell test | J1 | split, full nodes in the gap |
| end cell too short for its layer | J1, moved outward | margins in `run_stretches`, `release_short!` |
| knot inside a run | J0 at a point | one map per side; the neglected jump of the fast state is at most 3e-8 on the molten column (5.9e-6 at knots within a bridge's reach) |
| zero of N² | J0 over an interval, or J1 | bridge (`turning.jl`), or split |

**When the junction moves.** An end cell is accepted only where its layer decays by exp(−15) across it
(|λ| h ≥ 15 at its slower node) and its maps converge. `run_stretches` starts a slaved stretch at the end of its run
and steps inward one node at a time until both hold. The nodes it passes stay full. After the stretches are chosen,
`release_short!` releases the slaved node of any end cell that still fails the decay, and repeats until none does.
Each step costs one cell test, cached per cell, so the search is cheap. What it leaves behind are full cells with
|λ| h up to 15, which the grid adaptation refines only where the error estimate asks for it.

!!! details "Evidence: how often the junction moves on the molten column"
    Cells of the magma ocean of the molten column on its adapted grids (degree 2, `grid_tol = 1e-3`), by the slaving
    of their two nodes and by |λ| h of the buoyancy pair at the slower node:

    | σ [rad/s] | Nodes | Ocean cells | Slaved | End | Full, \|λ\| h < 4 | Full, 4 to 15 | Full, ≥ 15 |
    | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
    | 10⁻⁶ | 113 | 98 | 0 | 0 | 61 | 36 | 1 |
    | 3 × 10⁻⁷ | 107 | 91 | 0 | 6 | 44 | 41 | 0 |
    | 10⁻⁷ | 106 | 90 | 30 | 8 | 40 | 11 | 1 |
    | 3 × 10⁻⁸ | 107 | 89 | 37 | 8 | 30 | 10 | 4 |
    | 10⁻⁸ | 106 | 87 | 36 | 10 | 26 | 12 | 3 |
    | 3 × 10⁻⁹ | 118 | 86 | 42 | 10 | 20 | 8 | 6 |
    | 10⁻⁹ | 140 | 88 | 73 | 10 | 5 | 0 | 0 |
    | 10⁻¹² | 335 | 88 | 79 | 8 | 0 | 1 | 0 |

    While the pair becomes fast (3 × 10⁻⁷ to 3 × 10⁻⁹ rad/s), a third to a half of the ocean cells stay full, 8 to 41 of
    them with |λ| h of 4 to 15. The grid does not grow there (106 to 118 nodes, against 113 at 10⁻⁶ rad/s): the error
    estimate accepts these full cells. The few full cells with |λ| h ≥ 15 sit at splits around zeros of N² and failed
    cell tests. From 10⁻⁹ rad/s down almost every ocean cell is slaved. Whether a different end rule would save nodes
    in the transition band has not been tested.

!!! details "Evidence: how the junction moves in a weakly cooled atmosphere"
    The thermal tide of the atmosphere of the tutorial [Atmospheric tides of an Earth-size planet](@ref) (the US
    Standard Atmosphere 1976 over an elastic sphere), with weak cooling σ\_C = 10⁻⁷ s⁻¹ and drag 5 × 10⁻⁷ s⁻¹, heated at
    10⁻⁹ rad/s. The error is that of k\_J against 640 cells per scale height:

    | Cells per scale height | Gas nodes | Slaved | Error of k\_J |
    | ---: | ---: | ---: | ---: |
    | 4 | 61 | 59 | 1.1e-4 |
    | 8 | 121 | 119 | 2.4e-5 |
    | 12 | 181 | 161 | 3.0e-2 |
    | 16 | 241 | 65 | 1.6e-2 |
    | 20 | 301 | 0 | 9.5e-3 |
    | 40 | 601 | 0 | 1.6e-3 |
    | 80 | 1201 | 0 | 1.7e-4 |
    | 160 | 2401 | 0 | 1.3e-5 |
    | 320 | 4801 | 0 | 7.8e-7 |

    On coarse cells the end test passes and the gas is slaved. As the cells shrink, the test fails first near the
    ground: at 12 cells per scale height the nodes below 1.5 scale heights stay full, and at 20 and more none is
    slaved. The full cells left behind resolve the layers only from about 160 cells per scale
    height, so between these the error is 0.16 to 3 %. The gas grid is not adapted
    ([L3](@ref "Veitchii L3: discretisation and error control")), so nothing refines these cells. The unheated tide k
    moves by at most 3e-8 on any of these grids.

!!! details "Example: the boundary layers at the inner-core boundary"
    **Scenario.** The magma ocean of the molten column meets its solid inner core at 1221.5 km. At low frequency the
    buoyancy pair forms a boundary layer there, and another at the surface.

    **Difficulty.** At 10⁻¹² rad/s the layer is about 20 m thick. Resolving it with nodes would take cells of metres at
    every end of every fluid piece.

    **Resolution.** The end cell carries the layer in closed form, inside a cell of 75 km.

    ```@raw html
    <div class="vx-fig">
    <img class="display-light-only" src="../../assets/veitchii/veitchii_layers.svg" alt="The buoyancy layers at the inner-core boundary and the surface of the molten column, on a grid that resolves them and at the nodes of the production grid.">
    <img class="display-dark-only" src="../../assets/veitchii/veitchii_layers_dark.svg" alt="The buoyancy layers at the inner-core boundary and the surface of the molten column, on a grid that resolves them and at the nodes of the production grid.">
    </div>
    ```

    **How to read the plot.** Lines: the molten column on its production grid with 80 nodes added at geometric steps from
    0.1 m to 100 km from each end of the ocean. The added nodes near an end stay full, so this grid resolves the layer
    with full cells. Circles: the nodes of the production grid itself (filled for slaved, open for full). (a) |V|, the
    tangential motion, above the inner-core boundary, relative to its value at 20 km. (b) The phase |Im V / Re V| near
    both ends. The out-of-phase part of the motion is what dissipates.

    **What the plot shows.**

    - At 10⁻⁹ rad/s the layer at the inner-core boundary is about 1 km thick: |V| at the wall is 1.6 times its value
      above, and the phase falls from 0.7 at the wall to 10⁻⁵ at 12 km. At 10⁻¹² rad/s it is about 20 m thick.
    - The production grid has no node in either layer: its end cell at the inner-core boundary is 75 km wide, at the
      surface 7.5 km. The layer lives inside the end cell.
    - The two grids agree in Im k to 1.6e-6 (10⁻⁹ rad/s) and 4.3e-6 (10⁻¹² rad/s), and their energy closures to 1e-5.

!!! details "Evidence: Kamata's porous layer and the end cell"
    [Kamata (2023)](../bibliography.md#Porous-tides) meets the same problem for the compaction pair: shooting through a thick porous layer overflows. The
    remedy there is to replace the deep porous region by an undrained solid and keep a porous layer of thickness
    ln(3.7e7) / |Im k\_e| ≈ 17 / |Im k\_e| at the drained boundary, k\_e the compaction wavenumber. A thicker layer is
    unstable, a thinner one inaccurate. In Veitchii the undrained region is the leading term H0 of the slave map, the
    iterations add its drained corrections, and the end cell holds the layer in closed form with the condition that it
    decays by exp(−15) across the cell. The two conditions nearly coincide (17 against 15 decay lengths), but the slaved
    solution has no thickness to choose and tests its own convergence.

## Zeros of N²: bridge or split

The zeros (`inviscid_zeros`) are found once per profile: the sign changes of Q = ρ′ + ρ²g/K inside the knot intervals
of the inviscid pieces, with ρ′ the chord slope of each interval, refined by bisection to 0.1 μm. Each zero is a node of
every adapted grid (`singular_points`), so no cell straddles one.

At each zero the slaving then bridges (J0 over an interval, [L1](@ref "Veitchii L1: reduction")), or:

- **A split (J1).** A zero is bridged only where the reduced matrices of its virtual cells converge. Otherwise the
  cells around it fail, the run splits there into two slaved stretches with full nodes around the zero and an end
  cell on each side (at 10⁻⁹ rad/s on a shell of 50 km cells, nodes 38 to 63 around the zero stay full).

For a rotating chain, det A22 has a K-fold zero, one per degree of the chain, and ℓ is that of the widest of the K
branches. Without rotation it is the width of the degree alone.

Near a zero, two numbers place a cell: its distance d from the zero (to its nearer face) and its size h, both in units
of the inner width ℓ. With λ² = (r − r₀)/ℓ³, the pair at the nearer face has |λ| h = (h/ℓ)(d/ℓ)^(1/2).

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="../../assets/veitchii/veitchii_regimes.svg" alt="Which cell is valid near a zero of N², against the distance of the cell from the zero and its size, both in units of the inner width.">
<img class="display-dark-only" src="../../assets/veitchii/veitchii_regimes_dark.svg" alt="Which cell is valid near a zero of N², against the distance of the cell from the zero and its size, both in units of the inner width.">
</div>
```

**How to read the plot.** A map drawn from |λ| h = (h/ℓ)(d/ℓ)^(1/2), not a measurement. Solid line: |λ| h = 4, about
what a Hermite-Simpson cell resolves (`resolve`). Dashed line: |λ| h = 15, the decay an end cell needs (`end_decay`).
Dotted line: d = κℓ, the half-width of a bridge (`kappa` = 10). The star is an anchor cell.

**What the plot shows.**

- Full cells work wherever they resolve the pair. Near the zero that holds for any cell smaller than about ℓ.
- Beyond κℓ, cells above the dashed line are slaved, and an end cell joins them to full nodes.
- Between the two lines neither form fits, and the junction moves (see [Junctions](@ref "Junctions")).
- Inside the bridge, B is interpolated between the two anchors, whatever the size of the cells there.

**Where the two 10ℓ come from.** Both are κ = 10. The bridge spans |r − r₀| < κℓ and takes B from two anchor cells of
width κℓ just outside it. An anchor has to be a valid slaved cell. With its nearer face at d = κℓ and h = κℓ it has
|λ| h = κ^(3/2), so κ^(3/2) ≥ 15 needs κ ≥ 6.1. At d = 10ℓ the exponential (WKB) form is also accurate: the first
correction of the asymptotic series of Ai is 5/(72ζ) with ζ = (2/3)(d/ℓ)^(3/2) = 21, about 0.3 %. κ = 10 meets both
with some margin. This is the reasoning the value satisfies. The code takes κ as a setting and does not derive it.

**Why the dashed line does not decide left of κℓ.** The end-cell check reads |λ| at the two nodes of a cell and
assumes that λ is nearly constant across it. Within about κℓ of a zero λ changes across a cell by a large factor, so a
cell there has no exponential layer, and inside a bridge B comes from the anchors instead. The check in the code does
not test d, though. Next to a zero that is split rather than bridged, an end cell passes it when
h ≥ 15ℓ (d/ℓ)^(−1/2). How accurate such an end cell is has not been measured.

!!! details "Evidence: bridges against splits on the molten column"
    Measured on the molten column at 10⁻¹² and 10⁻¹⁴ rad/s, with every zero split instead of
    bridged (`slave_options(kappa = 1e9)`), each rule on its own adapted grid, against a reference of both rules on a grid
    with every cell cut in five (where the two rules agree to 9e-7 and 5e-7 in Im k):

    | σ [rad/s] | Rule | Nodes | Error of Im k | Error of the heating | Rounding of Im k |
    | :--- | :--- | ---: | ---: | ---: | :--- |
    | 10⁻¹² | bridges | 327 | 1.3e-4 | 5.1e-5 | |
    | 10⁻¹² | splits | 312 | 5.8e-5 | 4.0e-6 | |
    | 10⁻¹⁴ | bridges | 880 | 4.5e-5 | 1.2e-5 | at most 4e-6 |
    | 10⁻¹⁴ | splits | 890 | 7.6e-5 | 4.0e-5 | at most 5e-5 |

    Both rules meet `grid_tol` = 1e-3 with room to spare. The split grids keep one or two full nodes within 20 km of each
    zero at 10⁻¹² rad/s (2 to 6 at 10⁻¹⁴): the turning layer (ℓ ≈ 300 m) is not resolved node by node and does not need
    to be, because the pair is slow there. What the bridge buys is precision: the full cells of a split raise the
    rounding of Im k at 10⁻¹⁴ rad/s about tenfold (three node jitters each). A grid must also be adapted for its rule: on
    the bridged grid at 10⁻¹⁴ rad/s, the split rule is 1.5 % off.

**What no device covers.** A zero within a few ℓ of a knot, a link or a boundary has no room for a bridge and no
closed form: 2 of the 10 zeros of the molten column lie within 0.6 km of a knot, against κℓ ≈ 3 km at 10⁻¹² rad/s.
These fall back to splits. And where inertia dominates the drag (σ ≫ σ\_R), λ² is nearly real and changes sign at the
zero, so on one side the pair propagates as an internal gravity wave and no end cell exists. This case has not been met
in a measured column. A closed-form Airy cell (Ai and Bi of complex argument, the forced part by variation of
parameters) would cover both, and its inner solution would give the error of the bridge in closed form. It is not
built.

## Devices at this level

| Device | Level | Cause | Code | Decided by |
| :--- | :--- | :--- | :--- | :--- |
| Form of a fluid piece | L2 | fast scales | `promote_forms!` | shear share of the response at most `MODEL_SHARE` = 0.1 of `grid_tol` |
| Slaved node | L2 | fast scales | `node_convergence!` | map change at most `tol` at two steps within `order` steps (`slave_options`) |
| Slaved cell | L2 | fast scales | `stretch_converge` | change of the reduced rows at most `tol` after iterating to `stop`; kept modes resolved (`resolve`); a change of Im B within `cfloor` ulp of Re B is rounding |
| Chain length per frequency class | L2, L3 | resolution | `degree_class`, `RUNGS` | 0.1 σ\_R and 1.2 × 2Ω; rungs 12 to 60 |

## Functions

The functions of this level (the form of each fluid piece), from `formchoice.jl` in `src/veitchii/`.

```@autodocs
Modules = [Obliqua.Veitchii]
Pages = ["veitchii/formchoice.jl"]
```
