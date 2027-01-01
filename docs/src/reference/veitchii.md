```@meta
CollapsedDocStrings = true
```

### Reference (9)

# Whole column - Veitchii

Veitchii computes the tidal response of the whole interior, solid, mush and fluid layers from the core to the surface,
in one radial column for every mode of the tidal spectrum. It solves the equations of [Whole column - fluid1d-relax](@ref):
a viscoelastic solid, a two-phase (Biot) mush with Darcy flow and the melt flux $W = \phi R$ as state, a fluid with
Rayleigh drag on the tangential motion, self-gravity, a liquid or solid core, and optionally the Coriolis force of the
spin (see [Rotation](@ref)). On top of the interior it can add an atmosphere, the gas piece, with its gravitational and
thermal tides (see [Gas-Phase](@ref)). It differs from fluid1d-relax in how the column is discretised (an adapted grid
of face nodes, on which the fast boundary layers are slaved to the slow states) and in how the spectrum is evaluated
(rational frequency tables with the tolerance set on the sums PROTEUS forms, see [Frequency tables](@ref)).

### Levels

The method is built in six levels. Each level takes the one above as exact and adds one step.

```@raw html
<div class="vx-ladder">
<div class="vx-box vx-l0">L0 formulation</div><p><b>What is solved</b>y′ = A(r) y per degree, rows at faces, the core and the surface, exact changes of variables.</p>
<div class="vx-box vx-l1">L1 reduction</div><p><b>What may be left out</b>A fast pair slaved to the slow states (z = H x), or replaced by its algebraic limit.</p>
<div class="vx-box vx-l2">L2 where a reduction is used</div><p><b>Where it is left out</b>Local tests per fluid piece, node and cell, and a junction where the form changes.</p>
<div class="vx-box vx-l3">L3 discretisation and error control</div><p><b>On which grid</b>Hermite-Simpson cells, links and end cells, on a grid adapted to the error in the goals.</p>
<div class="vx-box vx-l4">L4 elimination</div><p><b>How it is solved</b>One block sweep with pivoting from the core to the surface, states rebuilt from the maps.</p>
<div class="vx-box vx-l5">L5 guards</div><p><b>When to distrust it</b>Precision budget, energy closure, grid error above tolerance, and the warnings.</p>
</div>
```

- [L0 formulation](@ref "Veitchii L0: formulation"): the equations, their states, classes and rows, and the exact
  changes of variables that keep them well conditioned.
- [L1 reduction](@ref "Veitchii L1: reduction"): what may be left out. A fast pair of states can be slaved to the slow
  states or replaced by its algebraic limit. At its ends and turning points it has closed forms.
- [L2 where a reduction is used](@ref "Veitchii L2: where a reduction is used"): the local tests that decide the form
  of every fluid piece, node and cell, and the junction where the form changes.
- [L3 discretisation and error control](@ref "Veitchii L3: discretisation and error control"): cells, links and the
  grid adapted to an estimate of the error in k, Im k and the heating.
- [L4 elimination](@ref "Veitchii L4: elimination"): the block system of a column and its pivoted sweep.
- [L5 guards](@ref "Veitchii L5: guards"): the precision budget, the checks and warnings, accuracy and cost, and the
  known limits.

The last page, [a column step by step](@ref "Veitchii: a column step by step"), follows one illustrative column
through all six levels.

### Terms

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="../assets/veitchii/veitchii_terms.svg" alt="The terms of a Veitchii column on a sketch: pieces, knots and steps of the profile, full and slaved nodes, faces, cells, end cells, links, a slaved stretch, a run and a bridged zero of N².">
<img class="display-dark-only" src="../assets/veitchii/veitchii_terms_dark.svg" alt="The terms of a Veitchii column on a sketch: pieces, knots and steps of the profile, full and slaved nodes, faces, cells, end cells, links, a slaved stretch, a run and a bridged zero of N².">
</div>
```

- **Piece**: a radial range of one class (solid, mush, inviscid fluid, viscous fluid or gas). Pieces follow the
  profile. The gas piece is an inviscid fluid with the gas law of [Gas-Phase](@ref), above the ground.
- **Knot**: a radius where the slope of the material profile jumps (the layer centres of the limited profile). A
  **step** is a radius where the profile itself jumps, at a class boundary.
- **Node**: a radius where the state is unknown. A **full node** stores the whole state, a **slaved node** only the
  slow states.
- **Face**: the radius of a node, where two cells meet. Every node sits on a cell face.
- **Cell**: the gap between two neighbouring nodes of one piece, integrated by a Hermite-Simpson rule.
- **End cell**: a cell between a full node and a slaved node. It carries the boundary layer in closed form.
- **Link**: two nodes at one radius, joined by the interface conditions of a class boundary or a step.
- **Run**: the nodes of one piece of a class that may be slaved. A **stretch** is a range of slaved nodes in a run.
- **Zero of N²**: a radius in an inviscid piece where the buoyancy frequency changes sign. It is a node of every grid.
- **Junction**: a node where the form of the solution changes, at the end of a stretch, a knot or a zero of N².

Each page states the method. Collapsed **Example** blocks place a step in a physical case: the scenario, the
numerical difficulty it raises and how the step resolves it, mostly with a figure from a test column. Collapsed
**Evidence** blocks hold the measurements behind a choice.

### One call

```@raw html
<div class="vx-flow">
<div class="vx-legend"><span style="--vx-c: var(--vx-l0)">L0 formulation</span><span style="--vx-c: var(--vx-l1)">L1 reduction</span><span style="--vx-c: var(--vx-l2)">L2 where a reduction is used</span><span style="--vx-c: var(--vx-l3)">L3 discretisation and error control</span><span style="--vx-c: var(--vx-l4)">L4 elimination</span><span style="--vx-c: var(--vx-l5)">L5 guards</span></div>
<div class="vx-row"><div class="vx-box"><code>run_tides</code>: a segment with <code>model = "veitchii"</code> → <code>veitchii_response</code></div><div></div><div></div></div>
<div class="vx-head"><code>column_grid</code>: once per call, for the whole frequency band</div>
<div class="vx-row"><div class="vx-box vx-l3"><code>goal_frequencies</code>, <code>coarse_start</code> (128 cells per piece)</div><div></div><div></div></div>
<div class="vx-down">↓</div>
<div class="vx-row"><div class="vx-box vx-l3"><code>face_spec_at</code> and <code>face_solve</code> on grid G and on G2 (every cell halved), at each goal frequency</div><div class="vx-right">→</div><div class="vx-box vx-l2"><code>promote_forms!</code>: the viscous fluid pieces of each goal frequency</div></div>
<div class="vx-down">↓</div>
<div class="vx-row"><div class="vx-box vx-l3"><code>face_error_estimate</code> → <code>target_sizes</code> → new nodes</div><div class="vx-right">↺</div><div class="vx-box vx-l3 dashed">repeat: 2 + 1 passes, then up to 3 checks while the estimate is above <code>grid_tol</code></div></div>
<div class="vx-down">↓</div>
<div class="vx-row"><div class="vx-box vx-l3">node radii, kept for the next call of the same output folder</div><div></div><div></div></div>
<div class="vx-head"><code>forced_response</code>: once per mode σ of the spectrum</div>
<div class="vx-row"><div class="vx-box vx-l0"><code>face_spec_at(σ)</code>: material, classes, pieces, core and surface rows, variables</div><div class="vx-right">→</div><div class="vx-box vx-l0 dashed">σ ≈ 0 in a relaxing column: <code>equilibrium_k</code>, no solve</div></div>
<div class="vx-down">↓</div>
<div class="vx-row"><div class="vx-box vx-l2"><code>slaved_gap_rows</code>: the form of every node and cell, maps z = H x, end cells, bridges</div><div class="vx-right">→</div><div class="vx-box vx-l1">Riccati maps, node and cell tests</div></div>
<div class="vx-down">↓</div>
<div class="vx-row"><div class="vx-box vx-l4"><code>henyey_pivot!</code>: one sweep from the core to the surface, back substitution, y = (x, H x)</div><div></div><div></div></div>
<div class="vx-down">↓</div>
<div class="vx-row"><div class="vx-box vx-l2">k, heating per layer and channel, solved again if a fluid piece turns viscous</div><div class="vx-right">→</div><div class="vx-box vx-l5">energy closure, grid error, singular pivot</div></div>
</div>
```

**How to read the chart.** `column_grid` adapts one grid for the whole frequency band of a call, and `forced_response`
then solves each mode of the spectrum on it. The colour of a box is the level of its step, and the side boxes are the
steps of another level that it calls.

### Adding a device

Every step beyond the plain discretisation of the equations is a **device**, listed in the table at the end of its
level page with the cause it treats: magnitude range, cancellation, fast scales, a point where a separation breaks
down, resolution, or physical admissibility. A new device states its level and cause, decides by a measured quantity
(the convergence of a reduction or a share of `grid_tol`) rather than by a threshold tuned on one interior, has a test
that fails without it, and gets a row in that table.

### Use

Assign Veitchii to every phase:

```toml
[orbit.obliqua]
    module_solid = "veitchii"
    module_mushy = "veitchii"
    module_fluid = "veitchii"
```

The three phases merge into one segment (see [Main loop](@ref)), so Veitchii must cover the whole column. It returns radial
profiles only (`store_3D = false`): the heating per layer and, in the netCDF output, its channels shear, bulk, Darcy and
drag in `P_T_s_glb_μ`, `P_T_s_glb_κ`, `P_T_s_glb_l` and `P_T_s_glb_d` (one angular cell, already integrated over the
sphere). `P_T_s_glb_f` stays zero.

Keys of `[orbit.obliqua.veitchii]` (all optional):

| NAME | DEFAULT | DESCRIPTION |
| :--- | :--- | :--- |
| `grid_tol` | `1e-3` | Tolerance of the adapted grid on k, on Im k and on the heating. |
| `grid_edges` | `false` | Keep the interior layer edges as nodes, so that the heating of a layer is the sum of its cells. |
| `coriolis` | `"none"` | Coriolis force of the spin: `"none"`, `"full"`, or `"traditional"` (the tangential part only). |
| `n_max` | `12` | Highest degree coupled by the Coriolis force, at least every degree in `n`, or `"auto"` (see [Chain length](@ref)). |
| `fluid_class` | `"auto"` | Surface-connected fluid: `"fluid"` (viscous), `"inviscid"` (no shear stress, see [Inviscid fluid](@ref)) or `"auto"` (inviscid, and viscous per piece where its shear stress matters, see [Fluid form per piece](@ref)). |
| `buried_class` | `"off"` | Fluid-like regions not connected to the surface (under a lid, between solids, a liquid core in the column): `"off"` (classed as mush or solid), `"fluid"`, `"inviscid"` or `"auto"` (see [Classes and drag](@ref)). |
| `coriolis_off` | `[]` | Regions without the Coriolis force: `"surface_fluid"`, `"buried_fluid"`, `"mush"`, `"solid"` (see [Coriolis per region](@ref)). |

The frequency tables are on by default (`tables = "auto"`), with the keys `tables`, `table_rtol_k`, `table_rtol_h`,
`table_dx0` and `table_prior` are in `[orbit.obliqua]`. Veitchii also reads `material_mu`, `material_k`, `alpha`,
`visc_l`, the solid keys `core`, `core_props`, `inertial_terms` and `porosity_thresh`, and the fluid keys `sigma_R`,
`drag_law`, `visc_fluid`, `fluid_criterion`, `slip` and `pores`. Its grid does not depend on `dr_min` and `dr_max`
(see [L3](@ref "Veitchii L3: discretisation and error control")). With `core_props = "mantle"` it starts on a seed sphere, and `core` and the core values of
`[struct]` are not used.

An atmosphere is added on top of the interior column with `with_gas`, through the Julia interface of the module. It is
not yet read from the configuration file (see [Gas-Phase](@ref)).

### Function Documentation

The entry points of a call. Each level page lists the functions of its own level at its end.

```@autodocs
Modules = [Obliqua.Veitchii]
Pages = ["veitchii/forced.jl", "veitchii/static.jl"]
```
