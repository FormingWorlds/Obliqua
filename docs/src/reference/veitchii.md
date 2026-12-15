```@meta
CollapsedDocStrings = true
```

### Reference (3)

# Whole column - Veitchii

Veitchii computes the tidal response of the whole interior, solid, mush and fluid layers from the core to the surface,
in one radial column for every mode of the tidal spectrum. It solves the equations of [Solid-Phase - fluid1d_relax](@ref):
a viscoelastic solid, a two-phase (Biot) mush with Darcy flow and the melt flux $W = \phi R$ as state, a fluid with
Rayleigh drag on the tangential motion, self-gravity, and a liquid or solid core. It differs in how the column is
discretised and how the spectrum is evaluated:

- **Material at any radius.** The interior profile is a limited profile through the layer centres
  (`common.limited_faces`; linear in density and porosity, log-linear in viscosity, permeability and moduli). A step
  between uniform layers stays a step at their face, so the class boundaries of the input stay sharp and the result
  does not depend on the input layer spacing; inside a monotone run of layers the gap at a face is closed (one fraction
  for all quantities, `common.face_closure`), so a front that rises through the layers moves continuously (`veitchii.profile = "limited"`, the default; `"layers"` keeps every
  layer constant, as `fluid1d-relax`). Class boundaries inside a layer interval are located on the profile instead of at the nearest cell face.
- **Nodes on cell faces.** Every class boundary and every knot of the interpolation is a node; an interface between two
  classes is a pair of nodes at one radius, joined by the interface conditions, and so is a step of the profile inside
  one class (all components continuous), so each cell sees its own side. The core-mantle boundary and the surface
  are nodes, so the core and surface conditions act on node states directly.
- **Slaved cells.** In a run of mush (and optionally fluid) nodes, the fast modes of the cell (the compaction boundary
  layer, the drag shear) are eliminated per cell and the slow solution is followed on the cell scale, so the grid does
  not have to resolve boundary layers of a few metres.
- **Adapted grid.** The node spacing follows a tolerance on Im k and on the total heating (`grid_tol`), estimated at up
  to five frequencies across the spectrum. The grid of one call is the start of the next call of the same output folder.
- **Frequency tables.** The response is solved at a subset of the forcing frequencies and interpolated with a rational
  function, with the tolerance set on the sums PROTEUS forms from the Love numbers (see
  [Frequency tables](@ref)). The table of one call is the prior of the next.
- **Threads.** The frequencies of a table run on the Julia threads (`julia -t N`); the result does not depend on the
  number of threads.

## Use

Assign Veitchii to every phase:

```toml
[orbit.obliqua]
    module_solid = "veitchii"
    module_mushy = "veitchii"
    module_fluid = "veitchii"
```

The three phases merge into one segment (see [Main loop](@ref)); Veitchii must cover the whole column. It returns radial
profiles only (`store_3D = false`): the heating per layer and, in the netCDF output, its channels shear, bulk, Darcy and
drag in `P_T_s_glb_μ`, `P_T_s_glb_κ`, `P_T_s_glb_l` and `P_T_s_glb_d` (one angular cell, already integrated over the
sphere); `P_T_s_glb_f` stays zero.

Keys of `[orbit.obliqua.veitchii]` (all optional):

| NAME | DEFAULT | DESCRIPTION |
| :--- | :--- | :--- |
| `grid_tol` | `1e-3` | Tolerance of the adapted grid on Im k and on the heating. |
| `grid_edges` | `true` | Keep the interior layer edges as nodes, so that the heating of a layer is the sum of its cells. |

The frequency tables are on by default (`tables = "auto"`); their keys `tables`, `table_rtol_k`, `table_rtol_h`,
`table_dx0` and `table_prior` are in `[orbit.obliqua]`. Veitchii also reads `material_mu`, `material_k`, `alpha`,
`visc_l`, the solid keys `dr_min` and `dr_max` (the grid before adaptation), `core`, `inertial_terms` and
`porosity_thresh`, and the fluid keys `sigma_R`, `drag_law`, `visc_fluid`, `fluid_criterion`, `slip` and `pores`.

## Classes and drag

- **Fluid**: the region connected to the surface where the viscosity is below `visc_fluid` (or, with
  `fluid_criterion = "skeleton"`, where the drained frame has failed).
- **Mush**: below the fluid, porosity at or above `porosity_thresh` with a positive permeability.
- **Solid**: the rest; a solid below the porosity threshold takes the undrained bulk modulus.

The drag law `"uniform"` (`[orbit.obliqua.fluid] drag_law`) applies the rate `sigma_R` from the top fluid-like layer
down to the first layer that is not fluid-like. A liquid core is solved as `"inertial-liquid"` wherever that solution is
finite and as the static `"liquid"` core below about 1e-11 rad/s.

## Accuracy and cost

Relative error in Im k of the mode (2, 2, 1) of the test interiors, against Veitchii at `grid_tol = 1e-6` with the
same profile:

| Interior | Veitchii `limited`, `grid_tol = 1e-3` | Veitchii `layers`, `grid_tol = 1e-3` | fluid1d-relax, 30 to 300 m | fluid1d-relax, 10 to 100 m |
| :--- | :--- | :--- | :--- | :--- |
| `runtests_mantle` | 1.8e-5, 0.5 s | 1.9e-4, 0.3 s | 1.7e-3, 2.4 s | 4.5e-4, 6.8 s |
| `1d_test_earth` | 8.5e-6, 0.2 s | 5.7e-5, 0.2 s | 2.7e-4, 2.6 s | 1.3e-4, 7.2 s |
| `test_mantle_mush_full_test` | 1.1e-5, 0.2 s | 1.6e-7, 0.2 s | 3.7e-4, 2.9 s | 5.9e-4, 9.1 s |

(fluid1d-relax against Veitchii `layers`.) fluid1d-relax gives each cell the layer that contains its centre, which moves
every layer face to the nearest face of its grid. Its error is therefore first order in the cell size and not monotone.
With the layer faces moved to the same grid faces, Veitchii `layers` and fluid1d-relax agree to 1e-8. The two profiles
differ by 3e-3 to 6e-2 on these interiors, more than either discretisation.

On four snapshots of a Paper I run (fluid, thin ocean, mush and solid states), Veitchii `layers` and fluid1d-relax with
`n_sub = 1` agree to 1.1e-4 in Im k2 and in the tidal power, at 0.08 to 1.1 s against 3.8 to 4.0 s per call. The run
itself used `n_sub = 10`, a staircase interpolated between the layers, which changes Im k2 by up to 1.7e-2 against
`n_sub = 1`.

The first call in a Julia session includes about 45 s of compilation.

## Limits

- No Coriolis force: the response is that of a non-rotating column.
- The grid error estimate works with fitted cells (the fast modes propagated exactly) rather than with the slaved
  cells it then solves on.
- Only the mush runs are slaved; the fluid cells are Hermite-Simpson cells (slaving the fluid too cost more than it
  saved in the measurements of the face-node solver).
- In a fluid state with a thin mush above the core, a mode faster than compaction appears in that mush whose physical
  origin has not been identified.

## Function Documentation

```@autodocs
Modules = [Obliqua.Veitchii]
Pages = ["veitchii/forced.jl", "veitchii/solve.jl"]
```
