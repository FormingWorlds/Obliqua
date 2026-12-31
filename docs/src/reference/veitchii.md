```@meta
CollapsedDocStrings = true
```

### Reference (8)

# Whole column - Veitchii

Veitchii computes the tidal response of the whole interior, solid, mush and fluid layers from the core to the surface,
in one radial column for every mode of the tidal spectrum. It solves the equations of [Whole column - fluid1d-relax](@ref):
a viscoelastic solid, a two-phase (Biot) mush with Darcy flow and the melt flux $W = \phi R$ as state, a fluid with
Rayleigh drag on the tangential motion, self-gravity, a liquid or solid core, and optionally the Coriolis force of the
spin (see [Rotation](#Rotation)). It differs in how the column is
discretised and how the spectrum is evaluated:

- **Material at any radius.** The interior profile is a limited profile through the layer centres
  (`common.limited_faces`; linear in density and porosity, log-linear in viscosity, permeability and moduli). A step
  between uniform layers stays a step at their face, so the class boundaries of the input stay sharp and the result
  does not depend on the input layer spacing; inside a monotone run of layers the gap at a face is closed (one fraction
  for all quantities, `common.face_closure`), so a front that rises through the layers moves continuously (`veitchii.profile = "limited"`, the default; `"layers"` keeps every
  layer constant, as `fluid1d-relax`). Class boundaries inside a layer interval are located on the profile instead of at the nearest cell face.
- **Nodes on cell faces.** Every class boundary and every face where the profile steps is a node; an interface between two
  classes is a pair of nodes at one radius, joined by the interface conditions, and so is a step of the profile inside
  one class (all components continuous), so each cell sees its own side. The core-mantle boundary and the surface
  are nodes, so the core and surface conditions act on node states directly.
- **Slaved cells.** In a run of mush or inviscid (and optionally fluid) nodes, the fast modes of the cell (the
  compaction boundary layer, the buoyancy layer of a stratified inviscid fluid, the drag shear) are eliminated per cell
  and the slow solution is followed on the cell scale, so the grid does not have to resolve boundary layers of a few
  metres.
- **Adapted grid.** The node spacing follows a tolerance on k, on Im k and on the total heating (`grid_tol`), estimated
  at up to five frequencies across the spectrum, with rotation also for the m = 2 and m = 0 chains up to degree 6, and
  at the frequency of the largest |Im k| of each kind of chain in the previous call (a forcing frequency near a
  resonance, where Im k is sensitive to the resonance frequency). The kinks of the profile (layer centres and faces) are
  not nodes, and the heating of a cell across a layer face is split by integrating its density up to the face. The
  halved grid of the error estimate is split at them too (`profile_kinks`): a cell across a kink converges at an order
  that depends on where the kink sits in it, and on a column of 30 layers whose kinks are not nodes (test_veitchii,
  "nodes at profile steps") halving alone reads 0.60 of the error of a grid that then misses `grid_tol` 1e-5 by 1.22.
  Inside an inviscid fluid the kinks are nodes, as the buoyancy frequency jumps there. The adapted grid is estimated
  once more and refined (never coarsened) while its error is above `grid_tol`, at most `GRID_CHECKS` = 3 times; the log
  gives the estimated error of the returned grid and warns when it is above `grid_tol`. Every call of that test meets
  `grid_tol` after one check, and the 22 single goals of the mush test state from 1e-2 to 3e-12 rad/s need at most one
  check each. Checking until the error is within `grid_tol` has no such bound: a layer with a scale that no grid
  resolves keeps the estimate up. With the bulk modulus of its melt-rich layers set to 47 to 94 Pa (a compression scale
  K/(ρg) of 1 to 2 mm), the mush test state at 1e-10 rad/s and `grid_tol` 1e-5 estimates 1.1e-5 to 5.3e-5 over 12
  checks, which add 1 to 34 nodes each to about 2450. The first call of an output folder starts from steps of at most
  1/128 of the column in every piece (`coarse_start`): on a finer start the error shares of some cells need not fall
  with the cell size, and the passes then keep those cells. The grid of one call is the start of the next call of the
  same output folder.
- **Frequency tables.** The response is solved at a subset of the forcing frequencies and interpolated with a rational
  function, with the tolerance set on the sums PROTEUS forms from the Love numbers (see
  [Frequency tables](@ref)). The table of one call is the prior of the next.
- **Threads.** The frequencies of a table run on the Julia threads (`julia -t N`); the result does not depend on the
  number of threads.

### Use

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
| `grid_tol` | `1e-3` | Tolerance of the adapted grid on k, on Im k and on the heating. |
| `grid_edges` | `false` | Keep the interior layer edges as nodes, so that the heating of a layer is the sum of its cells. |
| `coriolis` | `"none"` | Coriolis force of the spin: `"none"`, `"full"`, or `"traditional"` (the tangential part only). |
| `n_max` | `12` | Highest degree coupled by the Coriolis force, at least every degree in `n`, or `"auto"` (see [Chain length](@ref)). |
| `fluid_class` | `"auto"` | Surface-connected fluid: `"fluid"` (viscous), `"inviscid"` (no shear stress, see [Inviscid fluid](@ref)) or `"auto"` (inviscid, and viscous per piece where its shear stress matters, see [Fluid form per piece](@ref)). |
| `buried_class` | `"off"` | Fluid-like regions not connected to the surface (under a lid, between solids, a liquid core in the column): `"off"` (classed as mush or solid), `"fluid"`, `"inviscid"` or `"auto"` (see [Classes and drag](@ref)). |
| `coriolis_off` | `[]` | Regions without the Coriolis force: `"surface_fluid"`, `"buried_fluid"`, `"mush"`, `"solid"` (see [Coriolis per region](@ref)). |

The frequency tables are on by default (`tables = "auto"`); their keys `tables`, `table_rtol_k`, `table_rtol_h`,
`table_dx0` and `table_prior` are in `[orbit.obliqua]`. Veitchii also reads `material_mu`, `material_k`, `alpha`,
`visc_l`, the solid keys `core`, `core_props`, `inertial_terms` and `porosity_thresh`, and the fluid keys `sigma_R`,
`drag_law`, `visc_fluid`, `fluid_criterion`, `slip` and `pores`. Its grid does not depend on `dr_min` and `dr_max`
(see Adapted grid). With `core_props = "mantle"` it starts on a seed sphere, and `core` and the core values of
`[struct]` are not used.

### Seed sphere

With `core_props = "core"` the column starts at the first layer boundary r_C on an analytic homogeneous core of
`core` (`liquid`, `solid`, `inertial`), with the mass and moduli of `[struct]`. With `core_props = "mantle"` the core
takes the properties of the lowest layer: the first boundary r0 is the radius of a seed sphere, the profile
continued to the centre as a uniform sphere of the first node's material. This suits a profile that resolves the
core (inner and outer core as layers) and starts near the centre.

- **Mass**: m0 = 4/3 π r0^3 ρ(r0), the density of the profile at r0, so the enclosed mass, gravity and potential are
  those of the resolved density (the profile is flat below the first layer centre).
- **Solution**: the analytic core of the first node's class, per degree: under a fluid, inviscid or shear-free node
  the liquid core (`"inertial-liquid"` where finite and of full rank, else the static `"liquid"` one), under a solid or
  mush node the inertial solid core with the node's shear and bulk modulus (a mush: its undrained modulus). The seed is
  homogeneous, so this is its exact regular solution, and the column is exact at r0 up to the stratification inside
  the seed: the error falls as (r0/R)^5 at degree 2 (measured 2.4e-10 at r0 = 0.01 R). With `inertial_terms = false`
  the seed is static.
- **Rotating chains**: every degree of a chain gets its own seed rows. A solid seed takes the regular toroidal
  solution, W = j_l(k r) with k^2 = ρ σ (σ − i σ_R) / μ; a liquid seed takes no traction (T = 0). The Coriolis force
  inside the seed is left out.
- **Heating**: a seed (or core) with a lossy shear or bulk modulus dissipates the work flowing into it through r0,
  which its exact solution conserves. That work is counted (`seed` of the heating, in the first layer), in the channel
  of its lossy modulus. On a uniform Maxwell sphere the seed of 3000 km holds 31 % of the heating and equals the cells
  of a column seeded at 1500 km plus that seed to 1.1e-11; the closure is 1.5e-10. Left out, it would put the closure
  off by its share (5.7e-4 on the molten PREM column at 1e-8 rad/s). A liquid or elastic seed is lossless.

r0 must be positive, and the regular solutions (r0/R)^(l+2) must stay above 1e-290 for every degree l of the column
(r0 = 1e-6 R reaches degree 46). Against the core start at the same mass, a layered body (solid or liquid inner core,
liquid outer core, mantle) agrees to 5e-13 without rotation; with rotation the resolved liquid outer core adds its own
Coriolis response (1e-5 to 5e-5 in k of that body), which the analytic core leaves out.

### Rotation

With `coriolis = "full"` the momentum equation carries the Coriolis force 2 i σ ρ Ω ẑ × u of the spin Ω (`axial`), on
the whole mixture (the relative melt flow of a mush feels no Coriolis force). At fixed order m the force couples the
forced degree n to the spheroidal degrees of its parity and the toroidal degrees of the other parity (for m = n = 2:
S2, T3, S4, T5, ...), up to `n_max`. Every node then carries the states of all these degrees: one spheroidal block per
spheroidal degree and a toroidal block (displacement W, traction T) per toroidal degree. The toroidal interfaces follow
the slip condition of the spheroidal ones (with `slip = "freeslip"`, T = 0 on both sides of a fluid face), and T = 0 on
the mantle side of the core and at the surface. `"traditional"` keeps the tangential part of the force only.

The response then depends on m and on the sign of σ, so there is one frequency table per (n, m, sign of σ). A mode at
σ < 0 is solved at |σ| with the spin reversed and conjugated, k(σ; Ω) = conj k(-σ; -Ω); for m = 0 the response is even
in Ω and both signs share one table. Static modes (σ = 0) feel no Coriolis force and are solved without it. The Coriolis
force does no work, so the heating still equals the tidal work of the forced degree, and the toroidal flow adds to the
shear and drag channels.

Cost per solve on the test stack of the unit tests (1000 m grid, slaved rule), against 0.013 s for the degree alone:
0.15 s at `n_max = 6`, 0.66 s at 12, 2.6 s at 20. In that stack (2Ω/σ = 20) Im k changes by 2e-5 from `n_max = 8` to 12.

#### Coriolis per region

`coriolis_off` lists regions without the force, for instance `["buried_fluid"]` for a liquid core in the column whose
inertial waves the chain cannot resolve. The labels follow the classes (see [Classes and drag](@ref)):
`"surface_fluid"` is the fluid connected to the surface, `"buried_fluid"` every fluid below a solid (a liquid core in
the column, a basal or subsurface ocean; only with `buried_class` on, else these regions are mush or solid), `"mush"`
and `"solid"` the other pieces. They follow the profile as it evolves and add no nodes. A piece without the force
keeps its toroidal and higher-degree states, uncoupled inside the piece; they connect to the rest of the column only
through the interface conditions. The force does no work, so the energy closure holds with any choice; switching it
off is an approximation, not a limit of the equations. Without the key every piece rotates. The solver keyword
`cor_classes` of a chain (`Veitchii.rotating_chain`) restricts the force to node classes instead; a node feels the
force where both allow it.

#### Chain length

How many degrees a chain needs depends on the forcing frequency. Above the inertial range the Coriolis coupling is weak
and the chain converges within a few degrees; in the inertial band σ < 2Ω the forced flow reaches high degrees, and
below the drag rate σ_R the coupling is set by 2Ω/σ_R rather than by σ. With `n_max = "auto"` the forcing frequencies
of every group (n, m, sign of σ) are split into three classes, each with its own frequency table:

| CLASS | FREQUENCIES | CHAIN LENGTH |
| :--- | :--- | :--- |
| slow | \|σ\| ≤ σ_R / 10 | 12, 20, 30, 40 or 60, from the sums |
| band | σ_R / 10 < \|σ\| < 1.2 × 2Ω | 12, 20, 30, 40 or 60, from the sums |
| fast | \|σ\| ≥ 1.2 × 2Ω | 12 |

σ_R is the smallest drag rate of any layer. Every group is first solved at chain length 12. For a slow or band group the
shares of its modes in the five sums PROTEUS forms from the Love numbers (`sum_coefficients`: power, spin torque, the two
orbit rates and the plain mean) give the weights of an error estimate: at up to three frequencies of largest share,
plus the highest frequency of the group, the change of Im k from the next shorter chain (8 below 12), averaged with
these shares and scaled by the share of the group. The chain grows one rung at a time until the estimate is within
`table_rtol_k` for every sum, the tolerance of the frequency tables on the same sums; at 60 it stops with a warning.
The group is then solved again at that length. Each group meets the tolerance on its own, so with several groups near it
their errors can add.

The rung of every group is kept per output folder and starts the next call. It descends one rung after two calls in a
row with the estimate below a tenth of the tolerance; a rung that has to climb back right after descending is kept
for ten calls. A solve that fails at a longer chain ends the climb (or the final solve) at the rung below, with a
warning.

On three snapshots of the Earth-Moon run of [van Dijk et al. (2026)](@ref Bibliography) (fluid, mush and thin-ocean
states, drag 1e-5 s^-1, real spin and a 5 h day), chain length 12 is within 8.3e-5 of the longest converged chain in
Im k at σ ≤ σ_R / 10 and within 5.7e-6 at σ ≥ 1.2 × 2Ω. On the inviscid fluid shell of the unit tests (spin 0.2 Ωd,
drag 0.04 Ω) the fast class holds too (1.4e-7), but at σ_R / 30 chain length 12 is 20 % off: there the slow class climbs.

With the production tables, on the same three snapshots under six forcing spectra (eccentricity 0 to 0.9, real spin
and a 5 h day), `"auto"` keeps the five sums within 5.8e-4 of chain length 60 with tight tables, against up to 2.2e-2
at a fixed 12 and 9.4e-4 at a fixed 40. It costs as much as 12 where 12 suffices (mush and thin-ocean states) and 2.4 times
a fixed 40 for the fluid state at eccentricity 0.5, where it uses 60. Over seven snapshots of that run in one output folder, from
molten to solid, the rung descends from 60 to 12, two calls per rung, once the states solidify. There the sums
differ from a fixed 60 by at most 2.3e-3, the size of the scatter a fixed 60 shows between identical calls (1.6e-4 to
2.5e-3, from the adapted grid). In the fully molten states (2 and 4307 yr) it stays at 60 and differs from a fixed
60 by 9.1e-5 and 3.3e-3, again within the scatter there (2.0e-4 and 4.3e-3). The chain is not converged at 60 in
those states: from 60 to 120 the main mode changes Im k by 4.2e-3 at 2 yr and 3.8e-4 at 4307 yr (inviscid class,
refined grid), and the estimate, taken against the rung below, warns only at 4307 yr.

### Static response

At σ = 0 a relaxing rheology (Maxwell, Andrade, Burgers, Sundberg-Cooper) keeps no shear modulus, and a column over a
liquid core is a fluid in hydrostatic equilibrium. Its Love number is then the equilibrium tide of the density profile
(`equilibrium_k`): the static fluid system of Saito (1974) in (y5, y6), with y1 = y5 / g, integrated by RK4 on the knots
of the profile in about 0.4 ms. It depends on the density alone, at any compressibility, and the face solve tends to it
as σ → 0. On a seed sphere the integration starts at the first layer centre, with the regular solution of the uniform
sphere below it, whatever the class of the first node. A column that keeps a shear modulus at σ = 0 (`elastic`,
`voigt`, `none`) or has a core that is not liquid (without a seed) is solved at 1e-18 rad/s instead, with a warning:
the frequency below which a mode counts as static (`STATIC_SIGMA`), so that k is continuous there. Its grid is adapted
at that frequency when every mode of the call is static. Static modes return Re k only.

### Classes and drag

The class of a piece of the column follows from statements on the profile at its midpoint:

| STATEMENT | DEFINITION |
| :--- | :--- |
| fluid-like | viscosity below `visc_fluid`, or, with `fluid_criterion = "skeleton"`, no drained frame |
| porous | porosity at or above `porosity_thresh` and a positive permeability |
| loss-dominated | loss modulus above the storage modulus (drag with `"skeleton"`) |

- **Fluid**: fluid-like. The region connected to the surface takes `fluid_class`. Any other fluid-like region (under a
  lid, between two solids, on the core) takes `buried_class`; with `buried_class = "off"` (the default) it is classed
  as mush or solid below, so only the surface-connected fluid is fluid.
- **Mush**: not fluid-like and porous.
- **Solid**: the rest; a solid below the porosity threshold takes the undrained bulk modulus.

The drag law `"uniform"` (`[orbit.obliqua.fluid] drag_law`) applies the rate `sigma_R` from the top fluid-like layer
down to the first layer that is not fluid-like, and with `"skeleton"` also in the loss-dominated region connected to
the surface. A fluid region not connected to the surface is dragged at the rate of its layers over its own extent,
not in the loss-dominated region next to it, and its faces have closed pores (its liquid does not enter the pores of
the mush next to it). Its faces with a solid or mush are free slip with `slip = "freeslip"`, in either orientation
(fluid above or below). A liquid core is solved as `"inertial-liquid"` wherever that solution is finite and of full
rank, and as the static `"liquid"` core otherwise: where the Bessel argument is beyond the range of the Float64 Bessel
functions (in the test stack below about 1e-11 rad/s from degree 20 on and at 1e-12 rad/s at every degree), or where
its columns have lost rank. The columns are normalised before their cast to Float64: cast first, the Bessel column
underflowed to zero from degree 49 on at 1e-9 rad/s.

### Inviscid fluid

With `fluid_class = "inviscid"` the surface-connected fluid, and with `buried_class = "inviscid"` a fluid-like region
below a solid (a liquid core in the column, a basal magma ocean), is solved without shear stress (μ = 0). Y = 0 in
every spheroidal block and T = 0 in every toroidal block, so the tangential momentum rows are algebraic: they give V
and W from (U, Φ, X, Ψ) through inertia, drag and the Coriolis force, and a node keeps four states per spheroidal
degree and none per toroidal degree. Faces with other classes are free slip. The thin viscous shear layers of the fluid
class (thickness about (η / ρσ)^1/2, 0.3 m at η = 1e-2 Pa s, ρ = 1e4 kg m⁻³ and σ = 1e-5 rad/s) are absent, so the
grid does not have to follow them. The tangential rows need inertia or drag (`inertial_terms` or `sigma_R`).

The heating of an inviscid cell is the energy flux through its faces,
F = (σ/2) r² Σ Im[X Ū + Φ̄ Ψ / (4πG)] (Y = 0, so V does no work); the bulk channel is the trapezoidal rule on X / K
and the drag channel the rest. Nothing flows into the core below the first node.

**Dynamic pressure state.** At low frequency the eliminated V is of order 1 / (σ(σ + iσ_R)). The tangential rows give
V = D / (rρ s*), s* = σ(σ − iσ_R), with the dynamic pressure

D = ρg U − X − ρΦ,

and V enters the U, X and Ψ rows as B D with B = n(n+1) / (r²ρ s*), whose size grows as 1 / (σσ_R): about 2e9 (non-
dimensional) in a molten Earth at 1e-9 rad/s with σ_R = 1e-5 s⁻¹. The solution keeps B D of order one, so D is a
fraction 1/|B| of the terms ρgU, X and ρΦ. A node therefore stores (U, Φ, D, Ψ) per spheroidal degree: every large
entry of the motion matrix multiplies D alone, and D keeps full relative precision. Recovering D from stored U, Φ and X
instead loses about log10|B| digits in every node and cell; that floor grows 100 times per decade of falling frequency
(2e-6 in Im k at 1e-7 rad/s, 2e-2 at 1e-9 rad/s in the molten column) and made the grid adaptation refine rounding
noise.

The cells use Ψ̃ = Ψ + 4πGρU. In (U, Φ, D, Ψ̃) the pair (Φ, Ψ̃) sees (U, D) only through 1/K and the buoyancy

Q = ρ′ + ρ²g/K = −ρN²/g,

and the two fast eigenvalues of the cell matrix are those of the drag-limited buoyancy (gravity) wave,
|λ| = k_h |N| / (σ |σ + iσ_R|)^1/2 with k_h = (n(n+1))^1/2 / r, so the grid follows the actual stratification of the
fluid. ρ′ of a cell is the slope of the quadratic through the densities at its two nodes and its midpoint, which makes
each cell an exact change of variables, also across a kink of the profile; the equation of state is not used. N² jumps
at a profile knot, and with it the derivative of the solution, so the knots inside an inviscid piece stay nodes of
the adapted grid. The node profiles of the output are in the usual states (U, V, X, Y, Φ, Ψ).

A buried fluid region is dragged and has closed pores as described in [Classes and drag](@ref).

**Slaved buoyancy pairs.** A full inviscid cell gets the quasi-static balance of (U, D) as a cancellation of in-phase
terms of the size of k, and B, nearly imaginary at low frequency, turns the rounding of that cancellation into the
out-of-phase part, where Im k lives: each cell adds about 0.1 ε|k| / |Im k| to the rounding of Im k. Where the pair
decays within a cell it is therefore slaved to (Φ, Ψ̃), as the compaction pair of a mush (`invslaved.jl`), by the rule
of every slaved run (`slave_options`): a node is slaved when its map converges, each cell iterates its maps, with the
density slope of its own quadratic, until its reduced matrix settles, and a cell whose reduced matrix still changes by
more than 1e-4 over its last two steps splits the run there. These settings are fixed (`slave_options`): tied to
`grid_tol` instead (maps accepted at 0.1 `grid_tol` and iterated to a hundredth of that), they changed Im k and the
heating of the mush test state at 1e-4, 1e-7 and 1e-10 rad/s by at most 1e-11 on the same grid, at `grid_tol` 1e-4 and
1e-5 and in the forms the adaptation chose, and changed its grids by at most 12 %; in the soft mush column of
[Fluid form per piece](@ref) they changed Im k by at most 2.5e-9 and its grids by at most 35 %. The rows then
take the maps of each slaved range as a whole: one map per node for both of its cells, solved together with a
five-point derivative inside each knot interval, and one map per side at a knot, where the density slope jumps. The
energy flux is a small out-of-phase part of products of the fast states, so with a map per cell the flux jumped at the
shared nodes (by up to 4e-5 of the tidal power on a stratified shell at 1e-6 rad/s, where the two maps differed by
2e-6), and the grid estimate did not see it. A change of Im B of at most 100 ulp of Re B counts as rounding: with
rotation at 1e-14 rad/s Im B is about 1e-12 of Re B and known only to that level. At high frequency no node passes the
test and the rows are those of the plain cells. On the molten column (`core_prem_molten.json`) the grids adapted as
`column_grid` adapts them take 134 to 866 nodes from 1e-9 to 1e-14 rad/s, and 139 to 1118 with the grid chains of
`n_max` 20. Moving every node by 1e-12 of its radius moves Im k by at most 6.1e-6 of itself (six jitters at 8e-14
rad/s with the chain, either spin; 1.6e-6 on the grid with its cells halved), below one unit in the last place of Re
k, which is 2.2e-5 of Im k there; without the slaving the chain of negative spin moves it by 1.6e-2.

**Turning points.** Where N² passes through zero inside a knot interval (a nearly adiabatic fluid), the pair stops
decaying and the leading map −A22⁻¹A21 is singular, while the solution has a smooth inner layer of width ℓ =
|dμ²/dr|^(−1/3) (μ² = tr²/4 − det A22, the squared eigenvalues about their mean), which grows as σ^(1/3). On grids of the molten column that resolve it, the layer added
at most 1.3e-6 of the total heating. The zeros (`inviscid_zeros`) are nodes of the adapted grid (`turning.jl`). Within w
= 10ℓ of a zero the reduced matrix B is the cubic Hermite interpolant between the slaving of two virtual cells just
outside, and the map is linear; the nodes within 3w are slaved with their run without a node test, and their cells take
the map and B of each point from the bridge or from a virtual cell of width w. A zero next to a knot is bridged from one
side, by the quadratic of one virtual cell. A zero is bridged only where the reduced matrices of its virtual cells
converge; otherwise the cells around it do not converge and the run splits there into two slaved stretches (at 1e-9
rad/s on a shell of 50 km cells, nodes 38 to 63 around the zero stay full). For a chain det A22 has a K-fold zero, and ℓ
is that of the widest of the K branches (the squared eigenvalues of A22 about their mean): without rotation the width of
the degree alone. On the molten column the bridge changes Im k
by at most 1.5e-6 against fully resolved grids.

### Fluid form per piece

With `fluid_class = "auto"` (the default), and with `buried_class = "auto"`, every fluid piece is solved in the
inviscid form unless its shear stress would change the response by more than `MODEL_SHARE = 0.1` of `grid_tol`; such
a piece is solved in the viscous form (class fluid). The change is estimated per piece from the inviscid solution,
without a viscous solve, as a share of the total heating (`shear_shares`, `formchoice.jl`):

- interior cells: the shear heating b that the fluid's μ gives the inviscid motion. Its part from the gradient of the
  tangential motion, b_g = σ|μ| Σ L|V′|² / 2 per volume, counts as b_g / (1 + q) with
  q = |μ| Σ L|V′|² / (|c_t| Σ L|V|²) = (δ_v / ℓ)² and c_t = ρ(iσσ_R − σ²): first order where the viscous layer δ_v
  is thinner than the scale ℓ of the tangential motion, and bounded by the drag where it is wider. The radial strain
  is resisted by the bulk modulus and gravity, not by c_t, and is kept to first order.
- free ends (the surface, a liquid core, a free-slip face): the drag heating of the inviscid end layer times
  q / (1 + q), q = |μ|κ² / |c_t|, per spheroidal degree: the jump of its V across the end cell on its own layer,
  whose decay κ is the fast eigenvalue of that degree's block of the inviscid matrix at the end node. In a rotating
  chain the fastest layer is that of the highest degree; applied to the jump of the forced degree it gave 0.4 of the
  measured change in a soft mush column (below), against 1.0 to 1.7 per degree.
- tied ends, where the viscous form is welded (a solid core, a viscous or auto fluid piece next to it, a solid or mush
  with `slip = "noslip"`): the viscous layer of thickness about (|μ| / |c_t|)^1/2 that closes the jump of the
  tangential motion there.

|μ| stands for Im μ, so the share bounds the change of Im k and of |k|. Against the change of Im k between the two forms
(relative to Im k of the inviscid form, on which the share is computed), where it is above the noise of the viscous
reference, the estimate is 0.79 to 1.14 of it in the molten test column with its melt viscosity raised 1e6 and 1e10
times, at 1e-4 to 1e-12 rad/s, on the default and on adapted grids, 0.83 to 1.28 in a fluid shell on a solid core (drag
1e-7 to 1e-3 s⁻¹, where the welded base carries the change), and 0.95 to 1.83 in a rotating chain (`m2p`) of that molten
column (melt viscosity raised 1e6 times): within the factor 10 that `MODEL_SHARE` leaves. In a soft mush column (the
mush test state with the bulk modulus of its melt-rich layers set to 47 to 94 Pa) it is 0.17 to 3.6 of the change at
1e-4 to 1e-12 rad/s on the default grid and in the rotating chain, the lowest at 1e-10 rad/s, near the edge of that
factor. There the viscous reference needs its fluid runs slaved, or steps of 10 m at the ends of the fluid pieces: with
its runs full on steps of 0.7 to 1.4 km it closes its energy only to 0.18 to 100 at 1e-8 and 1e-10 rad/s. The share of
that column at 1e-6 rad/s depends on the grid (0.020 to 0.15 of the heating on grids that all resolve Im k, 9.4 times
the change on its adapted grid); an over-read only makes the piece viscous. In the mush test state itself the change is
above the noise of the grids (their cells cut in three against nine) only at 1e-6 rad/s, 4.6e-4 of Im k with and without
rotation, where the estimate is 4.9 to 5.6 of it, and at 1e-12 rad/s without rotation, 6.6e-6 against a noise of 1.3e-6,
where it is 0.32.

The grid adaptation decides the form per goal frequency. Each of its error estimates already solves every goal; the
pieces whose share is above the budget become viscous for that goal, and stay viscous for the rest of the grid build.
The estimated error of the grid includes the model error the choice leaves, the largest share of the pieces left
inviscid (`model_share`, at most 0.1 `grid_tol`); a check refines the grid to `grid_tol` less that share, and a check
whose estimates were made before a piece turned viscous is followed by another. A response starts in the form of the
goal nearest to its frequency (in log σ) and is solved once more if its own share asks for another viscous piece; a response far outside the goal band that needs a viscous piece no goal needed
is solved on a grid that was not adapted to that piece. Where every piece stays inviscid, the grid and its cost are
those of `fluid_class = "inviscid"`: in the molten test column with its own melt viscosity, 84 and 327 nodes at 1e-4
and 1e-12 rad/s, against 419 at 1e-4 rad/s with `"fluid"`, where Im k is within 1.6e-5 of the viscous solution.

### Accuracy and cost

Relative error in Im k of the mode (2, 2, 1) of the test interiors, against Veitchii at `grid_tol = 1e-6` with the
same profile:

| Interior | Veitchii `limited`, `grid_tol = 1e-3` | Veitchii `layers`, `grid_tol = 1e-3` | fluid1d-relax, 30 to 300 m | fluid1d-relax, 10 to 100 m |
| :--- | :--- | :--- | :--- | :--- |
| `runtests_mantle` | 7.6e-5, 0.11 s | 5.7e-5, 0.14 s | 1.1e-3, 2.0 s | 4.3e-4, 5.8 s |
| `1d_test_earth` | 5.6e-4, 0.22 s | 3.0e-6, 0.25 s | 1.3e-3, 2.0 s | 4.8e-4, 6.3 s |
| `test_mantle_mush_full_test` | 2.9e-4, 0.04 s | 8.5e-6, 0.05 s | 3.5e-4, 2.2 s | 5.6e-4, 7.2 s |

(fluid1d-relax against Veitchii `layers`.) fluid1d-relax gives each cell the layer that contains its centre, which moves
every layer face to the nearest face of its grid. Its error is therefore first order in the cell size and not monotone.
With the layer faces moved to the same grid faces, Veitchii `layers` and fluid1d-relax agree to 1e-7. The two profiles
differ by 1e-3 to 6e-2 on these interiors, more than either discretisation.

On four snapshots of the Earth-Moon run of van Dijk et al. (2026) (fluid, thin ocean, mush and solid states), Veitchii
`layers` and fluid1d-relax with `n_sub = 1` agree to 1.1e-4 in Im k2 and in the tidal power, at 0.08 to 1.1 s against
3.8 to 4.0 s per call. The run itself used `n_sub = 10`, a staircase interpolated between the layers, which changes Im
k2 by up to 1.7e-2 against `n_sub = 1`.

The first call in a Julia session compiles the solver: the first `run_tides` call of a fresh process took about 150 s
here, against milliseconds to about a second per solve afterwards.

### Stability devices

Every device of the solver that is not the plain discretisation of the equations, with its level (L0 formulation,
L1 reduction, L2 where a reduction is used, L3 discretisation and error control, L4 elimination, L5 guards) and the
cause it treats (magnitude range, cancellation, fast scales, a point where a separation breaks down, resolution,
physical admissibility). A new device states its level and cause, decides by a measured quantity (the convergence of
a reduction or a share of `grid_tol`) rather than by a threshold tuned on one interior, has a test that fails without
it, and gets a row here.

| Device | Level | Cause | Code | Decided by |
| :--- | :--- | :--- | :--- | :--- |
| Non-dimensional states and rows | L0 | magnitude | `Scales` | exact |
| Melt flux W = ϕR as mush state | L0 | cancellation | mush rows | exact |
| Dynamic pressure D and shifted potential Ψ~ stored in inviscid points | L0 | cancellation | `PointVars` | exact |
| Density slope of the cell quadratic in inviscid cells | L0 | cancellation | `inviscid_cell_mats!` | exact |
| Limited profile | L0 | admissibility | `common.limited_faces` | `profile` |
| A fast pair full, slaved (Riccati map) or algebraic (the inviscid form) | L1 | fast scales | `slaved_gap_rows`, `fluid_class` | the rows below |
| Form of a fluid piece | L2 | fast scales | `promote_forms!` | shear share of the response at most `MODEL_SHARE` = 0.1 of `grid_tol` |
| Slaved node | L2 | fast scales | `node_convergence!` | map change at most `tol` at two steps within `order` steps (`slave_options`) |
| Slaved cell | L2 | fast scales | `stretch_converge` | change of the reduced rows at most `tol` after iterating to `stop`; kept modes resolved (`resolve`); a change of Im B within `cfloor` ulp of Re B is rounding |
| One map per node of a slaved range | L1 | cancellation | `stretch_maps` | change of B at most `stop` |
| End layer of a slaved run | L1 | breakdown | `end_layer` | decay across the cell at least `end_decay` = 15 |
| Bridge at a zero of N² | L1 | breakdown | `turning.jl` | `kappa` inner widths; nodes within `band` half widths slaved |
| Equilibrium tide of the static modes | L1 | fast scales | `static.jl` | σ = 0 |
| Inertial liquid core, static core where the Bessel argument is out of range | L1, L5 | magnitude | `face_core_rows` | `AmosException` only |
| Hermite-Simpson cells, links at class boundaries and steps | L3 | resolution | `cells.jl` | fourth order |
| Nodes where the matrix jumps or a fast scale vanishes | L3 | breakdown | `singular_points` | class boundaries, steps, inviscid knots, zeros of N² |
| Heating by cell kind | L3 | cancellation | `cell_heating` | Simpson (solid, mush), the derivative of the quadratic (viscous fluid), the face flux (full and end inviscid cells), Simpson on the rebuilt states (slaved inviscid cells) |
| Heating of a cell split at a layer face | L3 | resolution | `layer_heating` | quadratic, volume fallback |
| Error estimate against the halved grid, size rule | L3 | resolution | `face_error_estimate`, `target_sizes` | goals \|k\|, Im k and the heating; halved grid split at the profile kinks; p = 4 |
| Goal frequencies, peaks, grid chains | L3 | resolution | `goal_frequencies`, `PEAKS` | up to five per span and the peaks of \|Im k\|; chains to `GRID_NMAX` = 6 |
| Start grid, passes, checks | L3 | resolution | `coarse_start`, `column_grid` | steps of at most 1/`START_CELLS` (1/128) of the column; 2 + 1 passes; at most `GRID_CHECKS` = 3 refinements while above `grid_tol` |
| Cell size floor, merged radii | L3 | magnitude | `hmin` = 10 m, `merge_tol` = 1 m | fixed |
| Chain length per frequency class | L2, L3 | resolution | `degree_class`, `RUNGS` | 0.1 σ_R and 1.2 × 2Ω; rungs 12 to 60 |
| Pivoted block elimination | L4 | magnitude | `henyey_pivot!` | a zero pivot raises `SingularPivot` |
| Core columns in BigFloat, normalised before the cast | L4 | magnitude | `get_Ic` | exact |
| Balancing before the Schur form of an end layer | L4 | magnitude | `end_layer` | exact |
| Energy closure, passivity and finiteness checks | L5 | admissibility | `report_checks` | warn at a closure off by more than 1e-2 |
| `cap_LN`, `enforce_ec` | L5 | admissibility | options | warn with the Love numbers changed and the factor of the rescaling |
| Passivity clamp | L5 | admissibility | `passivity_clamp!` | warns |

On the molten and PREM columns from 1e-6 to 1e-13 rad/s, each inviscid heating rule is the more accurate of the two in
the cells it is used for (against the grid with its cells cut in four), wherever those cells carry more than 1e-4 of
the heating: the face flux on full cells at 1e-6 and 1e-7 rad/s (2 to 10 times closer), Simpson's rule on slaved cells
from 1e-9 rad/s down (60 to 2000 times closer), where the flux of a slaved node is a small difference of large terms.

### Limits

- With rotation, the grid is adapted to chains up to degree 6, not to the full chains up to `n_max`.
- With `n_max = "auto"`, weak damping (drag ≤ 1e-6 s^-1, or an inviscid ocean over a rigid core) leaves the inertial
  band unconverged at 60; the chain stops there with a warning. The heating profile is not part of the estimate, and in
  a thick ocean it converges more slowly than Im k.
- In the fully molten state at 2 yr of the van Dijk et al. (2026) run (drag 1e-5 s^-1) the chain needs about 100 for
  1e-3 in Im k of the main mode; `"auto"` stops at 60 there without a warning.
- Rotating chains of order m = 1 (in a coplanar orbit only degree 3 forces them) close the energy and converge with the
  grid as those of m = 2 on the van Dijk et al. (2026) states. Forced at degree 3 they carry the spheroidal degree 1,
  and in the inertial band their Im k differs from the response without rotation by up to 500 times. The peak lies near
  Ω/3, the frequency of the l = 2, m = 1 r-mode, for one sense of the spin: 107 times on the molten column and 322 times
  on a mush state, within about 10 % without degree 1 and within 1e-4 in chains of 12 to 30. It has not been checked
  against an independent calculation.
- Degree 1 has no centre-of-mass condition. The drag, which acts against the rotating frame, and a core or seed
  without the Coriolis force give the column a net degree-1 momentum: up to 7e-2 of its gross momentum on the molten
  column and 0.75 on a mush state (1e-4 on the molten column without drag). Moved to the centre-of-mass frame, Im k
  of degree 3 changes by at most 1e-3, except near σ = 2Ω: 20 % at 1.95 Ω on the mush state.
- With rotation, the toroidal flow of a mush carries no relative melt flow, the n = 0 radial system of m = 0 is left
  out, and a solid core takes no toroidal traction (T = 0 at the core-mantle boundary; a solid seed sphere takes its
  regular toroidal solution).
- In chains of many degrees the slaving maps of a mush converge slowly at low frequency (the reduced matrix has a slow
  mode of size about √L / σ). At `n_max = 20` no mush node of the van Dijk et al. (2026) mush column is slaved at 1e-6
  to 1e-8 rad/s, and none of the stiff test stack below 1e-7 rad/s. The compaction layers are then Hermite-Simpson
  cells, whose heating closure falls with the grid (with the runs full, 5e-4 on the production grid of a van Dijk et al.
  (2026) mush state at 1e-9 rad/s, 9e-6 on a grid twice as fine). Near-synchronous spin reaches these frequencies
  (σ = 2(Ω − n) for the (2, 2) tide).
- The grid is adapted down to the lowest dynamic forcing frequency (`goal_frequencies`), since the boundary layers thin
  as the frequency falls: on a grid adapted at 1e-12 rad/s, Im k at 1e-14 rad/s is 2.2 % off for the molten state
  (`core_prem_molten.json`) and 3.5 % off for the solid one. A layer whose shear pair is not slaved and whose effective
  rigidity |μ̃| ≈ σ η is small keeps the most nodes, as its shear layers thin as (σ η)^(1/2): the molten state, whose
  inner core has η = 5e14 Pa s, takes 866, 1330 and 2180 nodes at 1e-14, 1e-15 and 1e-16 rad/s (degree 2, no rotation),
  nearly all in the inner core. About half of them serve the heating goal there: adapted to k and Im k alone, the grid
  at 1e-13 rad/s and `grid_tol` 1e-4 has 515 instead of 1044 nodes, and the heating of single layers is then off by up
  to 7.1e-4 instead of 4.0e-4 (the total-heating goal does not bound single layers). The solid PREM and tutorial states
  take at most 101 nodes at 1e-12, 1e-15 and 1e-17 rad/s.
  With rotation, the m = 0 chain of the molten state closes its energy within 5.3e-5 from 1e-14 to 8e-12 rad/s on
  these grids.
- The equilibrium tide needs a column without shear modulus at σ = 0 over a liquid core or a seed (see Static response).
- A seed sphere leaves out the Coriolis force inside it; its dissipation is the work through r0
  (see [Seed sphere](@ref)).
- By default only the mush and inviscid runs are slaved. Fluid and solid runs can be slaved as well (`slave_classes`,
  see `slaved_gap_rows`), on stretches that split where a node or cell does not converge. From the coarse start of
  `column_grid` the mush test state at 1e-16 rad/s takes 525 nodes at `grid_tol` 1e-3 either way (Im k within 9.3e-5 of
  the grid with its cells cut in three). On a rotating chain the slaved maps depend on their radial derivative: a cell
  across a kink of the material profile puts k off by 1.5e-6 on the test stack (80 cells; the grid estimate gives
  1.6e-6), against 4.2e-5 with one map per cell. A viscous fluid left full does not converge near a resonance: the
  molten state with `fluid_class` and `buried_class` set to `"fluid"` closes its energy only to 1.6 to 1.7 at 1.17e-3
  rad/s (degree 2, |k| = 2.2) and to 0.14 at 1e-3 rad/s, on its grid and with its cells cut in three and nine. The grid
  estimate does not see this, as the closure does not change with the grid: the first call for 1e-3 to 1e-2 rad/s logs
  an estimated error of 7.9e-4 at `grid_tol` 1e-3 (goals 1e-3 and 9.6e-3 rad/s, where Im k is within 4e-5 of the grid
  with its cells cut in nine). With the fluid runs slaved it closes to 7.3e-5, and its heating is that of the inviscid
  class (the default form there) to 1.3e-3. Below 1e-12 rad/s the viscous form does not converge. On the grids that
  `"auto"` adapts for the molten state at 1e-14 and 1e-16 rad/s, and on the first with its cells cut in three, the
  viscous form, with its fluid runs full or slaved, puts Im k off by 4.7 % to a factor of 5e10, with either sign, and
  its energy closure is off by 0.045 to 1.0, where the inviscid form (chosen there by `"auto"`) closes within 1.3e-4. A
  grid adapted in the viscous form with the fluid runs slaved reaches an estimated error of 0.31 on 80440 nodes at 1e-14
  rad/s, and the grid log warns. At 1e-12 rad/s the viscous form with its runs full converges on its own adapted grid;
  with the fluid runs slaved its adapted grid does not (estimated error 2.2 on 15839 nodes, Im k of the wrong sign). The
  cause has not been established.
- In a fluid state with a thin mush above the core, a mode faster than compaction appears in that mush whose physical
  origin has not been identified.
- A buried fluid of the viscous class directly on a solid or inertial core is welded to it in the spheroidal blocks
  (free slip in the toroidal ones); the inviscid class meets such a core free slip.
- A fluid layer of constant density and finite bulk modulus is unstably stratified (N² = −g²ρ/K). Near σ = 0 its
  response then depends on the face conditions: under a 5e10 Pa lid, a welded ocean (`buried_class = "off"`) and a
  free-slip one differ by up to 9e-5 in Re k at K = 5e10 Pa, and by 1e-9 at K = 1e16 Pa.

### Function Documentation

```@autodocs
Modules = [Obliqua.Veitchii]
Pages = ["veitchii/forced.jl", "veitchii/static.jl", "veitchii/solve.jl", "veitchii/seed.jl"]
```
