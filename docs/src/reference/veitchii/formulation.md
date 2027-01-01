```@meta
CollapsedDocStrings = true
```

# Veitchii L0: formulation

This level states what Veitchii solves. It is exact within its physical assumptions: linear response, a spherically
symmetric background, harmonic forcing at one frequency σ, and a Coriolis chain truncated at `n_max`. Every later
level approximates it.

## The radial system

A tidal potential of degree n and frequency σ deforms every spherical shell of the planet in the same angular
pattern. What changes with depth is the amplitude, so the problem reduces to ordinary differential equations in the
radius r. Per degree the state of a point is

- U and V, the radial and tangential displacement,
- X and Y, the radial and tangential traction (stress on a spherical surface),
- Φ, the perturbed gravitational potential, and Ψ, its radial derivative plus a gravity term,
- in a mush also the pore pressure P and the melt flux W = ϕR relative to the matrix,
- with rotation, the toroidal displacement W and traction T of each toroidal degree.

These obey y′ = A(r) y, where the matrix A holds the density, gravity, moduli, drag and frequency at r. The
centre (an analytic core or a [seed sphere](@ref "Seed sphere")) supplies the conditions at the first node, and a
free, unloaded surface supplies those at the last. The Love number is k = Φ(R) minus the forcing.

This is a boundary value problem: the conditions sit at both ends. A shooting method integrates independent solutions
from the centre outward and combines them at the surface. In a layer with a fast mode, one of those solutions grows
as exp(|λ| Δr), and over a thick layer it overflows: [Kamata (2023)](../bibliography.md#Porous-tides) reports this for the compaction mode of a porous
layer. Veitchii instead **relaxes**: it writes the equations of every cell at once and solves the whole column as one
block system, so no solution is ever carried across a layer.

## Material profile

The interior profile is a limited profile through the layer centres
(`common.limited_faces`): linear in density and porosity, log-linear in viscosity, permeability and moduli. A step
between uniform layers stays a step at their face, so the class boundaries of the input stay sharp and the result
does not depend on the input layer spacing. Inside a monotone run of layers the gap at a face is closed (one
fraction for all quantities, `common.face_closure`), so a front that rises through the layers moves continuously
(`veitchii.profile = "limited"`, the default, while `"layers"` keeps every layer constant, as `fluid1d-relax`). Class
boundaries inside a layer interval are located on the profile instead of at the nearest cell face.

## Classes and drag

The class of a piece of the column follows from statements on the profile at its midpoint:

| STATEMENT | DEFINITION |
| :--- | :--- |
| fluid-like | viscosity below `visc_fluid`, or, with `fluid_criterion = "skeleton"`, no drained frame |
| porous | porosity at or above `porosity_thresh` and a positive permeability |
| loss-dominated | loss modulus above the storage modulus (drag with `"skeleton"`) |

- **Fluid**: fluid-like. The region connected to the surface takes `fluid_class`. Any other fluid-like region (under a
  lid, between two solids, on the core) takes `buried_class`. With `buried_class = "off"` (the default) it is classed
  as mush or solid below, so only the surface-connected fluid is fluid.
- **Mush**: not fluid-like and porous.
- **Solid**: the rest. A solid below the porosity threshold takes the undrained bulk modulus.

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

## Gas piece

`with_gas` adds a piece of class gas above the surface of the interior column: the atmosphere of
[Gas-Phase](@ref), from the ground up to `x_top` scale heights. Its nodes are inviscid nodes. Per spheroidal degree
they carry U, Φ, the dynamic pressure D = ρaU − ρΦ − X (with the gravity a of the background atmosphere, which
includes the mass of the air) and Ψ̃, and the tangential rows are algebraic, as in the [Inviscid fluid](@ref). Four
things differ:

- **Gas law.** The bulk modulus is the effective modulus of the radiative cooling, K\_eff, and the buoyancy is the form
  Q\_b without cancellation (`gas_law`, `gas_buoyancy`). A radial drag σ\_Rr adds to the radial inertia.
- **Heating.** A heating J per unit mass adds a source to the divergence row of every gas node and cell, and a heat
  flux Q\_s into the ground adds a jump of U to the link at the ground. Both go to the right-hand side of the system,
  next to the tidal forcing (`gas_heating`).
- **Ground.** The gas meets the interior through a link. U, X, Φ and Ψ are continuous, apart from the jump of U by Q\_s.
- **Top.** The last node at `x_top` takes the radiation condition: the atmosphere is taken as uniform above it, and the
  rows admit no free wave that comes down from above, with the potential of an empty exterior (`gas_top_rows`, and
  `gas_top_rows_chain` for a rotating chain, whose degrees the Coriolis force couples at the top as well).

## Seed sphere

With `core_props = "core"` the column starts at the first layer boundary r\_C on an analytic homogeneous core of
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
  solution, W = j\_l(k r) with k^2 = ρ σ (σ − i σ\_R) / μ, and a liquid seed takes no traction (T = 0). The Coriolis force
  inside the seed is left out.
- **Heating**: a seed (or core) with a lossy shear or bulk modulus dissipates the work flowing into it through r0,
  which its exact solution conserves. That work is counted (`seed` of the heating, in the first layer), in the channel
  of its lossy modulus. On a uniform Maxwell sphere the seed of 3000 km holds 31 % of the heating and equals the cells
  of a column seeded at 1500 km plus that seed to 1.1e-11, and the closure is 1.5e-10. Left out, it would put the closure
  off by its share (5.7e-4 on the molten PREM column at 1e-8 rad/s). A liquid or elastic seed is lossless.

r0 must be positive, and the regular solutions (r0/R)^(l+2) must stay above 1e-290 for every degree l of the column
(r0 = 1e-6 R reaches degree 46). Against the core start at the same mass, a layered body (solid or liquid inner core,
liquid outer core, mantle) agrees to 5e-13 without rotation. With rotation the resolved liquid outer core adds its own
Coriolis response (1e-5 to 5e-5 in k of that body), which the analytic core leaves out.

## Rotation

With `coriolis = "full"` the momentum equation carries the Coriolis force 2 i σ ρ Ω ẑ × u of the spin Ω (`axial`), on
the whole mixture (the relative melt flow of a mush feels no Coriolis force). At fixed order m the force couples the
forced degree n to the spheroidal degrees of its parity and the toroidal degrees of the other parity (for m = n = 2:
S2, T3, S4, T5, ...), up to `n_max`. Every node then carries the states of all these degrees: one spheroidal block per
spheroidal degree and a toroidal block (displacement W, traction T) per toroidal degree. The toroidal interfaces follow
the slip condition of the spheroidal ones (with `slip = "freeslip"`, T = 0 on both sides of a fluid face), and T = 0 on
the mantle side of the core and at the surface. `"traditional"` keeps the tangential part of the force only.

The response then depends on m and on the sign of σ, so there is one frequency table per (n, m, sign of σ). A mode at
σ < 0 is solved at |σ| with the spin reversed and conjugated, k(σ; Ω) = conj k(-σ; -Ω). For m = 0 the response is even
in Ω and both signs share one table. Static modes (σ = 0) feel no Coriolis force and are solved without it. The Coriolis
force does no work, so the heating still equals the tidal work of the forced degree, and the toroidal flow adds to the
shear and drag channels.

Cost per solve on the test stack of the unit tests (1000 m grid, slaved rule), against 0.013 s for the degree alone:
0.15 s at `n_max = 6`, 0.66 s at 12, 2.6 s at 20. In that stack (2Ω/σ = 20) Im k changes by 2e-5 from `n_max = 8` to 12.

!!! details "Evidence: the spin splits a Kelvin mode"
    A rotating body splits each mode by its sense of travel. The figure below checks the sign
    convention on a homogeneous inviscid fluid sphere (density 5000 kg m⁻³, nearly incompressible, a small liquid core
    at its centre, drag 2e-3 ω₂), forced at degree 2, m = 2, with Ω = 0.05 ω₂ and chains to degree 8. Without spin
    the n = 2 Kelvin (fundamental) mode peaks at its frequency ω₂. With the spin it moves to ω₂ + Ω for σ > 0 in the convention of
    `build_spectrum` (σ = mΩ − s n\_orb), and with the spin reversed to ω₂ − Ω. A
    splitting of mΩ/n = Ω is what the Kelvin mode is expected to show (Ledoux constant 1/n). Every other rotating
    check of the tests is unchanged under Ω → −Ω, and this one is not (`test_veitchii_smoke.jl`).

    ```@raw html
    <div class="vx-fig">
    <img class="display-light-only" src="../../assets/veitchii/veitchii_kelvin.svg" alt="Minus Im k2 of a fluid sphere against forcing frequency near its degree-2 Kelvin mode, without spin and with the spin in either sense.">
    <img class="display-dark-only" src="../../assets/veitchii/veitchii_kelvin_dark.svg" alt="Minus Im k2 of a fluid sphere against forcing frequency near its degree-2 Kelvin mode, without spin and with the spin in either sense.">
    </div>
    ```

    **How to read the plot.** −Im k₂ against σ / ω₂, ω₂ = (4/5 · 4πGρ/3)^(1/2) the frequency of the Kelvin mode of
    degree 2 without rotation. Dotted lines at 0.95, 1.00 and 1.05.

### Coriolis per region

`coriolis_off` lists regions without the force, for instance `["buried_fluid"]` for a liquid core in the column whose
inertial waves the chain cannot resolve. The labels follow the classes (see [Classes and drag](@ref)):
`"surface_fluid"` is the fluid connected to the surface, `"buried_fluid"` every fluid below a solid (a liquid core in
the column, a basal or subsurface ocean, only with `buried_class` on, else these regions are mush or solid), `"mush"`
and `"solid"` the other pieces. They follow the profile as it evolves and add no nodes. A piece without the force
keeps its toroidal and higher-degree states, uncoupled inside the piece. They connect to the rest of the column only
through the interface conditions. The force does no work, so the energy closure holds with any choice, but switching it
off is an approximation, not a limit of the equations. Without the key every piece rotates. The solver keyword
`cor_classes` of a chain (`Veitchii.rotating_chain`) restricts the force to node classes instead, and a node feels the
force where both allow it.

### Chain length

How many degrees a chain needs depends on the forcing frequency. Above the inertial range the Coriolis coupling is weak
and the chain converges within a few degrees. In the inertial band σ < 2Ω the forced flow reaches high degrees, and
below the drag rate σ\_R the coupling is set by 2Ω/σ\_R rather than by σ. With `n_max = "auto"` the forcing frequencies
of every group (n, m, sign of σ) are split into three classes, each with its own frequency table:

| CLASS | FREQUENCIES | CHAIN LENGTH |
| :--- | :--- | :--- |
| slow | \|σ\| ≤ σ\_R / 10 | 12, 20, 30, 40 or 60, from the sums |
| band | σ\_R / 10 < \|σ\| < 1.2 × 2Ω | 12, 20, 30, 40 or 60, from the sums |
| fast | \|σ\| ≥ 1.2 × 2Ω | 12 |

σ\_R is the smallest drag rate of any layer. Every group is first solved at chain length 12. For a slow or band group the
shares of its modes in the five sums PROTEUS forms from the Love numbers (`sum_coefficients`: power, spin torque, the two
orbit rates and the plain mean) give the weights of an error estimate: at up to three frequencies of largest share,
plus the highest frequency of the group, the change of Im k from the next shorter chain (8 below 12), averaged with
these shares and scaled by the share of the group. The chain grows one rung at a time until the estimate is within
`table_rtol_k` for every sum, the tolerance of the frequency tables on the same sums. At 60 it stops with a warning.
The group is then solved again at that length. Each group meets the tolerance on its own, so with several groups near it
their errors can add.

The rung of every group is kept per output folder and starts the next call. It descends one rung after two calls in a
row with the estimate below a tenth of the tolerance. A rung that has to climb back right after descending is kept
for ten calls. A solve that fails at a longer chain ends the climb (or the final solve) at the rung below, with a
warning.

On three snapshots of the Earth-Moon run of [van Dijk et al. (2026)](../bibliography.md#Porous-tides) (fluid, mush and thin-ocean
states, drag 1e-5 s^-1, real spin and a 5 h day), chain length 12 is within 8.3e-5 of the longest converged chain in
Im k at σ ≤ σ\_R / 10 and within 5.7e-6 at σ ≥ 1.2 × 2Ω. On the inviscid fluid shell of the unit tests (spin 0.2 Ωd,
drag 0.04 Ω) the fast class holds too (1.4e-7), but at σ\_R / 30 chain length 12 is 20 % off: there the slow class climbs.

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

## Static response

At σ = 0 a relaxing rheology (Maxwell, Andrade, Burgers, Sundberg-Cooper) keeps no shear modulus, and a column over a
liquid core is a fluid in hydrostatic equilibrium. Its Love number is then the equilibrium tide of the density profile
(`equilibrium_k`): the static fluid system of [Saito (1974)](../bibliography.md#Viscoelastic-tides) in (y5, y6), with y1 = y5 / g, integrated by RK4 on the knots
of the profile in about 0.4 ms. It depends on the density alone, at any compressibility, and the face solve tends to it
as σ → 0. On a seed sphere the integration starts at the first layer centre, with the regular solution of the uniform
sphere below it, whatever the class of the first node. A column that keeps a shear modulus at σ = 0 (`elastic`,
`voigt`, `none`) or has a core that is not liquid (without a seed) is solved at 1e-18 rad/s instead, with a warning:
the frequency below which a mode counts as static (`STATIC_SIGMA`), so that k is continuous there. Its grid is adapted
at that frequency when every mode of the call is static. Static modes return Re k only.

## Exact changes of variables

The rows are written in variables that keep every number near order one and every cancellation exact:

- **Non-dimensional states and rows** (`Scales`): radius, density, gravity and moduli in planet units.
- **Melt flux W = ϕR** in a mush instead of the relative displacement R, which diverges as ϕ → 0.
- **Dynamic pressure D = ρgU − X − ρΦ** in the inviscid class, stored in the slot of X (`PointVars`). At low
  frequency the tangential motion is V = D / (rρ s\*), s\* = σ(σ − iσ\_R), so D is a small difference of the large terms
  ρgU, X and ρΦ. Stored as a state, it keeps its full relative precision.
- **Ψ̃ = Ψ + 4πGρU** in inviscid cells, with ρ′ the slope of the quadratic through the densities at the two nodes and
  the midpoint of each cell (`add_density_slope!`). The change of variables is then exact on every cell, also across a
  kink of the profile.
- **Ψ̃ stored at gas nodes.** An inviscid node stores Ψ and its cells use Ψ̃, while a gas node stores Ψ̃ itself. The
  ground link and the top rows convert with Ψ = Ψ̃ − 4πGρU (`gas_psi_rows!`), and the output converts back.

!!! details "Evidence: why a gas node stores Ψ̃"
    **Scenario.** An isothermal test atmosphere heated at a frequency far below its cooling rate, σ ≪ σ\_C.

    **Difficulty.** The air then moves in a steady circulation. Its displacement U grows as 1/σ, while Im k\_J falls
    as σ. The term 4πGρU is then 1.6e5 to 1.6e9 times Ψ from 10⁻⁹ to 10⁻¹³ rad/s.
    With Ψ stored, Im k\_J was 9 % off at 10⁻¹¹ rad/s and wrong below about 3 × 10⁻¹² rad/s, and a 256-bit solve of the
    same rows was still 2 % off at 10⁻¹¹ rad/s: the rows themselves had lost the digits.

    **Resolution.** With Ψ̃ stored, Im k\_J / |k\_J| at 10⁻¹³ rad/s is −1.874616e-9, against −1.874618e-9 from a 256-bit
    solve (with the row scaling of [L4](@ref "Veitchii L4: elimination")). The tidal k at 10⁻⁹ rad/s moves by 3e-12.

## Rule: the leading balance belongs in A

Every later level is local: a node test, a cell test, an end layer or a slave map reads A at a point or on one cell.
So the variables must put every term of the leading balance into A itself, not into its radial derivative. The
change y → T(r) y is exact in the continuous problem but not in what a local test sees.

!!! details "Example: what a local test sees in a nearly adiabatic core"
    **Scenario.** The outer core of the molten test column (`core_prem_molten.json`) is nearly adiabatic: its
    buoyancy frequency N² = −g(ρ′/ρ + ρg/K) is a small difference of two terms and changes sign nine times.

    **Difficulty.** In the physical states (U, V, Φ, X, Y, Ψ), ρ′ enters only through the way A changes with r. A local
    test then sees the frozen buoyancy ρg²/K alone: 44 times the true |N²| in the median of the outer core (21 to 160
    times between the 10th and 90th percentile), and positive everywhere, without the zeros.

    **Resolution.** In (U, Φ, D, Ψ̃) with the density slope of each cell, the buoyancy Q = ρ′ + ρ²g/K = −ρN²/g is in A,
    and the local rates and zeros are the true ones ([L1](@ref "Veitchii L1: reduction") shows them). This is also why
    the viscous fluid form, which keeps the physical states, cannot be slaved at low frequency in this column.

## Devices at this level

| Device | Level | Cause | Code | Decided by |
| :--- | :--- | :--- | :--- | :--- |
| Non-dimensional states and rows | L0 | magnitude | `Scales` | exact |
| Melt flux W = ϕR as mush state | L0 | cancellation | mush rows | exact |
| Dynamic pressure D and shifted potential Ψ~ stored in inviscid points | L0 | cancellation | `PointVars` | exact |
| Density slope of the cell quadratic in inviscid cells | L0 | cancellation | `inviscid_cell_mats!` | exact |
| Buoyancy of the gas without cancellation | L0 | cancellation | `gas_buoyancy` | exact |
| Shifted potential Ψ~ stored at gas nodes | L0 | cancellation | `point_vars` of a gas point, `gas_psi_rows!` | exact |
| Limited profile | L0 | admissibility | `common.limited_faces` | `profile` |

## Functions

The functions of this level (states, material, classes and the Coriolis chain), from `vars.jl`, `material.jl`, `seed.jl`, `chain.jl`, `coriolis.jl`, `inviscid.jl` in `src/veitchii/`.

```@autodocs
Modules = [Obliqua.Veitchii]
Pages = ["veitchii/vars.jl", "veitchii/material.jl", "veitchii/seed.jl", "veitchii/chain.jl", "veitchii/coriolis.jl", "veitchii/inviscid.jl"]
```
