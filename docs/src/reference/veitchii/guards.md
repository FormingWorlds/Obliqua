```@meta
CollapsedDocStrings = true
```

# Veitchii L5: guards

The levels above decide what to solve and how. This level states how far a result can be trusted, and what the solver
reports when it cannot.

## Precision budget

At low frequency the dissipative part of the response is tiny: on the molten test column Re k₂ stays at 0.93423 from
10⁻⁶ to 10⁻¹⁵ rad/s while Im k₂ falls from −3.7e-5 to −6.5e-14. One rounding of k is then ε|k| / |Im k| relative to
Im k: 3e-4 at 10⁻¹⁴ rad/s. A step whose rounding is a multiple of that sets the precision of Im k:

- each full inviscid cell adds about 0.1 ε|k| / |Im k|, as it forms the quasi-static balance of the buoyancy pair as
  a cancellation,
- a slaved cell forms its reduced matrix B by elimination, which keeps Im B to its own rounding.

!!! details "Example: Im k at 10⁻¹⁴ rad/s"
    **Scenario.** The molten column forced at 10⁻¹⁴ rad/s, as a planet near synchronous spin is.

    **Difficulty.** With the buoyancy pairs full, the rounding of the quasi-static balance in every ocean cell adds up.

    **Resolution.** Slaving the pairs keeps the rounding below one rounding of k relative to Im k.

    ```@raw html
    <div class="vx-fig">
    <img class="display-light-only" src="../../assets/veitchii/veitchii_rounding.svg" alt="Change of Im k2 when every node moves by 1e-12 of its radius, against frequency, on the molten column with the buoyancy pairs slaved and full.">
    <img class="display-dark-only" src="../../assets/veitchii/veitchii_rounding_dark.svg" alt="Change of Im k2 when every node moves by 1e-12 of its radius, against frequency, on the molten column with the buoyancy pairs slaved and full.">
    </div>
    ```

    **How to read the plot.** The molten column, degree 2, no rotation, on the grid adapted at each frequency
    (`grid_tol = 1e-3`). Every node is moved by a random 10⁻¹² of its radius, three times, and the largest relative change of
    Im k₂ measures its rounding. Orange: the same grid with the buoyancy pairs full (`slave_classes = (:mush,)`). Dashed:
    ε|k| / |Im k|, one rounding of k relative to Im k.

    **What the plot shows.**

    - Down to 10⁻⁹ rad/s both rules round at 2e-8 or less.
    - With full pairs the rounding then grows by one to two decades per decade of frequency: 1.2e-5 at 10⁻¹² rad/s,
      0.12 at 10⁻¹⁴ rad/s, where Im k itself is 15 % from the slaved value, and 2.7 at 10⁻¹⁵ rad/s, where it is 2.2 times
      the slaved value. From
      10⁻¹⁰ to 10⁻¹⁴ rad/s it is 2.5 to 400 times ε|k| / |Im k|.
    - Slaved, the rounding stays below ε|k| / |Im k| from 10⁻⁸ rad/s down: 4e-8 at 10⁻¹² rad/s, 2.4e-6 at 10⁻¹⁴ rad/s
      and 2.1e-5 at 10⁻¹⁵ rad/s. What sets this remaining floor was not separated here. The full cells left in the
      column (the inner core, the ends of the ocean, the cells around the zeros of N²) are the likely source.

## Checks and warnings

- **Energy closure.** The heating integrated over the column against the tidal work −pref Im k, with a warning where it
  is off by more than 1e-2 (`report_checks`, with passivity and finiteness).
- **Grid error.** `column_grid` logs the estimated error of its grid and warns when it is above `grid_tol` after
  `GRID_CHECKS` refinements.
- **Chain length.** With `n_max = "auto"`, a chain that is not converged at 60 stops with a warning.
- **`cap_LN`, `enforce_ec` and the passivity clamp** change the Love numbers only with a warning that states the
  factor.
- **Energy budget of a gas column.** `gas_budget` closes the tidal work and the work of the heating against the
  dissipation and the energy through the top ([Gas-Phase](@ref)). The gas piece is not part of `run_tides`, so the
  caller checks this closure.

## Accuracy and cost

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

On four snapshots of the Earth-Moon run of [van Dijk et al. (2026)](../bibliography.md#Porous-tides) (fluid, thin ocean, mush and solid states), Veitchii
`layers` and fluid1d-relax with `n_sub = 1` agree to 1.1e-4 in Im k2 and in the tidal power, at 0.08 to 1.1 s against
3.8 to 4.0 s per call. The run itself used `n_sub = 10`, a staircase interpolated between the layers, which changes Im
k2 by up to 1.7e-2 against `n_sub = 1`.

### Accuracy of the gas piece

The checks are in `test/test_veitchii_gas.jl`. Measured on an isothermal Earth-like atmosphere (250 K, R\_s = 287
J kg⁻¹ K⁻¹, Γ₁ = 1.4), a steam-like one (1500 K, 260 bar) and a smooth non-isothermal one, over a stiff interior. σ\_L
is the Lamb frequency of degree 2 at the ground.

| Check | Measured |
| :--- | :--- |
| ground pressure and k\_g against a separate Python solver (shooting from the top, rtol 1e-11), σ = 0.5 and 1.5 σ\_L | 3.2e-9 and 9e-8 |
| thermal forcing (heating and ground flux) against the same solver | at most 8e-8 at 20 cells per scale height |
| the potential of the thermal tide against Poisson's equation with the column's own motion | within 1e-6 (the check's own quadrature error is 2.6e-7) |
| rotating chain (traditional approximation, degrees 2 to 10) against a Python solver with a top per Hough mode | 5e-9 |
| static limit k / k\_g − 1 = (2n + 1) H / R | coefficient 1.010 (Earth-like) and 1.113 (steam-like, ten times H / R) |
| order of the gas cells | 16.1 for halved cells (fourth order) |
| energy budget (tidal work + heating work = dissipation + F\_top) | at most 1.3e-12 |
| slaved gas against the full rule on 1280 cells per scale height, no cooling, drag 0.05 σ\_L, 10⁻⁸ rad/s, 4 cells per scale height | 1.6e-5 in Im k, 1.3e-6 in Re k |
| heated slaved gas against the full rule on 1280 or 5120 cells per scale height, cooling 10⁻³ σ\_L, 4 cells per scale height | k\_J within 1.3e-5 (Re) and 6e-6 (Im) at 10⁻⁹ rad/s, 1.5e-5 and 8.9e-6 at 10⁻¹³ rad/s |
| Im k\_J at 10⁻¹³ rad/s against the law Im k\_J ∝ σ from 10⁻⁹ rad/s | 1.2e-3 (cooling 0.1 σ\_L) and 2e-5 (10⁻³ σ\_L) |

The first call in a Julia session compiles the solver: the first `run_tides` call of a fresh process took about 150 s
here, against milliseconds to about a second per solve afterwards.

## Limits

- With rotation, the grid is adapted to chains up to degree 6, not to the full chains up to `n_max`.
- With `n_max = "auto"`, weak damping (drag ≤ 1e-6 s^-1, or an inviscid ocean over a rigid core) leaves the inertial
  band unconverged at 60, and the chain stops there with a warning. The heating profile is not part of the estimate, and in
  a thick ocean it converges more slowly than Im k.
- In the fully molten state at 2 yr of the van Dijk et al. (2026) run (drag 1e-5 s^-1) the chain needs about 100 for
  1e-3 in Im k of the main mode, and `"auto"` stops at 60 there without a warning.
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
  out, and a solid core takes no toroidal traction (T = 0 at the core-mantle boundary, while a solid seed sphere takes its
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
- A seed sphere leaves out the Coriolis force inside it, and its dissipation is the work through r0
  (see [Seed sphere](@ref)).
- By default only the mush and inviscid runs are slaved. Fluid and solid runs can be slaved as well (`slave_classes`,
  see `slaved_gap_rows`), on stretches that split where a node or cell does not converge. From the coarse start of
  `column_grid` the mush test state at 1e-16 rad/s takes 525 nodes at `grid_tol` 1e-3 either way (Im k within 9.3e-5 of
  the grid with its cells cut in three). On a rotating chain the slaved maps depend on their radial derivative: a cell
  across a kink of the material profile puts k off by 1.5e-6 on the test stack (80 cells, where the grid estimate gives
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
  rad/s, and the grid log warns. At 1e-12 rad/s the viscous form with its runs full converges on its own adapted grid.
  With the fluid runs slaved its adapted grid does not (estimated error 2.2 on 15839 nodes, Im k of the wrong sign). The
  cause has not been established.
- In a fluid state with a thin mush above the core, a mode faster than compaction appears in that mush whose physical
  origin has not been identified.
- A buried fluid of the viscous class directly on a solid or inertial core is welded to it in the spheroidal blocks
  (free slip in the toroidal ones), while the inviscid class meets such a core free slip.
- The gas piece is used through the Julia interface only, and its grid is not adapted: its cells are set by the
  profile levels and `per_H`, and every level is a node, so a densely sampled profile makes it expensive.
- A slaved gas stretch needs end cells in which its layer decays by exp(−15), |λ| h ≥ 15. On finer cells the gas is
  left full, and the full cells are accurate only once they resolve the layer (|λ| h well below one). Between the two
  neither form is accurate: in the weakly cooled atmosphere of the evidence in
  [L2](@ref "Veitchii L2: where a reduction is used"), 12 to 40 cells per scale height put k\_J 0.16 to 3 % off,
  against 2.4e-5 on 8 cells (slaved) and 1.3e-5 on 160 (full). Check every atmosphere on two values of `per_H`.
- A heated slaved gas range that contains a bridged zero of N² is refused with an error.
- In a heated slaved gas, Im k\_J at 10⁻¹³ rad/s approaches the full rule only to about 3e-6 as the cells shrink. The
  cause of this floor has not been established. The heating work of the ground end cell is 4.7e-5 of the total low, of
  the order of 1/(|λ| H) of the layer's own work, from the coefficients frozen across the layer, and the drag of the
  end cells is 2.7e-3 high.
- A fluid layer of constant density and finite bulk modulus is unstably stratified (N² = −g²ρ/K). Near σ = 0 its
  response then depends on the face conditions: under a 5e10 Pa lid, a welded ocean (`buried_class = "off"`) and a
  free-slip one differ by up to 9e-5 in Re k at K = 5e10 Pa, and by 1e-9 at K = 1e16 Pa.

## Devices at this level

| Device | Level | Cause | Code | Decided by |
| :--- | :--- | :--- | :--- | :--- |
| Energy closure, passivity and finiteness checks | L5 | admissibility | `report_checks` | warn at a closure off by more than 1e-2 |
| `cap_LN`, `enforce_ec` | L5 | admissibility | options | warn with the Love numbers changed and the factor of the rescaling |
| Passivity clamp | L5 | admissibility | `passivity_clamp!` | warns |

## Functions

The functions of this level (heating and energy closure), from `heating.jl` in `src/veitchii/`.

```@autodocs
Modules = [Obliqua.Veitchii]
Pages = ["veitchii/heating.jl"]
```
