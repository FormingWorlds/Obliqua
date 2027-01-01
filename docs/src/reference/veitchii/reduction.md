```@meta
CollapsedDocStrings = true
```

# Veitchii L1: reduction

Some states of a node change with radius far faster than the rest. Where they do, the cells need not carry them: the
fast pair can be **slaved** to the slow states, or replaced by its **algebraic** limit. This level states the
reductions and their closed forms, and [L2](@ref "Veitchii L2: where a reduction is used") decides where they are used.

## Fast pairs

Each fast pair is two states whose local rates ±λ are large compared with those of the other states:

| Pair | Where | Physics | Thickness of its layers |
| :--- | :--- | :--- | :--- |
| compaction (P, W) | mush | melt flow relaxes the pore pressure | the compaction length |
| shear (V, Y), and (W, T) with rotation | viscous fluid, soft solid | viscous stress against inertia, drag and the Coriolis force | about (\|μ\| / \|c\_t\|)^(1/2), c\_t = ρ(iσσ\_R − σ²) |
| buoyancy (U, D) | inviscid fluid, gas | a stratified fluid displaced radially | 1 / \|λ\|, λ² ∝ n(n+1) N² / (r² σ(σ − iσ\_R)) |

Far from the ends of a layer the pair follows the slow states in a quasi-static balance (the undrained mush, the
hydrostatic fluid). At an end that balance does not fit the conditions, and a **boundary layer** forms: a mode that
decays a few 1/|λ| from the end.

## The slow manifold

Split the state into slow states x and fast states z:

```
x' = A11 x + A12 z
z' = A21 x + A22 z          (the eigenvalues of A22 large)
```

Away from boundary layers the solution lies on a slow manifold z = H x. The map H obeys a Riccati equation, and the
slow states a reduced system:

```
H' + H (A11 + A12 H) = A21 + A22 H
x' = B x,    B = A11 + A12 H
```

Its leading term H0 = −A22⁻¹ A21 is the quasi-static balance. The departure z̃ = z − H x is the boundary layer. It
obeys z̃′ ≈ (A22 − H A12) z̃ and decays away from the end that excites it. This is standard singular-perturbation
theory.

## Three forms of a fast pair

| Pair | Full | Slaved | Algebraic |
| :--- | :--- | :--- | :--- |
| compaction (P, W) | Hermite-Simpson cells | `SlaveSpec(:mush)` | none |
| shear (V, Y), (W, T) | Hermite-Simpson cells | `SlaveSpec(...; set = :pair)` | the inviscid class (μ → 0) |
| buoyancy (U, D) | `InviscidCell` | `SlaveSpec(:inviscid)` | none (σ → 0 is the [Static response](@ref)) |

The algebraic form loses the pair's own physics, while the slaved form keeps it to the order of its iteration. Reductions
nest: the fastest pair goes first, in its cheapest valid form, and the next pair is tested on the reduced system. The
inviscid class is that nesting: shear algebraic, then buoyancy slaved, leaving (Φ, Ψ̃).

!!! details "Example: the buoyancy pair of a magma ocean"
    **Scenario.** The molten test column (`core_prem_molten.json`) is a solid inner core under a magma ocean that
    reaches the surface. In the inviscid form ([Inviscid fluid](@ref)) the ocean carries the buoyancy pair (U, D) and
    the slow pair (Φ, Ψ̃).

    **Difficulty.** The slow states change on the scale of the planet, with rates of 10⁻⁷ to 3 × 10⁻⁶ per metre at
    every frequency. The buoyancy pair grows as σ^(−1/2) below the drag rate, a thousandfold for every six decades.
    At 10⁻¹² rad/s its layers are 10 to 100 m thick in the outer core and about 1 m near the surface.

    **Resolution.** Where |λ| h is large the pair is slaved. At 10⁻⁶ rad/s no node is slaved: |λ| h is below 4 in 61
    of the 98 ocean cells and 4 or more in the other 37. The error estimate accepts those full cells, which suggests
    that the fast mode is barely excited away from the ends of the ocean. At
    10⁻⁹ rad/s |λ| h is about 100 and 78 of the 92 ocean nodes are slaved. At 10⁻¹² rad/s it is 10³ to 10⁴ and 83 of
    92 are.

    ```@raw html
    <div class="vx-fig">
    <img class="display-light-only" src="../../assets/veitchii/veitchii_rates.svg" alt="Local rates of the fast buoyancy pair and of the slow states in the magma ocean of the molten column at three frequencies, and the fast rate times the cell size of the adapted grid.">
    <img class="display-dark-only" src="../../assets/veitchii/veitchii_rates_dark.svg" alt="Local rates of the fast buoyancy pair and of the slow states in the magma ocean of the molten column at three frequencies, and the fast rate times the cell size of the adapted grid.">
    </div>
    ```

    **How to read the plot.** (a) Solid lines: the largest |Re λ| of the fast block A22 at each radius of the magma
    ocean, at three frequencies, degree 2. Dashed: the rates of the slow states to leading order, the eigenvalues of
    A11 − A12 A22⁻¹ A21. The dips are the zeros of the buoyancy frequency (below). (b) The fast rate times the size of
    each cell of the grid adapted at that frequency.

## Inviscid fluid

With `fluid_class = "inviscid"` the surface-connected fluid, and with `buried_class = "inviscid"` a fluid-like region
below a solid (a liquid core in the column, a basal magma ocean), is solved without shear stress (μ = 0). Y = 0 in
every spheroidal block and T = 0 in every toroidal block, so the tangential momentum rows are algebraic: they give V
and W from (U, Φ, X, Ψ) through inertia, drag and the Coriolis force, and a node keeps four states per spheroidal
degree and none per toroidal degree. Faces with other classes are free slip. The thin viscous shear layers of the fluid
class are absent, so the grid does not have to follow them. The tangential rows need inertia or drag
(`inertial_terms` or `sigma_R`).

The heating of an inviscid cell is the energy flux through its faces,
F = (σ/2) r² Σ Im[X Ū + Φ̄ Ψ / (4πG)] (Y = 0, so V does no work). The bulk channel is the trapezoidal rule on X / K
and the drag channel the rest. Nothing flows into a lossless core below the first node, while a lossy seed or solid core
takes the flux through the first node.

The cells use Ψ̃ = Ψ + 4πGρU. In (U, Φ, D, Ψ̃) the pair (Φ, Ψ̃) sees (U, D) only through 1/K and the buoyancy

Q = ρ′ + ρ²g/K = −ρN²/g,

and the two fast eigenvalues of the cell matrix are those of the drag-limited buoyancy (gravity) wave,
|λ| = k\_h |N| / (σ |σ + iσ\_R|)^(1/2) with k\_h = (n(n+1))^(1/2) / r, so the grid follows the actual stratification of
the fluid. ρ′ of a cell is the slope of the quadratic through the densities at its two nodes and its midpoint, which
makes each cell an exact change of variables, also across a kink of the profile. The equation of state is not used.
N² jumps at a profile knot, and with it the derivative of the solution, so the knots inside an inviscid piece stay
nodes of the adapted grid. The node profiles of the output are in the usual states (U, V, X, Y, Φ, Ψ).

## Slaving under a heating source

In a heated gas piece ([Gas-Phase](@ref)) the rows carry a source s, split into its slow and fast parts s\_s and
s\_f. The fast states then follow the slow ones with a particular part g:

```
z = H x + g
g' = (A22 − H A12) g + s_f − H s_s
x' = B x + f,    f = A12 g + s_s
```

H is the map of the unheated piece, so the heating does not change which nodes are slaved. g obeys the fast operator
of the boundary layer, but it is driven by the source along the whole range and is not a layer. Its leading term is
the quasi-static balance −(A22 − H A12)⁻¹ (s\_f − H s\_s). Veitchii takes the discrete form of g′ = (A22 − H A12) g + q
on the points of a slaved range, the limit that the slaving iteration g ← (A22 − H A12)⁻¹ (g′ − q) converges to, and
solves it with one sparse solve per range (`range_source`, `source_maps`), on rows scaled by powers of 2 as in
[L4](@ref "Veitchii L4: elimination"). A cell of the range (`HeatedCell`) integrates x′ = B x + f, and its end cell
carries the layer z̃ = z − H x − g. A zero of N² that is bridged inside a heated range is refused with an error: the
bridge interpolates B, not g.

!!! details "Evidence: the particular part in a weakly cooled atmosphere"
    **Scenario.** An isothermal test atmosphere (250 K) over a stiff interior, with a cooling rate of 10⁻³ of the
    degree-2 Lamb frequency σ\_L and heated at 10⁻⁹ and 10⁻¹³ rad/s.

    **Difficulty.** With weak cooling the buoyancy pair is fast at these frequencies (|λ| H about 200), so on cells
    of a quarter to an eighth of a scale height its layers are far thinner than a cell. Left full, the gas needs of
    order a thousand cells per scale height: at 20 the full rule was 1.9 % off in Re k\_J.

    **Resolution.** With the particular part, 4 cells per scale height put k\_J within 1.3e-5 (Re) and 6.0e-6 (Im)
    of the full rule on 1280 to 5120 cells per scale height at 10⁻⁹ rad/s, and within 1.5e-5 and 8.9e-6 at
    10⁻¹³ rad/s. On 8 cells per scale height the error at 10⁻⁹ rad/s is 2.9e-6 and 9.4e-7. Without f in the slow
    rows k\_J is 8e-3 off, and without the shift g in the embedding of the slaved nodes (`AffineEmbedding`)
    0.26.

The reduction needs a gap between fast and slow rates. It closes in two places, and each has a closed form.

Take the fast pair after the faster pairs have been removed. Its departure from the slow manifold obeys, to leading
order, one second-order equation

w″ − λ²(r) w = f(r) x(r),

with w the pair's amplitude and f x the forcing by the slow states (the reduction to this scalar form is an inference
for this matrix, not a derivation). Every solution is a **forced part**, which far from a zero is the slow manifold
w ≈ −f x / λ², plus **free parts**, solutions of the homogeneous equation whose amplitudes come from the conditions at
the edges of a cell. Which closed form the free parts take depends only on how λ² behaves across the cell. This is
standard asymptotic analysis of linear equations (WKB solutions, turning points, Langer's uniform approximation, see
for example [Bender and Orszag (1978)](../bibliography.md#Asymptotic-methods)):

| λ² across the cell | Free parts | Cell in Veitchii |
| :--- | :--- | :--- |
| about constant, not zero | exp(±∫λ dr) | the end cell |
| linear through a zero, λ² ≈ (r − r₀)/ℓ³ | Airy functions Ai, Bi of (r − r₀)/ℓ | none (a turning cell) |
| quadratic: a double zero, or two zeros closer than ℓ | parabolic cylinder functions | none, not met so far |
| continuous, its slope jumping (a knot) | none at leading order | one map per side |
| jumping (a class boundary or step) | free on both sides | a link and two end cells |

Far from the zero the Airy functions become the exponentials exp(∓∫λ dr): the end cell is the far field of a turning
cell, not a separate kind.

**Which amplitudes are free.** Where a stretch of slaved cells ends against a boundary, a link or full cells, that
outside imposes the full state: the modes decaying into the stretch carry unknown amplitudes, and the modes growing
into it are zero, as no layer arrives from the far end. This is a **free-layer junction** (J1), and the end cell
(below) is one. At a simple zero inside a stretch, each side has one free mode, and it grows away from the zero into the
stretch. Its amplitude would have to come from a junction far away, attenuated over the whole stretch, so it is
exponentially small. To that accuracy no layer is excited at an interior zero: it is a **zero-layer junction** (J0),
as a knot is. (This follows from the standard argument and was not derived for this matrix.)

### End cells

An end cell (`end_layer`, `decoupled_cell`) joins a full node to the first slaved node. The full node is written in decoupled coordinates
(z̃ = z − H x, x̂ = x − M z̃), and the ordered Schur form of the balanced fast block L = A22 − H A12 gives the K modes
that decay into the stretch. Their amplitudes are unknowns of the system, and the modes that would arrive from the far
end of the stretch are zero. The cell is accepted only where the layer decays by exp(−`end_decay`) = exp(−15)
across it. Otherwise its slaved node is released and the end moves inward by one node.

### Bridges at a zero of N²

Within w = κℓ of a zero (`kappa` = 10), the reduced matrix B is the cubic
Hermite interpolant between the slaving of two virtual cells just outside, and the map is linear. The nodes within
`band` · w (`band` = 3) are slaved with their run without a node test, and their cells take the map and B of each
point from the bridge or from a virtual cell of width w. A zero next to a knot is bridged from one side, by the
quadratic of one virtual cell. The bridge assumes that no layer is excited (justified above) and that B is regular
at the zero, and it neglects the heating of the inner layer: on grids of the molten column that resolve it, that
layer added at most 1.3e-6 of the total heating.

!!! details "Example: the turning points of a molten core"
    **Scenario.** In the outer core of the molten test column N² oscillates between about −10⁻⁷ and +10⁻⁷ s⁻² and passes
    through zero nine times. A tenth zero lies at 6054 km.

    **Difficulty.** Near a zero the buoyancy pair is slow: its slave map H0 = −A22⁻¹A21 is singular there, and a slaved
    cell across it fails. The zero sits wherever the profile puts it and moves as the profile evolves.

    **Resolution.** Each zero becomes a node of every grid. Within κℓ of it the pair is bridged (above), or the run
    is split there with full nodes ([L2](@ref "Veitchii L2: where a reduction is used")).

    ```@raw html
    <div class="vx-fig">
    <img class="display-light-only" src="../../assets/veitchii/veitchii_turning.svg" alt="Buoyancy frequency in the fluid of the molten column with its zeros, the rate of the buoyancy pair near one zero at three frequencies, and the inner width of every zero against frequency.">
    <img class="display-dark-only" src="../../assets/veitchii/veitchii_turning_dark.svg" alt="Buoyancy frequency in the fluid of the molten column with its zeros, the rate of the buoyancy pair near one zero at three frequencies, and the inner width of every zero against frequency.">
    </div>
    ```

    **How to read the plot.** (a) N² on a symmetric log axis (linear between ±10⁻⁸ s⁻²), with the density slope of each
    knot interval, as the cells use it. Dashed: the compressibility term −ρg²/K alone. Vertical lines: the ten zeros that
    `inviscid_zeros` finds. (b) The largest |λ| of the buoyancy pair against the distance from the zero at 1394 km (the one
    farthest from a knot), at three frequencies, and the vertical lines mark the inner width ℓ of each. (c) ℓ of all ten zeros
    against frequency (`zero_width`).

    **What the plot shows.**

    - The pair's rate falls to zero at the zero as |r − r₀|^(1/2) (panel b): λ² passes through zero linearly, as N² does.
    - Near the zero the pair is no longer fast. The width of that region, ℓ = |dλ²/dr|^(−1/3), grows as σ^(1/3) (panel
      c): 271 m at 10⁻¹² rad/s for the zero of panel (b), 27 km at 10⁻⁶ rad/s and 13 m at 10⁻¹⁶ rad/s.

## Devices at this level

| Device | Level | Cause | Code | Decided by |
| :--- | :--- | :--- | :--- | :--- |
| A fast pair full, slaved (Riccati map) or algebraic (the inviscid form) | L1 | fast scales | `slaved_gap_rows`, `fluid_class` | the tests of L2 |
| One map per node of a slaved range | L1 | cancellation | `stretch_maps` | change of B at most `stop` |
| End layer of a slaved run | L1 | breakdown | `end_layer` | decay across the cell at least `end_decay` = 15 |
| Bridge at a zero of N² | L1 | breakdown | `turning.jl` | `kappa` inner widths; nodes within `band` half widths slaved |
| Particular part of a heated slaved range | L1 | fast scales | `HeatedCell`, `range_source` | a heating source in a slaved gas range |
| Equilibrium tide of the static modes | L1 | fast scales | `static.jl` | σ = 0 |
| Inertial liquid core, static core where the Bessel argument is out of range | L1, L5 | magnitude | `face_core_rows` | `AmosException` only |

## Functions

The functions of this level (slave maps, end cells, bridges and the particular part under heating), from `slaved.jl`, `invslaved.jl`, `turning.jl`, `gasheat.jl` in `src/veitchii/`.

```@autodocs
Modules = [Obliqua.Veitchii]
Pages = ["veitchii/slaved.jl", "veitchii/invslaved.jl", "veitchii/turning.jl", "veitchii/gasheat.jl"]
```
