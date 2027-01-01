```@meta
CollapsedDocStrings = true
```

### Reference (9)

# Atmospheric tides - the gas piece of Veitchii

A planet with an atmosphere responds to a tide in two ways. The gravitational tide moves the solid planet and the air
above it, and the air adds a little to the external potential. The Sun also heats the air on the day side, and this
periodic heating drives the thermal tide, which moves the air and the ground and changes the external potential as
well. The [Whole column - Veitchii](@ref) model can add an atmosphere as one more piece on top of its column, the gas
piece, and solve both responses from the centre of the planet to the top of the atmosphere in one system.

The gas piece is available through the Julia interface of the `Veitchii` module (`gas_profile`, `with_gas`,
`face_solve`); it is not yet read from the configuration file. The tutorial
[Atmospheric tides of an Earth-size planet](@ref) runs a full case.

---

### The background atmosphere

The atmosphere is given as a list of levels from the ground up: pressure ``p`` [Pa] and temperature ``T`` [K], with
the specific gas constant ``R_s`` [J kg⁻¹ K⁻¹] and the adiabatic index ``\Gamma_1`` (one value or one per level).
`gas_profile` uses the level coordinate ``x = \ln(p_s/p)``, which is 0 at the ground and grows by one for every
pressure scale height. Between the levels ``T``, ``R_s`` and ``\Gamma_1`` are monotone cubic interpolants of ``x``
(Fritsch-Butland slopes, with the end rule of SciPy's `PchipInterpolator`), so they do not overshoot between the levels
of a sharp profile.

The radius of every level follows from hydrostatic balance,

```math
\frac{dr}{dx} = H = \frac{R_s T}{a}, \qquad \frac{dm}{dx} = \frac{4\pi r^2 p}{a}, \qquad
a(r) = \frac{G\,(M + m(r))}{r^2} - c\,r ,
```

where ``M`` is the mass below the ground, ``m(r)`` the mass of the air below ``r`` and ``c`` [s⁻²] an optional mean
centrifugal term (`cent`, as in the net acceleration of the AGNI atmosphere model). The air's own mass is kept in the
gravity, so the background agrees with Poisson's equation, which the perturbation solves.

The buoyancy of the air depends on the temperature gradient ``\nabla = d\ln T/d\ln p`` that enters the gas law
(below). By default it is the gradient of the profile itself, so that a gas with one ``R_s`` whose temperature relaxes
towards the background has no buoyancy left from the law. A different ``\nabla`` can be given per level (`nabla`).

### Equations of the perturbation

The air is an inviscid, compressible, self-gravitating fluid. The forcing has the time dependence ``e^{i\sigma t}``.
Radiation relaxes the temperature of a moving air parcel towards its background value at the cooling rate
``\sigma_C`` [s⁻¹] (Newtonian cooling). With this the pressure change and the divergence of the displacement are linked
by an effective bulk modulus,

```math
K_\text{eff} = \Gamma_1 p_0 \, \frac{i\sigma + \sigma_C}{i\sigma + D\,\sigma_C},
```

with ``D = \Gamma_1 (1 - \nabla)`` when the temperature relaxes at fixed pressure (`law = :fixed_p`, the default), and
``D = \Gamma_1`` with an extra term in the radial displacement ``U`` when the Eulerian temperature relaxes
(`law = :eulerian`). Without cooling (``\sigma_C = 0``) ``K_\text{eff} = \Gamma_1 p_0`` and the motion is adiabatic;
for ``\sigma \ll \sigma_C`` it tends to ``p_0/(1 - \nabla)``, the isothermal limit of an isothermal profile.

Rayleigh drag acts on the tangential motion at the rate ``\sigma_R`` and, optionally, on the radial motion at the rate
``\sigma_{Rr}`` [s⁻¹]. The gravitational potential of the displaced air solves Poisson's equation in the whole column,
so the Love number includes the air's own contribution.

The buoyancy of the air, ``Q_b``, is written in a form without cancellation (`gas_buoyancy`):

```math
Q_b = \frac{\rho}{H} \,
      \frac{i\sigma\,(\nabla_{RT} - \nabla_\text{ad}) + \sigma_C\,(\nabla_{RT} - \nabla)}{i\sigma + \sigma_C},
\qquad \nabla_\text{ad} = 1 - 1/\Gamma_1 ,
```

where ``\nabla_{RT} = d\ln(R_s T)/d\ln p`` is the gradient of the profile. At low frequency the two large terms of the
direct form nearly cancel, and this form keeps ``Q_b`` accurate there.

### Thermal forcing

A heating rate per unit mass ``J(x)`` [W kg⁻¹] (the complex amplitude of the ``e^{i\sigma t}`` forcing) adds the term
``S_J J / K_\text{eff}`` to the divergence, with ``S_J = (\Gamma_1 - 1)\rho/(i\sigma + D\sigma_C)``. A heat flux
``Q_s`` [W m⁻²] absorbed at the ground lifts the air by

```math
[U] = \frac{(\Gamma_1 - 1)\, Q_s}{\Gamma_1 p_0 \,(i\sigma + \sigma_C)}
```

across the ground, while the potential and the pressure stay continuous. Give the heating to `face_solve` with the
keyword `heating = (J = J, Q_s = Q_s)` for one degree, or a `Dict` from degree to such pairs. With `forced = Int[]`
there is no tidal potential and the Love number of the solution is the thermal Love number ``k_J``: the external
potential at the ground radius per unit heating. The tide and the heating can be given together; the responses add up.
For a rotating chain, `Obliqua.thermal_line` builds the heating of one line of the solar forcing over the degrees of
the chain.

### Boundary conditions

- **Ground.** The gas piece starts at the top of the interior column, and meets it as an inviscid fluid does: the
  radial displacement ``U``, the radial stress ``X``, the potential ``\Phi`` and its gradient ``\Psi`` are
  continuous, apart from the lift of ``U`` by ``Q_s``.
- **Top.** The column stops at `x_top` scale heights (default 15). There the local atmosphere is treated as uniform
  above the top, and the solution may contain no free wave that comes down from above (a radiation condition). The
  gas above the top is still forced by the tide and can send energy down, so the energy flux through the top can be
  negative. With a heating that decays above the top as ``e^{-b_J x}`` the particular solution of that heating is
  subtracted first. The potential at the top is that of a column with no mass above it. In a rotating chain the
  Coriolis force couples the degrees at the top too, and the condition is taken for the whole chain block.
- **Reference radius.** Love numbers and the tidal work are given at the ground radius ``R``.

### Rotation

With a rotating chain (`rotating_chain`, see [Rotation](veitchii.md#Rotation)) the gas takes the Coriolis force like
the other inviscid pieces, either in the traditional approximation (`full = false`) or in full.

### Numerical method

- **Nodes.** The gas nodes are the levels of the profile below `x_top`, plus `x_top`. Each gap between two levels is
  cut evenly into cells no wider than `1/per_H` in ``x`` (default `per_H = 20`). A profile with many levels therefore
  gives many nodes.
- **Cells.** The gas cells are Hermite-Simpson cells, fourth order in the cell width. Their variables per degree are
  the radial displacement ``U``, the potential ``\Phi``, a dynamic pressure ``D = \rho a U - \rho\Phi - X`` in place
  of the radial stress ``X``, and ``\tilde\Psi = \Psi + 4\pi G\rho U`` in place of the potential gradient ``\Psi``.
  Both stay finite where ``U`` is large: under heating at ``\sigma \ll \sigma_C`` the air moves in a steady
  circulation whose displacement grows as ``1/\sigma``. With ``\Psi`` stored, the rows carried the rounding of the
  large ``4\pi G\rho U``: ``\mathrm{Im}\,k_J`` was 9 % off at ``10^{-11}`` rad s⁻¹ and wrong below about
  ``3\times10^{-12}`` rad s⁻¹, even when those rows were solved in 256-bit arithmetic.
- **Row scaling.** In a column with a gas piece every row of the block elimination is scaled by a power of 2 before
  the sweep (`equilibrate_rows`). The rows of the gas hold entries of order ``1/(\sigma\sigma_R)`` next to entries of
  order one, and partial pivoting on the unscaled rows put ``\mathrm{Im}\,k_J`` up to ``2\times10^{-7}`` of
  ``|k|`` off a 256-bit solve at ``10^{-13}`` rad s⁻¹. With the scaling the two agree within ``4\times10^{-14}`` from
  ``10^{-9}`` to ``10^{-14}`` rad s⁻¹.
- **Slaved cells.** Without strong cooling the buoyancy pair (``U``, ``D``) of the air becomes fast at low frequency:
  its layers, of width ``1/|\lambda|``, are far thinner than a scale height (``|\lambda| H`` = 157 without cooling
  at ``10^{-8}`` rad s⁻¹ and drag ``0.05\sigma_L``, about 200 with a cooling of ``10^{-3}\sigma_L``). The slaved rule
  (`cell_rule = :slaved`, the default) then eliminates the pair inside the gas as it does in an inviscid fluid, and
  keeps the boundary layers at the ground and the top in end cells, with the layer to first order in the ratio of its
  width to the length over which the coefficients change. Under heating the fast states follow the slow ones as
  ``z = H x + g``, with the map ``H`` of the unheated gas and a particular part ``g`` from one band solve per slaved
  range (`HeatedCell`). The heating work of an end cell integrates the layer in closed form, as the layer's divergence
  integrates to its jump in ``U``. With a cooling of ``0.1\sigma_L`` no gas node is slaved in the tests.

### Outputs

- `face_solve(c, n)`: the Love number `k` of the tide at the ground radius, and with `heating` and `forced = Int[]`
  the thermal Love number in `ks`.
- `gas_surface(c, sol)`: the pressure change at the ground `dp` [Pa] per unit forcing, its ratio to the ground density
  (1 in the static limit of a thin atmosphere under the tide), the potential Love number at the ground `k_g`, and the
  energy leaving through the top `F_top` [W].
- `face_solve_column(c; n)`: the heating of every cell (shear, bulk, Darcy, drag; in the gas, the drag and the
  radiative damping in the bulk channel) and the tidal work.
- `gas_heating_work(c, sol)`, `gas_budget(c, col)`: the work of the heating on the motion, and the energy budget
  tidal work + heating work = dissipation + `F_top`, with its closure.

### Accuracy

The checks are in `test/test_veitchii_gas.jl`. Measured on an isothermal Earth-like atmosphere (250 K, ``R_s = 287``
J kg⁻¹ K⁻¹, ``\Gamma_1 = 1.4``), a steam-like one (1500 K, 260 bar) and a smooth non-isothermal one, over a stiff
interior; ``\sigma_L`` is the Lamb frequency of degree 2 at the ground.

| Check | Measured |
| :--- | :--- |
| ground pressure and ``k_g`` against a separate Python solver (shooting from the top, rtol ``10^{-11}``), ``\sigma = 0.5`` and ``1.5\,\sigma_L`` | ``3.2\times10^{-9}`` and ``9\times10^{-8}`` |
| thermal forcing (heating and ground flux) against the same solver | at most ``8\times10^{-8}`` at 20 nodes per ``H`` |
| the potential of the thermal tide against Poisson's equation with the column's own motion | within ``10^{-6}`` (the check's own quadrature error is ``2.6\times10^{-7}``) |
| rotating chain (traditional approximation, degrees 2 to 10) against a Python solver with a top per Hough mode | ``5\times10^{-9}`` |
| static limit ``k/k_g - 1 = (2n+1) H/R`` | coefficient 1.010 (Earth-like) and 1.113 (steam-like, ten times ``H/R``) |
| order of the gas cells | 16.1 for halved cells (fourth order) |
| energy budget (tidal work + heating work = dissipation + ``F_top``) | at most ``1.3\times10^{-12}`` |
| slaved gas against the full rule on 1280 cells per ``H``, no cooling, drag ``0.05\sigma_L``, ``10^{-8}`` rad s⁻¹, 4 cells per ``H`` | ``1.6\times10^{-5}`` in ``\mathrm{Im}\,k``, ``1.3\times10^{-6}`` in ``\mathrm{Re}\,k`` |
| heated slaved gas against the full rule on 1280 or 5120 cells per ``H``, cooling ``10^{-3}\sigma_L``, 4 cells per ``H`` | ``k_J`` within ``1.3\times10^{-5}`` (Re) and ``6\times10^{-6}`` (Im) at ``10^{-9}`` rad s⁻¹, ``1.5\times10^{-5}`` and ``8.9\times10^{-6}`` at ``10^{-13}`` |
| ``\mathrm{Im}\,k_J`` at ``10^{-13}`` rad s⁻¹ against the law ``\mathrm{Im}\,k_J \propto \sigma`` from ``10^{-9}`` rad s⁻¹ | ``1.2\times10^{-3}`` (cooling ``0.1\sigma_L``) and ``2\times10^{-5}`` (``10^{-3}\sigma_L``) |

### Limits

- The gas piece is not yet part of the configuration file or of `run_tides`; it is used through the Julia interface.
- The grid of the gas is not adapted: its cells are set by the profile levels and `per_H`.
- Zeros of ``N^2`` inside the gas are not bridged, as they are in an inviscid fluid (turning.jl). A heated gas next to
  such a bridge is refused.
- A slaved stretch needs end cells wide enough for the layer to decay by ``e^{-15}``: ``|\lambda| h \ge 15`` for a
  cell of width ``h``. On finer cells no gas node is slaved, and the full rule is accurate only once the cells resolve
  the layer (``|\lambda| h`` well below one). With ``|\lambda| H = 200``, 4 to 12 cells per ``H`` slave the gas and
  320 or more resolve it; between these, for example at 16 or 20 cells per ``H``, neither rule is accurate (the full
  rule at 20 cells per ``H`` was 1.9 % off in ``\mathrm{Re}\,k_J``). Where ``|\lambda|`` changes along the gas,
  part of it can be left full: in a US Standard Atmosphere with a cooling of ``10^{-7}`` s⁻¹ and drag of
  ``5\times10^{-7}`` s⁻¹, 12 cells per ``H`` leave the gas below 1.5 scale heights full, and the thermal response at
  ``10^{-9}`` rad s⁻¹ is ``3\times10^{-2}`` off, against ``2.4\times10^{-5}`` on 8 cells per ``H`` (all slaved) and
  ``1.3\times10^{-5}`` on 160 (all full). Check the grid with two values of `per_H`.
- In a heated slaved gas, ``\mathrm{Im}\,k_J`` at ``10^{-13}`` rad s⁻¹ approaches the full rule only to about
  ``3\times10^{-6}`` as the cells shrink; the cause of this floor has not been established. The heating work of the
  ground end cell is ``4.7\times10^{-5}`` low of the total, of the order of ``1/(|\lambda|H)`` of the layer's own work,
  from the coefficients frozen over the layer, and the drag of the end cells is ``2.7\times10^{-3}`` high.
- Every level of the profile is a node, so a densely sampled profile makes the gas expensive; give levels about a
  quarter of a scale height apart.

### Function Documentation

```@docs
Obliqua.Veitchii.gas_profile
Obliqua.Veitchii.gas_background
Obliqua.Veitchii.gas_law
Obliqua.Veitchii.gas_buoyancy
Obliqua.Veitchii.with_gas
Obliqua.Veitchii.gas_surface
Obliqua.Veitchii.gas_heating_work
Obliqua.Veitchii.gas_budget
Obliqua.Veitchii.gas_heating
Obliqua.thermal_line
```
