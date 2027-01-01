```@meta
CollapsedDocStrings = true
```

### Reference (6)

# Gas-Phase

A planet with an atmosphere responds to a tide in two ways. The gravitational tide moves the solid planet and the air
above it, and the air adds a little to the external potential. The star also heats the air on the day side, and this
periodic heating drives the thermal tide, which moves the air and the ground and changes the external potential as
well ([Chapman and Lindzen (1970)](bibliography.md#Atmospheric-tides)). The
[Whole column - Veitchii](@ref) model adds the atmosphere as one more piece on top of its column, the **gas piece**,
and solves both responses from the centre of the planet to the top of the atmosphere in one system.

This page states the physics of the gas piece and how to use it. How Veitchii discretises and solves it is part of
its level pages: the states and the top in [L0](@ref "Veitchii L0: formulation"), the slaving under heating in
[L1](@ref "Veitchii L1: reduction"), the grid and the heating of the cells in
[L3](@ref "Veitchii L3: discretisation and error control"), the row scaling in [L4](@ref "Veitchii L4: elimination"),
and the accuracy and limits in [L5](@ref "Veitchii L5: guards"). The tutorial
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
so the Love number includes the air's own contribution. Apart from ``K_\text{eff}`` and the radial drag, these are the
equations of the inviscid fluid of Veitchii (see [Inviscid fluid](@ref)).

The buoyancy of the air, ``Q_b``, is written in a form without cancellation (`gas_buoyancy`):

```math
Q_b = \frac{\rho}{H} \,
      \frac{i\sigma\,(\nabla_{RT} - \nabla_\text{ad}) + \sigma_C\,(\nabla_{RT} - \nabla)}{i\sigma + \sigma_C},
\qquad \nabla_\text{ad} = 1 - 1/\Gamma_1 ,
```

where ``\nabla_{RT} = d\ln(R_s T)/d\ln p`` is the gradient of the profile. It takes the place of the buoyancy
``Q = \rho' + \rho^2 g/K`` of the inviscid fluid. At low frequency the two large terms of that direct form nearly
cancel, and this form keeps ``Q_b`` accurate there.

### Thermal forcing

A heating rate per unit mass ``J(x)`` [W kg⁻¹] (the complex amplitude of the ``e^{i\sigma t}`` forcing) adds the term
``S_J J / K_\text{eff}`` to the divergence, with ``S_J = (\Gamma_1 - 1)\rho/(i\sigma + D\sigma_C)``. A heat flux
``Q_s`` [W m⁻²] absorbed at the ground lifts the air by

```math
[U] = \frac{(\Gamma_1 - 1)\, Q_s}{\Gamma_1 p_0 \,(i\sigma + \sigma_C)}
```

across the ground, while the potential and the pressure stay continuous. With `forced = Int[]` there is no tidal
potential and the Love number of the solution is the thermal Love number ``k_J``: the external potential at the ground
radius [m² s⁻²] for this heating. The tide and the heating can be given together; the responses add up. For a
rotating chain, `Obliqua.thermal_line` builds the heating of one line of the stellar forcing over the degrees of the
chain.

### Boundary conditions

- **Ground.** The gas piece starts at the top of the interior column, and meets it as an inviscid fluid does: the
  radial displacement ``U``, the radial stress ``X``, the potential ``\Phi`` and its gradient ``\Psi`` are
  continuous, apart from the lift of ``U`` by ``Q_s``.
- **Top.** The column stops at `x_top` scale heights (default 15). There the local atmosphere is treated as uniform
  above the top, and the solution may contain no free wave that comes down from above (a radiation condition). The
  gas above the top is still forced by the tide and can send energy down, so the energy flux through the top can be
  negative. With a heating that decays above the top as ``e^{-b_J x}`` the particular solution of that heating is
  subtracted first. The potential at the top is that of a column with no mass above it.
- **Reference radius.** Love numbers and the tidal work are given at the ground radius ``R``.

### Rotation of the gas

With a rotating chain (`rotating_chain`, see [Rotation](@ref)) the gas takes the Coriolis force like the inviscid
pieces below it, either in the traditional approximation (`full = false`) or in full. The Coriolis force couples the
degrees at the top as well, and the top condition is taken for the whole chain block.

### Energy budget

The tidal work and the work of the heating on the motion go into dissipation (drag, and radiative damping in the bulk
channel) and into the energy flux ``F_\text{top}`` [W] through the top:

```math
P_\text{tide} + W_\text{heat} = P_\text{total} + F_\text{top}.
```

The Coriolis force does no work, so the budget holds with or without rotation. `gas_budget` returns its closure,
``(P_\text{total} + F_\text{top}) / (P_\text{tide} + W_\text{heat}) - 1``.

---

### Use

In `run_tides` the gas piece is switched on in the table `[orbit.obliqua.veitchii.gas]` (see
[Gas Piece Parameters](configuration-file.md#Gas-Piece-Parameters)), and the profiles are given as the keyword
`atmosphere`:

```julia
atm = Dict("p" => p, "T" => T, "Rs" => 287.05, "gamma" => 1.4)   # levels from the ground up [Pa], [K]
power_prf, power_blk, nmk, σ, k = Obliqua.run_tides(omega, axial, ecc, sma, M, rho, rho_liq, radius, visc, bulk_visc,
                                                    shear, bulk, bulkd, bulk_liq, phi, perm, cfg; atmosphere = atm)
```

The Love numbers `k` then include the air. The grid of the interior is adapted without the gas, and the heating
profile `power_prf` is the interior's: with `enforce_ec` it is the interior's share of the tidal work, as the rest goes
into the air and out of its top. The zero frequency (the permanent tide) stays the interior's. The gas needs
`solid.inertial_terms = true`: without inertia the air is a static load, and the Lamb wave below is lost.

With `thermal = true` and the heating `atm["heating"]` [W kg⁻¹] (for the star overhead, at the semi-major axis),
`run_tides` also solves the thermal tide of every mode (n, m, s) of the orbit, from the line (m, s) of the heating on
the same grid, and returns a sixth value, the thermal Love number

```math
k_J = \frac{\Phi_J}{U},
```

the potential of the thermal tide at the ground over the tidal potential of the same mode. The torque on the spin and
the orbital power of a mode are those of ``k + k_J`` in the formulas of the Love number; ``\mathrm{Im}\,k_J`` can
have either sign, and a positive value spins the planet up. The heating profile stays that of ``k`` alone. The
heating at another zenith angle is taken to scale with its cosine ``\mu_0``, with a fixed vertical profile: the
separable law of [Auclair-Desrotour et al. (2026)](bibliography.md#Atmospheric-tides). It gives the column total of a
column that absorbs all the light; it is not the thin limit, where the heating per unit mass does not change with
``\mu_0``, and whether it holds for a given atmosphere is still open.

Through the Julia interface of the `Veitchii` module the gas piece is added by hand, and the thermal tide solved:

```julia
const V = Obliqua.Veitchii

gp = V.gas_profile(p, T; Rs = 287.05, Γ1 = 1.4, R = R, GM = GM)     # levels from the ground up [Pa], [K]
c = V.with_gas(fs, gp; σ_C = 1e-5, σ_R = 5e-6, x_top = 15.0, per_H = 20)   # fs: the interior column at σ

col = V.face_solve_column(c; n = 2)                          # the gravitational tide, its heating and tidal work
sol = V.face_solve(c, 2; forced = Int[], heating = (J = J,))  # the thermal tide of the heating J(x) alone
V.gas_surface(c, sol).dp                                      # pressure change at the ground [Pa]
V.gas_budget(c, col).closure                                  # the energy budget
```

`fs` is the face-node column of the interior at the frequency σ (`face_spec`). The heating is given to `face_solve`
as `heating = (J = J, Q_s = Q_s)` for one degree, or as a `Dict` from degree to such pairs. The gas cells are cut
from the levels of the profile, at most `1/per_H` scale heights wide (see
[L3](@ref "Veitchii L3: discretisation and error control")): give levels about a quarter of a scale height apart, and
check every new atmosphere on two values of `per_H` (see [Limits](veitchii/guards.md#Limits)).

### Outputs

- `face_solve(c, n)`: the Love number `k` of the tide at the ground radius, and with `heating` and `forced = Int[]`
  the thermal Love number in `ks`.
- `gas_surface(c, sol)`: the pressure change at the ground `dp` [Pa] per unit forcing, its ratio to the ground density
  (1 in the static limit of a thin atmosphere under the tide), the potential Love number at the ground `k_g`, and the
  energy leaving through the top `F_top` [W].
- `face_solve_column(c; n)`: the heating of every cell (shear, bulk, Darcy, drag; in the gas, the drag and the
  radiative damping in the bulk channel) and the tidal work.
- `gas_heating_work(c, sol)`, `gas_budget(c, col)`: the work of the heating on the motion, and the energy budget.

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
