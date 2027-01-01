# Atmospheric tides of an Earth-size planet

This test case puts an atmosphere on a simple planet and computes its two tides with the gas piece of the
[Whole column - Veitchii](@ref) model (see [Gas-Phase](@ref)). The gravitational tide pulls on the planet and its air,
and the air adds a little to the Love number ``k`` of the planet. The thermal tide is driven by the periodic heating of
the air by the star: it changes the pressure at the ground and the external gravity field, even without any tidal
pull ([Chapman and Lindzen (1970)](../reference/bibliography.md#Atmospheric-tides)). We sweep the forcing frequency
from ``10^{-8}`` to ``5\times10^{-4}`` rad s⁻¹, look at one frequency with the Coriolis force of the spin, and check the
grid.

---

### Prerequisite

- Ensure that you have the `Obliqua` package installed.
- Attempt the whole-planet test case first.
- For the figures: Python with `numpy`, `matplotlib` and `proteus_mpl`.

---

### The planet

The interior is a homogeneous elastic sphere with the radius and the mean density of the Earth:

| REGION | RADIUS [km] | DENSITY [kg m⁻³] | SHEAR MODULUS [GPa] | BULK MODULUS [GPa] |
| :--- | :--- | :--- | :--- | :--- |
| elastic sphere | 0 to 6371 | 5514 | 70 | 200 |

These values are illustrative, not a model of the Earth's interior. They keep the interior simple, so that every
feature of the spectrum comes from the air. The column is built with `face_spec` on nodes 75 km apart, and starts on a
solid core of a tenth of the radius with the same properties.

---

### The atmosphere

The temperature follows the layers of the US Standard Atmosphere 1976
([COESA (1976)](../reference/bibliography.md#Atmospheric-tides)), their heights used as geometric heights, continued
at 186.87 K above 84.852 km. The script turns it into levels a quarter of a scale height apart, from the ground up, and
`gas_profile` builds the hydrostatic background from them with the gravity of the planet and the air's own mass.

| QUANTITY | VALUE |
| :--- | :--- |
| pressure at the ground | 101325 Pa |
| specific gas constant ``R_s`` | 287.05 J kg⁻¹ K⁻¹ (dry air) |
| adiabatic index ``\Gamma_1`` | 1.4 |
| cooling rate ``\sigma_C`` | ``10^{-5}`` s⁻¹ (a time scale of about a day) |
| drag rate ``\sigma_R``, tangential and radial | ``5\times10^{-6}`` s⁻¹ (about two days) |
| top of the column, `x_top` | 15 scale heights, about 100 km |
| cells per scale height, `per_H` | 20 |

The heating per unit mass is

```math
J(x) = 2\times10^{-2}\, e^{-((x - 6)/2)^2} + 2\times10^{-3}\, e^{-x/2} \quad \text{W kg}^{-1},
```

with ``x = \ln(p_s/p)`` the height in scale heights: a layer near 40 km, like the heating by ozone, and a tail near the
ground, like the heating by water vapour. The rates and the heating are illustrative as well: they show how the model
behaves, and they are not fitted to the Earth.

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="panels/atm_tides_profile.svg" alt="Temperature and heating amplitude of the atmosphere against height above the ground.">
<img class="display-dark-only" src="panels/atm_tides_profile_dark.svg" alt="Temperature and heating amplitude of the atmosphere against height above the ground.">
</div>
```

**How to read the plot.** Left: the temperature of the levels against height. Right: the amplitude of the heating per
unit mass.

---

### Running the test case

The gas piece is not yet part of the configuration file or of `run_tides`, so this test case has no configuration
file: the script `examples/atm_tides.jl` builds the column through the Julia interface of the `Veitchii` module. Its
main steps are:

```julia
using Obliqua
const V = Obliqua.Veitchii

# interior(σ): the face-node column of the elastic sphere at the frequency σ (face_spec)
gp = V.gas_profile(p_levels, T_levels; Rs = 287.05, Γ1 = 1.4, R = R, GM = GM)
column(σ; per_H = 20) = V.with_gas(interior(σ), gp; σ_C = 1e-5, σ_R = 5e-6, σ_Rr = 5e-6, x_top = 15.0,
                                   per_H = per_H)

c = column(σ)
col = V.face_solve_column(c; n = 2)          # the gravitational tide, with its heating and tidal work
sol = V.face_solve(c, 2; forced = Int[], heating = (J = J,))   # the thermal tide alone
V.gas_surface(c, sol).dp                     # the pressure change at the ground [Pa]
V.gas_budget(c, col).closure                 # tidal work = dissipation + energy through the top
```

With `forced = Int[]` there is no tidal potential: the solution is the response to the heating `J` alone, and its
Love number `sol.k` is the external potential of the thermal tide at ``R`` [m² s⁻²] for this heating. Run the script
from the root of the package, with the results folder as argument, and then the plot script:

```bash
julia --project examples/atm_tides.jl out/atm_tides
python examples/atm_tides_plot.py out/atm_tides
```

---

### Expected output

The Julia script takes about one minute on one thread. It prints one line per frequency of the sweep, then the
rotating case and the grid checks (the sweep is shortened here):

```bash
σ = 1.000e-08 rad/s: k = 0.5210873 -1.001e-09 im, Φ_J = -7.8255e-04 -1.8415e-07 im m²/s², closure -1.1e-10
σ = 1.198e-08 rad/s: k = 0.5210873 -1.199e-09 im, Φ_J = -7.8255e-04 -2.2054e-07 im m²/s², closure -1.1e-10
...
σ = 5.000e-04 rad/s: k = 0.5642390 -2.304e-08 im, Φ_J = +1.4128e-07 -4.8379e-06 im m²/s², closure -2.0e-10
σ = 1.4544e-04 rad/s, no rotation: k = 0.524350 -9.495e-06 im, Φ_J = +1.375e-04 -5.858e-04 im, δp = 9.24 Pa
σ = 1.4544e-04 rad/s, rotation:    k = 0.524098 -7.409e-05 im, Φ_J = +9.883e-07 +1.991e-03 im, δp = 30.92 Pa, closure -4.4e-16
grid check σ = 1.0e-07: |Φ_J(20) - Φ_J(40)| / |Φ_J(40)| = 1.9e-06
grid check σ = 1.0e-05: |Φ_J(20) - Φ_J(40)| / |Φ_J(40)| = 1.2e-06
grid check σ = 1.4e-04: |Φ_J(20) - Φ_J(40)| / |Φ_J(40)| = 2.9e-08
weak cooling,   4 cells per H:   61 gas nodes,   59 slaved, Φ_J 1.1e-04 off
weak cooling,   8 cells per H:  121 gas nodes,  119 slaved, Φ_J 2.4e-05 off
...
weak cooling, 320 cells per H: 4801 gas nodes,    0 slaved, Φ_J 7.8e-07 off
```

Each sweep line gives the Love number ``k`` of the gravitational tide, the external potential ``\Phi_J`` of the
thermal tide, and the closure of the energy budget of the gravitational tide. The script writes `profile.csv`,
`sweep.csv`, `rotation.csv` and `grid_weak.csv`, and the plot script the figures of this page into
`docs/src/tutorials/panels/`.

---

### The gravitational tide

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="panels/atm_tides_gravitational.svg" alt="What the air adds to Re k, and minus Im k of the planet with its air, against forcing frequency from 1e-8 to 5e-4 rad/s.">
<img class="display-dark-only" src="panels/atm_tides_gravitational_dark.svg" alt="What the air adds to Re k, and minus Im k of the planet with its air, against forcing frequency from 1e-8 to 5e-4 rad/s.">
</div>
```

**How to read the plot.** Top: what the air adds to ``\mathrm{Re}\,k``, the column with its air less the elastic
sphere alone, in units of ``10^{-3}``. Bottom: the dissipation, ``-\mathrm{Im}\,k``. The interior is elastic, so all
of it is in the air, by drag and by radiative damping.

**What the plot shows.**

- Without the air, the elastic sphere has ``k = 0.52104`` at low frequency. This is close to the value
  ``1.5/(1 + 19\mu/2\rho g R) = 0.512`` of an incompressible sphere; the finite bulk modulus raises it a little.
- At low frequency the air adds ``4.8\times10^{-5}`` to ``k``: it follows the tidal bulge, and the pressure at the
  ground rises under the bulge by ``\delta p = 0.72`` Pa per unit tidal potential. A surface load of this size raises
  the external potential by ``4\pi G R\,\delta p/((2n+1) g) = 7.8\times10^{-5}`` on a rigid planet, and by
  ``5.1\times10^{-5}`` once the incompressible sphere yields under it (a factor ``1 + k'`` with the load Love number
  ``k' = -1/(1 + 19\mu/2\rho g R) = -0.34``). The column is within 8 % of this estimate.
- At low frequency ``-\mathrm{Im}\,k`` grows in proportion to ``\sigma``: ``-\mathrm{Im}\,k = 0.100\,\sigma`` with
  ``\sigma`` in rad s⁻¹.
- Near ``1.18\times10^{-4}`` rad s⁻¹ ``-\mathrm{Im}\,k`` peaks at ``5.5\times10^{-4}``. Here the forcing meets a Lamb
  wave, a sound wave guided along the ground, that fits the degree-2 pattern. A Lamb wave travels at about the speed
  of sound, and ``\sqrt{n(n+1)}\,c/R = 1.2\times10^{-4}`` rad s⁻¹ for ``c = 310`` m s⁻¹ (our estimate). Above the
  peak the air can no longer follow the forcing, and its share falls off.

---

### The thermal tide

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="panels/atm_tides_thermal.svg" alt="Pressure change at the ground and external potential of the thermal tide against forcing frequency, with the rotating case at the solar semidiurnal frequency.">
<img class="display-dark-only" src="panels/atm_tides_thermal_dark.svg" alt="Pressure change at the ground and external potential of the thermal tide against forcing frequency, with the rotating case at the solar semidiurnal frequency.">
</div>
```

**How to read the plot.** Top: the size of the pressure change at the ground under the heating ``J``. The purple point
is the rotating case below. Bottom: the real and imaginary parts of the external potential ``\Phi_J`` of the thermal
tide at ``R``, in units of ``10^{-4}`` m² s⁻².

**What the plot shows.**

- At low frequency the heating lowers the pressure at the ground by 12.3 Pa where it heats (``\delta p`` is negative,
  in phase with ``J``). In our reading, the heated air expands and flows away aloft, as in a thermal low.
- The external potential of the thermal tide is then ``-7.8\times10^{-4}`` m² s⁻², and its imaginary part grows in
  proportion to ``\sigma``: ``\mathrm{Im}\,\Phi_J = -18.4\,\sigma`` m² s⁻² with ``\sigma`` in rad s⁻¹.
- The imaginary part changes sign near ``8\times10^{-6}`` rad s⁻¹, close to ``\sigma_C``, the frequency at which the
  time derivative of the temperature and its radiative relaxation have equal size.
- Near the Lamb wave the response is largest: 107 Pa at the ground at ``1.18\times10^{-4}`` rad s⁻¹.

The Earth's spin ``\Omega = 7.2921\times10^{-5}`` rad s⁻¹ and its orbital motion ``n = 1.991\times10^{-7}`` rad s⁻¹
give the solar semidiurnal tide the frequency ``\sigma = 2(\Omega - n) = 1.4544\times10^{-4}`` rad s⁻¹. With the
Coriolis force the degrees couple, so the script solves a chain of degrees 2 to 10 of order ``m = 2``
(`rotating_chain(2, 2, 10; Ω, full = false)`, the traditional approximation, see [Rotation](@ref)), with the heating on
degree 2 alone:

| AT ``\sigma = 1.4544\times10^{-4}`` rad s⁻¹ | NO ROTATION | ROTATION |
| :--- | :--- | :--- |
| ``k`` | ``0.524350 - 9.50\times10^{-6} i`` | ``0.524098 - 7.41\times10^{-5} i`` |
| potential of the thermal tide [m² s⁻²] | ``(1.38 - 5.86 i)\times10^{-4}`` | ``(0.01 + 19.91 i)\times10^{-4}`` |
| ``\|\delta p\|`` of the thermal tide at the ground, degree 2 [Pa] | 9.24 | 30.92 |

Rotation more than triples the pressure response of degree 2 here. The chain is long enough: up to degree 20 the
potential of the thermal tide changes by ``2\times10^{-5}``. A real star heats every degree of the chain, not degree 2
alone: `Obliqua.thermal_line` gives that heating.

---

### Accuracy

- **Energy budget.** The tidal work equals the dissipation plus the energy leaving through the top to within
  ``2\times10^{-10}`` at every frequency of the sweep. This remaining error comes from the grid of the interior: it is
  ``3\times10^{-8}`` with nodes 300 km apart and falls about as the fourth power of the node spacing. The rotating
  thermal tide closes to ``4\times10^{-16}``.
- **Gas grid.** With the cooling of this atmosphere no gas node is slaved at any frequency of the sweep, and 20 cells
  per scale height are enough: 40 cells per scale height change the thermal tide by at most ``1.9\times10^{-6}`` at
  ``10^{-7}``, ``10^{-5}`` and ``1.4\times10^{-4}`` rad s⁻¹.
- **Weak cooling.** The script repeats the thermal tide at ``10^{-9}`` rad s⁻¹ with ``\sigma_C = 10^{-7}`` s⁻¹ and drag
  ``5\times10^{-7}`` s⁻¹, where the air forms layers much thinner than a scale height, on 4 to 320 cells per scale
  height against 640. On 4 and 8 cells the solver slaves the thin layers and is within ``1.1\times10^{-4}`` and
  ``2.4\times10^{-5}``. From 12 to 40 cells it slaves only part of the gas or none of it, and does not yet resolve the
  layers: the error is 0.16 to 3 %. From 160 cells on it resolves them. The full table is in
  [L2](../reference/veitchii/where.md#Junctions).

So check every new atmosphere on two grids, for example 4 and 8 cells per scale height (see
[Limits](../reference/veitchii/guards.md#Limits)).
