# Atmospheric tides of an Earth-size planet

This tutorial puts an atmosphere on a simple planet and computes its two tides with the
[Atmospheric tides - the gas piece of Veitchii](@ref) model. The gravitational tide pulls on the planet and its air, and
the air adds a little to the planet's Love number ``k``. The thermal tide is driven by the periodic heating of the air
by the Sun: it changes the pressure at the ground and the external gravity field, even without any tidal pull. We
sweep the forcing frequency from ``10^{-8}`` to ``5\times10^{-4}`` rad s⁻¹, look at one frequency with the Coriolis
force of the spin, and check the grid.

The gas piece is used here through the Julia interface of the `Veitchii` module; it is not yet part of the
configuration file or of `run_tides`.

---

### Prerequisite

- Ensure that you have the `Obliqua` package installed.
- For the figures: Python with `numpy`, `matplotlib` and `proteus_mpl`.

---

### The planet

The interior is a homogeneous elastic sphere with the radius and the mean density of the Earth:

| QUANTITY | VALUE |
| :--- | :--- |
| radius ``R`` | 6371 km |
| density ``\rho`` | 5514 kg m⁻³ |
| shear modulus ``\mu`` | 70 GPa |
| bulk modulus ``\kappa`` | 200 GPa |

These values are illustrative, not a model of the Earth's interior. They keep the interior simple, so that every
feature of the spectrum comes from the air. The column is built with `face_spec` on nodes 75 km apart.

### The atmosphere

The temperature follows the layers of the US Standard Atmosphere 1976 (their heights used as geometric heights),
continued at 186.87 K above 84.852 km. The script turns it into levels a quarter of a scale height apart, from the
ground at 101325 Pa up, and `gas_profile` builds the hydrostatic background from them with the gravity of the planet
and the air's own mass. The gas constant is that of dry air, ``R_s = 287.05`` J kg⁻¹ K⁻¹, with ``\Gamma_1 = 1.4``. The
column stops at 15 scale heights, about 100 km above the ground.

The air relaxes its temperature by radiation at the rate ``\sigma_C = 10^{-5}`` s⁻¹ (a time scale of about a day), and
Rayleigh drag damps its motion at ``\sigma_R = 5\times10^{-6}`` s⁻¹ (about two days). The heating per unit mass is

```math
J(x) = 2\times10^{-2}\, e^{-((x - 6)/2)^2} + 2\times10^{-3}\, e^{-x/2} \quad \text{W kg}^{-1},
```

with ``x = \ln(p_s/p)`` the height in scale heights: a layer near 40 km, like the heating by ozone, and a tail near the
ground, like the heating by water vapour. These rates and this heating are illustrative as well: they show how the model
behaves, and they are not fitted to the Earth.

![The atmosphere: temperature and heating](panels/atm_tides_profile.svg)

---

### Running the tutorial

The script is `examples/atm_tides.jl`. Its main steps are:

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
```

```bash
python examples/atm_tides_plot.py out/atm_tides
```

The Julia script takes about one minute and writes `profile.csv`, `sweep.csv`, `rotation.csv`
and `grid_weak.csv`. The plot script writes the figures of this page into `docs/src/tutorials/panels/`.

---

### The gravitational tide

![The gravitational tide over forcing frequency](panels/atm_tides_gravitational.svg)

Without the air, the elastic sphere has ``k = 0.52104`` at low frequency. This is close to the value
``1.5/(1 + 19\mu/2\rho g R) = 0.512`` of an incompressible sphere; the finite bulk modulus raises it a little.

The top panel shows what the air adds. At low frequency it is ``4.8\times10^{-5}``: the air follows the tidal bulge,
and the pressure at the ground rises under the bulge by ``\delta p = 0.72`` Pa per unit tidal potential. As a check, a
surface load of this size raises the external potential by ``4\pi G R\,\delta p/((2n+1) g) = 7.8\times10^{-5}`` on a
rigid planet, and by ``5.1\times10^{-5}`` once the incompressible sphere yields under it (a factor ``1 + k'`` with the
load Love number ``k' = -1/(1 + 19\mu/2\rho g R) = -0.34``). The column gives ``4.8\times10^{-5}``, within 8 % of this
estimate.

The bottom panel shows the dissipation. The interior is elastic, so all of it is in the air, by drag and by radiative
damping. At low frequency ``-\mathrm{Im}\,k`` grows in proportion to ``\sigma`` (``-\mathrm{Im}\,k = 0.100\,\sigma``
with ``\sigma`` in rad s⁻¹). Near ``1.18\times10^{-4}`` rad s⁻¹ it peaks at ``5.5\times10^{-4}``: here the forcing
meets a Lamb wave, a sound wave guided along the ground, that fits the degree-2 pattern. A Lamb wave travels at about
the speed of sound, and ``\sqrt{n(n+1)}\,c/R = 1.2\times10^{-4}`` rad s⁻¹ for ``c = 310`` m s⁻¹ (our estimate). Above
the peak the air can no longer follow the forcing, and its share falls off.

The energy budget closes: the tidal work equals the dissipation plus the energy leaving through the top to within
``2\times10^{-10}`` at every frequency. This remaining error comes from the grid of the interior: it is
``3\times10^{-8}`` with nodes 300 km apart and falls about as the fourth power of the node spacing.

### The thermal tide

![The thermal tide over forcing frequency](panels/atm_tides_thermal.svg)

At low frequency the heating lowers the pressure at the ground by 12.3 Pa where it heats (``\delta p`` is negative, in
phase with ``J``): in our reading, the heated air expands and flows away aloft, as in a thermal low. The external
potential of the thermal tide is then ``-7.8\times10^{-4}`` m² s⁻², and its imaginary part grows in proportion to
``\sigma`` (``\mathrm{Im} = -18.4\,\sigma`` m² s⁻² with ``\sigma`` in rad s⁻¹). The imaginary part changes sign near
``8\times10^{-6}`` rad s⁻¹, close to ``\sigma_C``, the frequency at which the time derivative of the temperature and
its radiative relaxation have equal size. Near the Lamb wave the response is largest: 107 Pa at the ground at
``1.18\times10^{-4}`` rad s⁻¹.

### With rotation

The Earth's spin ``\Omega = 7.2921\times10^{-5}`` rad s⁻¹ and its orbital motion ``n = 1.991\times10^{-7}`` rad s⁻¹
give the solar semidiurnal tide the frequency ``\sigma = 2(\Omega - n) = 1.4544\times10^{-4}`` rad s⁻¹. With the
Coriolis force the degrees couple, so the script solves a chain of degrees 2 to 10 of order ``m = 2``
(`rotating_chain(2, 2, 10; Ω, full = false)`, the traditional approximation), with the heating on degree 2 alone, as
above:

| AT ``\sigma = 1.4544\times10^{-4}`` rad s⁻¹ | NO ROTATION | ROTATION |
| :--- | :--- | :--- |
| ``k`` | ``0.524350 - 9.50\times10^{-6} i`` | ``0.524098 - 7.41\times10^{-5} i`` |
| potential of the thermal tide [m² s⁻²] | ``(1.38 - 5.86 i)\times10^{-4}`` | ``(0.01 + 19.91 i)\times10^{-4}`` |
| ``\|\delta p\|`` of the thermal tide at the ground, degree 2 [Pa] | 9.24 | 30.92 |

Rotation more than triples the pressure response of degree 2 here (the purple point in the figure above). The chain
is long enough: up to degree 20 the potential of the thermal tide changes by ``2\times10^{-5}``. The energy budget of
the rotating thermal tide closes to ``4\times10^{-16}``. A real star heats every degree of the chain, not degree 2
alone: `Obliqua.thermal_line` gives that heating.

---

### Checking the grid

With the cooling of this atmosphere no gas node is slaved at any frequency of the sweep, and 20 cells per scale height
are enough: 40 cells per scale height change the thermal tide by at most ``1.9\times10^{-6}`` at ``10^{-7}``,
``10^{-5}`` and ``1.4\times10^{-4}`` rad s⁻¹.

With weak cooling this is different. The script repeats the thermal tide at ``10^{-9}`` rad s⁻¹ with
``\sigma_C = 10^{-7}`` s⁻¹ and drag ``5\times10^{-7}`` s⁻¹, where the air forms layers much thinner than a scale
height, on 4 to 320 cells per scale height, against 640:

| CELLS PER SCALE HEIGHT | GAS NODES | SLAVED | ERROR OF THE THERMAL TIDE |
| :--- | :--- | :--- | :--- |
| 4 | 61 | 59 | ``1.1\times10^{-4}`` |
| 8 | 121 | 119 | ``2.4\times10^{-5}`` |
| 12 | 181 | 161 | ``3.0\times10^{-2}`` |
| 16 | 241 | 65 | ``1.6\times10^{-2}`` |
| 20 | 301 | 0 | ``9.5\times10^{-3}`` |
| 40 | 601 | 0 | ``1.6\times10^{-3}`` |
| 80 | 1201 | 0 | ``1.7\times10^{-4}`` |
| 160 | 2401 | 0 | ``1.3\times10^{-5}`` |
| 320 | 4801 | 0 | ``7.8\times10^{-7}`` |

On coarse cells the solver eliminates the thin layers (slaved nodes) and is accurate. On fine cells it resolves them,
and becomes accurate once the cells are much thinner than the layers. In between, from 12 to 40 cells per scale height
here, the error is 0.16 to 3 %: at 12 cells per scale height the lowest 1.5 scale heights are not slaved, at 16 most
of the gas is not, and at 20 and more none is. So check every new atmosphere on two grids, for example 4 and 8 cells
per scale height; see the Limits of the [Atmospheric tides - the gas piece of Veitchii](@ref) page.
