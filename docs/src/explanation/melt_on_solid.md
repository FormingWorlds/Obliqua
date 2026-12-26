# Melt above a solid

**How does a magma ocean change the tide of the solid mantle below it, and how does the mantle change the tide of the ocean?**

The magma ocean, called the melt on this page, presses on the mantle, and the mantle lifts and lowers the floor of the melt.
The weight of the melt can make the heat of the mantle much smaller, and the moving floor can reduce the heat of the melt.
In the example below the mantle gets 91 % less heat than it would without the weight of the melt.

The tidal Love number ``k_n`` describes how a planet responds to a tide of degree ``n``, and the tidal heat is proportional to ``-\mathrm{Im}\,k_n``.
Obliqua solves both layers at once, so that the Love number and the heat of each part belong to the same motion.
The word solid on this page means the part below the melt, here the mantle.

### What each part does to the other

The tide pulls the melt towards two bulges.
Where the melt is deeper its weight pushes the mantle down, and where it is shallower the mantle can rise.
This load acts against the pull of the tide, and the more so the closer the density of the melt is to that of the mantle.
The strain of the mantle, and with it the heat, can then be much smaller than for a mantle without a melt.

The mantle also moves the floor of the melt.
A floor that rises with the tide leaves less relative motion for the melt.
The melt then moves less over its floor than over a rigid one, and friction heats it less.

As an example, take a uniform mantle with a density of 4500 kg/m³, a rigidity of 60 GPa and a viscosity of 10¹⁸ Pa s below a melt with 4000 kg/m³.
The planet has a radius of 6400 km, and the melt fills the outer 10 % of it.
The tide has a frequency of 10⁻⁵ rad/s and the melt a friction rate of 10⁻⁴ s⁻¹.
The friction rate ``\sigma_R`` (`sigma_R` in the configuration file) sets how strongly friction damps the horizontal flow of the melt.

| | ``-\mathrm{Im}\,k_2`` of the melt | ``-\mathrm{Im}\,k_2`` of the mantle |
| :--- | :--- | :--- |
| Melt on a rigid floor | 3.71 × 10⁻³ | 0 |
| Mantle below a melt without mass | 0 | 9.9 × 10⁻⁴ |
| Melt and mantle together | 3.33 × 10⁻³ | 9.1 × 10⁻⁵ |

The heat of each part is proportional to its ``-\mathrm{Im}\,k_2``.
The melt gets 10 % less heat because its floor moves, and the mantle gets 91 % less because the melt presses on it.

### What Obliqua solves

The solid enters with four numbers at its own surface, at the radius ``a``.
The tidal Love numbers ``k_n`` and ``h_n`` describe its potential and its relief under a tide.
The load Love numbers ``k'_n`` and ``h'_n`` describe them under a mass on its surface.
Every solid model of Obliqua gives these four numbers.

Two forces act on the solid: the potential ``E`` from outside and the load ``L`` of the melt.
The melt has layers with their own densities, and friction acts on its horizontal flow.
Three conditions fix the solution:

- The load is the pressure of the melt on its floor.
- The melt has no pressure at its surface.
- The tide outside is given.

The equations are on the page [Surface Loading](../reference/surface-loading.md#Melt-above-a-solid).

The heat of the solid is the work of the tide and of the load on it.
The heat of the melt is its friction.
The two heats must add up to the tidal work ``-\mathrm{Im}\,k_n`` of the planet.
Obliqua computes the tidal work separately and stops the run if the sum differs from it.

`fluid1d` distributes the heat of the melt over its depth, and has the same Love number and total heat as `fluid0d`.
The heating profile and the maps of the solid follow from its strain under both forces.

### When it applies

Obliqua cuts the planet into segments, runs of neighbouring layers of one phase.
A melt and the solid below it are solved together when `module_fluid` is `fluid0d` or `fluid1d` and the segment below has a solid model.
Three cases stay outside of this:

- **A solid lid above the melt.** The lid is not coupled. Its Love number is added.
- **No solid model.** With `module_solid = "none"` the melt moves over a rigid floor.
- **No melt model.** With `module_fluid = "none"` a melt above the solid has no weight and no tide. The Love number of the solid then counts as if its surface, at ``a``, were the surface of the planet, at ``R``. It is too large by ``(R/a)^{2n+1}``, a factor of 3.1 for degree 2 at ``a = 0.8\,R``.

### A mush between the melt and the solid

A mush is a layer of crystals and melt.
Set `module_solid` and `module_mushy` to `solid1d-mush-relax` to solve it with the solid.

With `module_mushy = "interp"` or `"none"` the mush has no tidal model.
It then moves with the solid, and its stiffness and its own flow are left out.
With `"none"` it has no heat, and `"interp"` adds a heat that it interpolates from the layers below and above.
This is a rough rule, and Obliqua gives a warning.
A [table on the validation page](../validation/melt_on_solid.md#Layered-mantle-on-a-liquid-core) holds 6 planets with a mush.
Their tidal heat with `"none"` is between 0.02 and 0.97 of the heat of the whole column, which has a model of the mush.

### Limits

- **No rotation.** The planet does not rotate in the equations of the melt, as in `fluid0d` and `fluid1d-relax`.
- **Adiabatic melt.** A melt with a stable layering would also carry internal waves.
- **No viscosity.** The melt slips freely on the solid.
- **Closed floor.** No melt flows through the surface of a porous solid.
- **Inertia of the solid.** `solid0d` has none. The 1D solids have it with `inertial_terms = true`.
- **Inertia of the core.** At a tidal period of 7 h (a day of 14 h), the equilibrium core (`core = "liquid"`) gives 7 % more heat in the melt than the [whole column](../validation/melt_on_solid.md#Layered-mantle-on-a-liquid-core) in one layered planet. Use `core = "inertial-liquid"` to include core inertia.
- **Degree.** A melt above a solid needs a degree ``n`` of 2 or higher. A lower degree stops the run with an error.
- **Zero frequency.** The melt is in equilibrium with the tide and has no heat. A mush without a tidal model is then part of the melt.

For a melt with a stable layering or a viscosity, or with flow through its floor, use `fluid1d-relax` for the whole column.

### When a run stops

The four numbers of every solid obey ``k'_n = k_n - h_n``, and Obliqua checks them in every run with a melt above a solid.
The shooting solvers `solid1d` and `solid1d-mush` can break this rule in soft or porous layers, where their solution is unstable.
Use `solid1d-relax` or `solid1d-mush-relax` for such an interior.
The check does not find every error of a solver: in one porous mantle the heat of `solid1d-mush` was a quarter too small and passed it.
[Surface Loading](../reference/surface-loading.md#Checks) lists all checks and their limits, and [Troubleshooting](../how-to-guides/troubleshooting.md) has the steps for each error.

**Where this is checked.** The page [Melt above a solid mantle](../validation/melt_on_solid.md) compares the solution with an exact one, with a published one and with the whole-column model.
