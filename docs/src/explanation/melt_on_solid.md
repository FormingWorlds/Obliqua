# Melt above a solid

**How does a magma ocean change the tide of the solid mantle below it, and how does the mantle change the tide of the ocean?**

The two move together.
The melt presses on the mantle, and the mantle lifts and lowers the floor of the melt.
Obliqua solves both at once, so that the Love number and the heat of each part belong to the same motion.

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

| | ``-\mathrm{Im}\,k_2`` of the melt | ``-\mathrm{Im}\,k_2`` of the mantle |
| :--- | :--- | :--- |
| Melt on a rigid floor | 3.71 × 10⁻³ | 0 |
| Mantle without a melt | 0 | 9.9 × 10⁻⁴ |
| Melt and mantle together | 3.33 × 10⁻³ | 9.1 × 10⁻⁵ |

The heat of each part is proportional to its ``-\mathrm{Im}\,k_2``.
The melt loses 10 % of its heat because its floor moves, and the mantle loses 91 % because the melt presses on it.

### What Obliqua solves

The solid enters with four numbers at its own surface, at the radius ``a``.
The tidal Love numbers ``k_n`` and ``h_n`` describe its potential and its relief under a tide.
The load Love numbers ``k'_n`` and ``h'_n`` describe them under a mass on its surface.
Every solid model of Obliqua gives these four numbers.

Two forces act on the solid: the potential ``E`` from outside and the load ``L`` of the melt.
The melt has layers with their own densities, and friction acts on its horizontal flow.
Three conditions fix the solution.
The load is the pressure of the melt on its floor, the melt has no pressure at its surface, and the tide outside is given.
The equations are on the page [Surface Loading](@ref).

The heat of the solid is the work of the tide and of the load on it.
The heat of the melt is its friction.
Their sum is the tidal work ``-\mathrm{Im}\,k_n`` of the planet.
Obliqua computes the sum on its own and stops the run if it differs from the two heats.

### When it applies

A pair of melt and solid forms when `module_fluid` is `fluid0d` or `fluid1d` and the segment below has a solid model.
`fluid1d` distributes the heat of the melt over its depth, and has the same Love number and total heat as `fluid0d`.
The heating profile and the maps of the solid follow from its strain under both forces.

- **A mush below the melt.** With `module_mushy = "interp"` or `"none"` the mush moves with the solid and has no flow of its own. This is right for a stiff mush. For a mush below about 10¹³ Pa s, set the interface between solid and mush so that it counts as solid, or use a whole-column model.
- **A solid lid above the melt.** The lid is not coupled. Its Love number is added.
- **No solid model.** With `module_solid = "none"` the melt moves over a rigid floor.
- **No melt model.** With `module_fluid = "none"` a melt above the solid has no weight and no tide. The Love number of the solid then counts as if the surface of the solid were the surface of the planet. It is too large by ``(R/a)^{2n+1}``, a factor of 3.1 for degree 2 at ``a = 0.8\,R``.

### Limits

- The planet does not rotate in the equations of the melt, as in `fluid0d`.
- The melt is adiabatic. A melt with a stable layering would also carry internal waves.
- The melt has no viscosity and slips freely on the solid.
- The surface of a porous solid is closed: no melt flows through it.
- `solid0d` has no inertia. The 1D solids have it with `inertial_terms = true`.
- For a melt that needs any of these, use `fluid1d-relax` for the whole column.

### When a run stops

The four numbers of a solid obey ``k'_n = k_n - h_n``.
The shooting solvers `solid1d` and `solid1d-mush` can break this rule in soft or porous layers, where their solution is unstable.
A run with a melt above such a solid stops with an error if the difference changes the potential at the floor by more than 1 %.
It also stops if the solid would give energy to the tide.
Use `solid1d-relax` or `solid1d-mush-relax` for such an interior.

**Where this is checked.** The page [Melt above a solid mantle](../validation/melt_on_solid.md) compares the solution with an exact one, with a published one and with the whole-column model.
