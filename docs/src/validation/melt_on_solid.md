# Melt above a solid mantle

### What this page checks

This page checks how Obliqua solves the tide of a magma ocean and the mantle below it [as one problem](../explanation/melt_on_solid.md).
We run the code where another source gives the answer: an exact solution, a published solution for a moon with an ocean, and a model that solves the whole planet in one piece.
An error here would give a wrong tidal heat, and could give it to the wrong part of the planet.
Each case below says why it exists, what it tests, how we know the answer and how to read its plot.
The tidal Love number ``k_n`` describes the response to a tide of degree ``n``, and the heat is proportional to ``-\mathrm{Im}\,k_n``.

Some words have a fixed meaning on this page:

- **Floor of the melt.** The surface of the mantle below it.
- **Relief.** How far a surface rises and falls with the tide. The Love number ``h_n`` is the relief for a unit tide, times the gravity there.
- **Load.** The weight of the melt that the tide has moved. The load Love numbers ``k'_n`` and ``h'_n`` are the response of the mantle to a mass on its surface.
- **Friction rate.** How strongly friction damps the horizontal flow of the melt, in s⁻¹.

### Uniform melt from a thin layer to a deep ocean

**Why this check exists.** A fault in how the melt loads the mantle, or in its friction, would give a wrong Love number and wrong heats.
A thin melt and a deep melt behave differently.
A thin melt must flow fast to build a tidal bulge, so friction and inertia decide.
A deep melt keeps up with the tide, and its weight on the mantle decides.
One set of equations must give both.

**What it tests.** A uniform mantle with a density of 4500 kg/m³, a rigidity of 60 GPa and a viscosity of 10¹⁸ Pa s lies below a uniform melt.
The planet has a radius of 6400 km and the tide a frequency of 10⁻⁵ rad/s.
The melt is 0.01 % to 40 % of the radius deep, and its density is 0.7, 0.9 or 0.98 times that of the mantle.
Its friction rate is 0, 10⁻⁵, 10⁻⁴ or 10⁻³ s⁻¹.
Each case is a full run of `run_tides` with `solid0d` and `fluid0d`.

The expected results are:

- The heat of the melt peaks where the melt follows the tide only in part, and more friction moves this peak to a deeper melt. A melt without friction has no heat, so the middle panel has 3 lines.
- A very thin melt with strong friction hardly moves, so the mantle feels the full tide. Under a deep melt the load balances most of the tide on the mantle.
- Without friction the heat of the mantle falls to almost 0 near a depth of 0.013 % (0.00013 on the axis). There the melt is about 4 times deeper than at its resonance, and its load cancels the tide on the mantle.

**How we know the right answer.** For a uniform mantle and a uniform melt the equations have an exact solution.
The test holds it as a closed form: hyperbolic functions for the pressure in the melt, and 3 linear equations for the potential, the load and the relief of the surface.
The code instead follows the melt from layer to layer.
Both start from the same four Love numbers of the mantle, so an error in these numbers would not show here.
For 12 more cases the reference values come from a separate solution of the whole planet, stored in the test file, so those cases test the four numbers too.

**Why it matters.** A magma ocean passes through all these depths while it solidifies.
On this path, with a melt 0.9 times as dense as the mantle and a friction rate of 10⁻⁵ to 10⁻³ s⁻¹, the heat of the melt changes by a factor of 30 to 4000.
The heat of the mantle changes by a factor of 90 to 330.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Real part of the Love number, and the heat of the melt and of the mantle, against the depth of the melt.](../assets/validation/melt_depth.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Real part of the Love number, and the heat of the melt and of the mantle, against the depth of the melt.](../assets/validation/melt_depth_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The horizontal axis is the depth of the melt over the radius of the planet, so 0.01 is 1 %.
Lines are the closed form and circles are Obliqua, for a melt 0.9 times as dense as the mantle.
The colour gives the friction rate.
The left panel shows the real part of ``k_2``.
The other two show ``-\mathrm{Im}\,k_2`` of the melt and of the mantle, which are proportional to their heat.
The test passes when each circle lies on its line, to 10⁻⁶ for the Love number and 10⁻⁵ for the heats.
The line without friction dips in the right panel. No circle lies in the dip, so this plot does not test it.

```@raw html
<details><summary>Test details</summary>
```

- Reference. Closed form `uniform_melt` in `test/test_melt_above.jl`.
- Mantle and tide. The mantle numbers come from `compute_solid_lovenumbers`, for a homogeneous incompressible body.
- Tolerance. A relative difference of 10⁻⁶ for the Love number and 10⁻⁵ for its imaginary part and for each heat.
- Cases. 4 friction rates, 3 density ratios and 8 depths. The plot shows one density ratio.
- Mantle included. `Homogeneous solid below a uniform melt` compares 12 cases of degree 2 to 4 with stored values, to a relative difference of 10⁻⁶.
- Further cases, without `run_tides` and to 10⁻⁶ or smaller. `Uniform melt of any depth, with and without friction` covers degrees 2 and 3, both signs of the frequency, and 1 and 7 layers of melt. `Melt in layers of different density, with a frozen mush` covers melts with 2 to 4 densities and a mush below the melt.
- Test id. `Uniform melt from a thin layer to a deep ocean`.
- Command. `julia --project=. test/test_melt_above.jl`.
- Plot. `python test/melt_plots.py`, which needs `proteus-mpl`.

```@raw html
</details>
```

### Europa with a surface ocean

**Why this check exists.** The closed form above comes from the same equations as the code, so a wrong equation could stand on both sides.
A published solution also tests the equations.
A wrong load of the melt on the mantle would give a wrong relief of the floor and of the surface.
The tide here is static, so this check does not test friction.

**What it tests.** A body with the size and the mean density of Europa, 1560.8 km and 3013 kg/m³, has an ocean above its mantle.
The tide is so slow that the ocean is always in balance with it.
The mantle reaches to 0.3, 0.6, 0.89 or 0.999 of the radius, and the ocean has 0.05, 0.33 or 0.8 times the mean density.
The rigidity of the mantle is 0, 0.1, 4, 40 or 10 000 GPa.
The plot shows the radius 0.89 and the density 0.33, for 0.3 to 300 GPa.

**How we know the right answer.** [Beuthe (2015)](../reference/bibliography.md#Fluid-tides) gives the relief of the surface and of the mantle in Equations 118 to 121.
Section 4.5 of the paper prints their values for a mantle of 4 GPa and of 40 GPa.
Obliqua takes no equation from this paper.

**Why it matters.** The relief of the floor is what a model with a rigid floor leaves out.
For a mantle of 4 GPa it is a fifth of the relief of the surface.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Relief of the floor over that of the surface, and the excess of h2 over a rigid mantle, against the rigidity of the mantle.](../assets/validation/melt_beuthe.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Relief of the floor over that of the surface, and the excess of h2 over a rigid mantle, against the rigidity of the mantle.](../assets/validation/melt_beuthe_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The horizontal axis is the rigidity of the mantle in GPa.
The left panel shows the relief of the floor in per cent of that of the surface.
The right panel shows by how many per cent the Love number ``h_2`` of the surface is above that of a rigid mantle.
Lines are the equations of the paper, and squares are the numbers printed in it.
Circles are Obliqua and show the trend; the test itself compares at 0, 0.1, 4, 40 and 10 000 GPa.
A pass looks like circles and squares on the lines.
A stiffer mantle moves less, so both curves fall.

```@raw html
<details><summary>Test details</summary>
```

- Reference. [Beuthe (2015)](../reference/bibliography.md#Fluid-tides), Equations 118 to 121 and section 4.5.
- Tolerance. 10⁻⁹ against the equations, and half of the last printed digit against the 4 numbers of section 4.5.
- Cases. 4 radii of the mantle, 3 ocean densities and 5 rigidities. The plot shows the model of section 4.5.
- Test id. `Static tide of a body with a surface ocean (Beuthe 2015)`.
- Command. `julia --project=. test/test_melt_above.jl`.
- Plot. `python test/melt_plots.py`.

```@raw html
</details>
```

### Layered mantle on a liquid core

**Why this check exists.** Real mantles are denser at depth, lie on a liquid core and can end in a layer of crystals and melt (mush).
No exact solution exists for such a planet.
The two checks above use a uniform mantle, so a wrong gravity or density at the floor of the melt could pass them.

**What it tests.** There are 156 planets of the radius ``R`` with a melt above a mantle:

- The mantle starts at ``0.55\,R``. Its top, the floor of the melt, lies between ``0.62\,R`` and ``0.99\,R``.
- The density of all mantles follows one curve, which falls from 4960 kg/m³ at ``0.55\,R`` towards 2760 kg/m³ at ``R``. A mantle has the part of the curve below its top.
- The melt is 2, 5 or 10 % lighter than the mantle, and has one density or the density slope of the mantle.
- The mantle has a viscosity between 3 × 10¹⁵ and 10¹⁹ Pa s. In 30 planets the mantle ends in a mush of 10¹¹ to 10¹⁵ Pa s.

The mantle is solved with `solid1d-relax` and the melt with `fluid0d`.
2 more planets have a mush with 10 and 20 % melt in its pores.
They are solved with `solid1d-mush-relax` below `fluid0d` and compared with the whole column with closed pores.

**How we know the right answer.** The model `fluid1d-relax` solves the mantle, the mush and the melt as one column.
It has no separate melt, no load and no Love numbers of the mantle.
Its results on a finer grid are stored in a file.
The two models share the equations of an elastic solid, so an error in these would not show here.
The comparison with [LNTools](porous.md) covers them.

**Why it matters.** This is the setting of a real run, with every step from the profiles to the heat of each layer.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Difference of Obliqua with a separate melt and mantle from the whole column, for the Love number and for the heat of each part.](../assets/validation/melt_columns.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Difference of Obliqua with a separate melt and mantle from the whole column, for the Love number and for the heat of each part.](../assets/validation/melt_columns_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The horizontal axis is the radius of the floor of the melt over the planet radius.
The panels show the difference between the two models for the real part of ``k_2``, the heat of the melt and the heat of the solid, where the mush counts as solid.
Circles have a uniform melt, squares a melt with a density slope, and triangles a mush.
The circles are shifted a little to the left and the triangles to the right, so that they do not overlap.
Each symbol is the median at one radius, and its bar spans the smallest to the largest difference.
The dashed lines are the limits of the test, 0.3 % in the left panel and 3 % in the other two, and the test passes when all bars lie between them.

**Known limit.** With `module_mushy = "none"` a mush moves with the mantle and has no heat.
For the 10 planets with a mush of 10¹⁵ Pa s, at most 4 % of the radius thick, each heat then differs from the whole column by up to 20 % and the total by up to 4 %.
For a thicker or a softer mush the rule fails.
The table shows the tidal heat with `"none"` over that of the whole column.
The mantle has a viscosity of 10²⁰ Pa s, the melt is 5 % lighter than the mantle, and the mush ends at 0.9 of the planet radius with a rigidity of 1 GPa.

| Viscosity of the mush | Mush of 2 % of the radius | Mush of 20 % of the radius |
| :--- | :--- | :--- |
| 10¹⁵ Pa s | 0.97 | 0.17 |
| 10¹³ Pa s | 0.92 | 0.02 |
| 10¹¹ Pa s | 0.15 | 0.27 |

With `solid1d-mush-relax` for the mantle and the mush the same 6 ratios are 0.98 to 1.00.
The test holds two of these planets, with the ratios 0.92 and 0.17.

**Short tidal periods.** `core = "liquid"` has no inertia of the core, and `core = "inertial-liquid"` has it. The whole column always has it.
The table gives the heat in a uniform melt above ``0.773 R``, compared with the whole column.
The day is for the semidiurnal tide of a planet that turns much faster than its moon moves around it. It is then twice the period of the tide.

| Tidal frequency (rad/s) | Period of the tide (h) | Day (h) | Melt heat, `"liquid"` | Melt heat, `"inertial-liquid"` |
| :--- | :--- | :--- | :--- | :--- |
| 10⁻⁵ | 175 | 349 | -0.2 % | -0.1 % |
| 10⁻⁴ | 17.5 | 34.9 | +1.5 % | +0.2 % |
| 2.5 × 10⁻⁴ | 7.0 | 14.0 | +7 % | +0.3 % |
| 5 × 10⁻⁴ | 3.5 | 7.0 | +28 % | +0.4 % |

The error of `"liquid"` depends on the planet and on the friction rate, and grows for a faster tide.
`"inertial-liquid"` agrees with the whole column at each of these frequencies, and for a slow tide it becomes the static core. Use it for a liquid core, with `solid1d-relax` or `solid1d-mush-relax`.
Set `inertial_terms = true` as well: without the inertia of the mantle, the melt has 16 % too much heat for a day of 7.0 h.

```@raw html
<details><summary>Test details</summary>
```

- Reference. `fluid1d-relax` with cells of 150 to 1500 m, stored in `test/data/melt_columns.csv`. The test repeats 6 of the 156 columns and compares them with the file.
- Tolerance. 0.3 % for the real part, 3 % for the imaginary part and for each heat. For the 6 repeated columns, 10⁻⁴ for the 4 values together and 10⁻² for the heat of the solid. For a mush with melt in its pores, 0.1 % for the real part and 1 % for each heat. For the 10 planets with a mush of 10¹⁵ Pa s and `module_mushy = "none"`, 3 % for the real part, 5 % for the imaginary part and 25 % for each heat.
- Frequency. 10⁻⁵ rad/s, with a friction rate of 10⁻⁴ s⁻¹.
- Test id. `Layered planet with a melt`.
- Short periods. In `Inertia at short tidal periods`, the mantle has inertia and a viscosity of 10²⁰ Pa s. At the floor, the melt is 10 % lighter than the mantle. The friction rate is 10⁻² s⁻¹. With the inertia of the core, the tolerances are 0.1 % for the real part and 1 % for each heat. Without it, the tolerance on each excess is 0.5 percentage points.
- Command. `julia --project=. test/test_melt_column.jl`.
- Plot. `python test/melt_plots.py`.

```@raw html
</details>
```
