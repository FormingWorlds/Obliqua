# Melt above a solid mantle

### What this page checks

A magma ocean presses on the mantle below it, and the mantle lifts and lowers the floor of the ocean.
Obliqua solves the tide of both [as one problem](../explanation/melt_on_solid.md).
We compare the result with an exact solution, with a published solution for a moon with an ocean, and with a model that solves the whole planet in one piece.
An error here would give a wrong tidal heat, and could give it to the wrong part of the planet.

### Uniform melt from a thin layer to a deep ocean

**Why this check exists.** A thin ocean and a deep ocean behave differently.
In a thin one the melt must flow fast to build a tidal bulge, so friction and inertia decide.
In a deep one the melt keeps up with the tide, and its weight on the mantle decides.
One set of equations must give both.

**What it tests.** A uniform mantle with a density of 4500 kg/m³, a rigidity of 60 GPa and a viscosity of 10¹⁸ Pa s lies below a uniform melt.
The planet has a radius of 6400 km and the tide a frequency of 10⁻⁵ rad/s.
The melt is 0.01 % to 40 % of the radius deep, and its density is 0.7, 0.9 or 0.98 times that of the mantle.
Its friction rate is 0, 10⁻⁵, 10⁻⁴ or 10⁻³ s⁻¹.
Each case is a full run of `run_tides` with `solid0d` and `fluid0d`.

**How we know the right answer.** For a uniform mantle and a uniform melt the equations have an exact solution.
The test holds it as a closed form: hyperbolic functions for the pressure in the melt, and 3 linear equations for the potential, the load and the relief of the surface.
The code instead follows the melt from layer to layer.
Both start from the same four Love numbers of the mantle.
For 12 more cases the reference values come from a solution that also solves the mantle, so they test these numbers too.

**Why it matters.** A magma ocean passes through all these depths while it solidifies.
On this path its heat changes by a factor of 30 to 4000, and the heat of the mantle by a factor of up to 300.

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

**How to read the plot.** The horizontal axis is the depth of the melt over the radius of the planet.
Lines are the closed form and circles are Obliqua.
The colour gives the friction rate, and the density of the melt is 0.9 times that of the mantle.
The left panel shows the real part of the Love number.
The other two show the parts of the melt and of the mantle in ``-\mathrm{Im}\,k_2``, which are proportional to their heat.
A melt without friction has no heat, so the middle panel has 3 lines.

The heat of the melt peaks at the depth where the melt follows the tide only in part.
A larger friction rate moves this peak to a deeper melt.
In a very thin melt with strong friction the melt hardly moves, and the mantle feels the full tide.
In a deep melt the load balances most of the tide on the mantle.
The black line in the right panel falls to almost 0 near a depth of 0.013 %.
There the melt is close to its resonance, and its load cancels the tide on the mantle.

```@raw html
<details><summary>Test details</summary>
```

- Reference. Closed form `uniform_melt` in `test/test_melt_above.jl`.
- Mantle and tide. The mantle numbers come from `compute_solid_lovenumbers`, for a homogeneous incompressible body.
- Tolerance. A relative difference of 10⁻⁶ for the Love number and 10⁻⁵ for its imaginary part and for each heat.
- Cases. 4 friction rates, 3 density ratios and 8 depths. The plot shows one density ratio.
- Mantle included. `Homogeneous solid below a uniform melt` compares 12 cases of degree 2 to 4 with stored values, to a relative difference of 10⁻⁶.
- Further cases. The test file also compares the solution without `run_tides` for degrees 2 and 3 and both signs of the frequency, for 1 and 7 layers of melt, for melts with 2 to 4 densities and for a mush below the melt. The tolerance there is 10⁻⁷ or smaller.
- Test id. `Uniform melt from a thin layer to a deep ocean`.
- Command. `julia --project=. test/test_melt_above.jl`.
- Plot. `python test/melt_plots.py`, which needs `proteus-mpl`.

```@raw html
</details>
```

### Moon with a surface ocean

**Why this check exists.** The closed form above comes from the same equations as the code.
A published solution also tests the equations.

**What it tests.** The body has the size and the mean density of Europa, 1560.8 km and 3013 kg/m³.
Its mantle reaches to 0.89 of the radius, and the ocean above has 0.33 times the mean density.
The tide is so slow that the ocean is always in balance with it.
The rigidity of the mantle goes from 0.3 to 300 GPa.

**How we know the right answer.** [Beuthe (2015)](../reference/bibliography.md#Fluid-tides) gives the relief of the surface and of the mantle in Equations 118 to 121.
Section 4.5 of the paper prints their values for a mantle of 4 GPa and of 40 GPa.
Obliqua takes no equation from this paper.

**Why it matters.** The relief of the floor is what a model with a rigid floor leaves out.
For the soft mantle it is a fifth of the relief of the surface.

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

**How to read the plot.** The left panel shows the relief of the floor over that of the surface.
The right panel shows by how much the Love number ``h_2`` of the surface is above that of a rigid mantle.
Lines are the equations of the paper, circles are Obliqua, and squares are the numbers printed in the paper.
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

**What it tests.** 156 planets have a mantle from 0.55 of the radius up to 0.62 to 0.99 of it.
The density of the mantle falls from 4960 to 2760 kg/m³ towards the surface.
The melt is 2, 5 or 10 % lighter than the mantle, and has one density or the density slope of the mantle.
The mantle has a viscosity between 3 × 10¹⁵ and 10¹⁹ Pa s, and 30 planets have a mush of 10¹¹ to 10¹⁵ Pa s that counts as part of the mantle.
The mantle is solved with `solid1d-relax` and the melt with `fluid0d`.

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

**How to read the plot.** Each bar spans the smallest and largest difference between the two models over the planets with the same radius of the floor.
The symbol marks the median.
The panels show the real part of the Love number, the heat of the melt and the heat of the solid, where the mush counts as solid.
All bars must lie between the dashed lines.

**Known limit.** A mush without a model of its own moves with the mantle and has no heat.
For a mush of 10¹⁵ Pa s this gives each heat to about 17 % and the total to about 4 %.
A softer mush flows, and this rule then fails.

```@raw html
<details><summary>Test details</summary>
```

- Reference. `fluid1d-relax` with cells of 150 to 1500 m, stored in `test/data/melt_columns.csv`. The test repeats 6 of the 156 columns and compares them with the file.
- Tolerance. 0.3 % for the real part, 3 % for the imaginary part and for each heat. For the 10 planets with a mush of 10¹⁵ Pa s and `module_mushy = "none"`, 3 % for the real part, 5 % for the imaginary part and 25 % for each heat.
- Frequency. 10⁻⁵ rad/s, with a friction rate of 10⁻⁴ s⁻¹.
- Test id. `Layered planet with a melt`.
- Command. `julia --project=. test/test_melt_column.jl`.
- Plot. `python test/melt_plots.py`.

```@raw html
</details>
```
