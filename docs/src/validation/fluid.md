# Magma ocean

## What this page checks

This page checks how a liquid layer at the surface of a planet, such as a magma ocean, reacts to a tide.
We compare 2 solvers with a second program and with a published formula.
An error here would give a wrong orbit evolution and a wrong tidal heat of a young planet or a lava planet.
The first case has no friction in the liquid, and the second case adds friction.
Each case says why it exists, what it tests, where the right answer comes from and how to read its plot.

## Love number and solvers

The tide moves the liquid, and the moved mass has its own gravitational potential.
The tidal Love number ``k`` is this new potential at the surface divided by the potential of the tide.
Its real part is in phase with the tide, and its imaginary part gives the energy that friction turns into heat.
An ocean is a shallow layer in which waves travel around the planet, and the time of 1 trip depends on the depth.
If the tide repeats at the rate of such a wave, each push adds to the motion and the ocean moves strongly.
This is a resonance.
All cases have degree ``n = 2``, a tide with 2 opposite bulges.

The 2 solvers are:

- [`fluid1d-relax`](../reference/solid/fluid1d_relax.md) solves the whole interior as 1 column of solid and liquid layers.
- [`fluid0d`](../reference/liquid-phase.md) treats the ocean as 1 thin layer on a rigid body.

## Surface ocean without friction

**Why this check exists.** Without friction, the size of the motion depends only on inertia, gravity, compression and the solid mantle below.
A wrong sign in one of these terms moves the resonances to other frequencies.

**What it tests.** The planet has the size of the Earth, with a liquid core, an elastic mantle and a magma ocean at the surface.
The ocean is 50 km or 200 km deep, and the core and the ocean both move with the tide.
`fluid1d-relax` computes the tidal Love number at 4 frequencies from 1.5 × 10⁻⁴ to 5 × 10⁻⁴ rad/s, which are periods from 12 to 3.5 hours.
A planet without friction makes no heat, so the imaginary part of ``k`` must be 0.

**How we know the right answer.** [LNTools](https://doi.org/10.5281/zenodo.7804175) solves the same equations on its own grid.
[Kamata (2023)](../reference/bibliography.md#Porous-tides) describes the program.

**Why it matters.** The Love number of an ocean can be much larger than that of a solid planet, or negative, and it changes fast near a resonance.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Real part of the Love number of a planet with a surface ocean against frequency from Obliqua and LNTools, and the relative error.](../assets/validation/ocean.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Real part of the Love number of a planet with a surface ocean against frequency from Obliqua and LNTools, and the relative error.](../assets/validation/ocean_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The left panel gives the real part of ``k`` against the frequency.
Short lines are LNTools, crosses are `fluid1d-relax`, and the colour gives the depth of the ocean.
The values for the same depth jump up and down because there is a resonance between the points.
The right panel gives the relative error for both grids of the test, with the same colours.
The dotted line is the limit of the test: a point above it is a failed test.

**Known limit.** `fluid1d-relax` moves the ocean floor to the nearest boundary of its grid cells, so it solves a planet with a slightly different depth.
The test therefore uses depths that lie on such a boundary.
For a floor of exactly 50 km, the Love number differs by up to 1.1 % with steps of 400 m to 4 km, and by up to 0.5 % with 100 m to 1 km.
The largest difference is near a resonance.

```@raw html
<details><summary>Test details</summary>
```

- Reference. 16 Love numbers of LNTools, stored with 9 digits in `test/data/lntools_ocean.csv`. The program is the one of the page [Melt flow in a porous layer](porous.md).
- Planet. From the core up, outer radii of 3480, 6321 or 6171, and 6371 km, densities of 10977, 4500 and 3300 kg/m³, a mantle rigidity of 140 GPa and bulk moduli of 800, 300 and 100 GPa.
- Grid. Steps of 400 m to 4 km and of 100 m to 1 km. The test asserts that each depth of the table lies on a boundary of the grid.
- Tolerance. 10⁻⁵ for the real part, and an absolute limit of 10⁻⁹ for the imaginary part.
- Control. An ocean that is 1 % deeper must change ``k`` by more than 10⁻³.
- Range. Below about 1.5 × 10⁻⁴ rad/s, the result of LNTools for this compressible ocean changes with its own error limit, so the table starts there.
- Test id. `Surface ocean without friction against LNTools`.
- Command. `julia --project=. test/test_fluid_references.jl`.
- Plot. `python test/fluid_plots.py`, which needs `proteus-mpl`.

To calculate a value again, save the block below as `model.txt` and run `prog_vargrid.exe model.txt TOL=1e-7 MIN_GRID=4001 MAX_GRID=400001`.
Each list in the file runs from the surface down.
The run gives `Re[k] = 2.09139876E+00`.

```text
3                               # Number of layers
6371, 6170.96226343045, 3480    # Outer radius (km)
cl_dy, cv, cl_dy                # Moving liquid, viscoelastic, moving liquid
3300, 4500, 10977               # Density (kg/m3)
0, 140, 0                       # Shear modulus (GPa)
100, 300, 800                   # Bulk modulus (GPa)
0, 1e30, 0                      # Viscosity (Pa s)
2                               # Degree
3e-4                            # Angular frequency (rad/s)
```

```@raw html
</details>
```

## Thin ocean with friction

**Why this check exists.** Friction in the liquid turns the energy of the tide into heat.
No other program that we know has this friction term in a column of layers, so the check uses a formula.

**What it tests.** The planet is a rigid body with an ocean of constant density, 10 km or 50 km deep.
The friction slows the horizontal flow at a rate of 10⁻⁶, 10⁻⁴ or 10⁻³ per second (Rayleigh drag).
Both solvers compute the complex Love number at 3 frequencies from 3 × 10⁻⁵ to 3 × 10⁻⁴ rad/s, below and above the resonance of the 50 km ocean.

**How we know the right answer.** Equation 28 of [Farhat et al. (2025)](../reference/bibliography.md#Fluid-tides) gives the Love number of a thin ocean with this friction on a planet that does not rotate.
For a rigid body below the ocean it is

```math
k = -\frac{\xi\,\omega_0^2}{\omega(\omega - i\sigma_R) - (1-\xi)\,\omega_0^2}, \qquad \omega_0^2 = \frac{6 g H}{R^2}, \qquad \xi = \frac{3}{5}\frac{\rho}{\bar\rho} .
```

Here ``\omega`` is the frequency of the tide, ``\sigma_R`` the friction rate, ``H`` the depth of the ocean, ``g`` the gravity at the surface and ``R`` the radius of the planet.
The density of the ocean is ``\rho``, and ``\bar\rho`` is the mean density of the planet.

**Why it matters.** The friction rate of a magma ocean is not known well, and it decides how much heat the tide makes.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Minus imaginary part of the Love number of a thin ocean against frequency for 3 friction rates, and the relative errors of 2 solvers.](../assets/validation/thin_ocean.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Minus imaginary part of the Love number of a thin ocean against frequency for 3 friction rates, and the relative errors of 2 solvers.](../assets/validation/thin_ocean_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The left panel gives minus the imaginary part of ``k`` of the 50 km ocean against the frequency.
Lines show the formula and crosses `fluid1d-relax`; the colour gives the friction rate.
A small friction rate gives a high and narrow peak at the resonance, and a large rate a low and wide one.
The right panel gives the relative error of the complex Love number for all 18 cases: squares are `fluid0d` and crosses `fluid1d-relax`.
Each dotted line is the limit for the solver with the same colour, and a point above it is a failed test.
A square at 10⁻¹⁷ has an error of 0.

**Known limit.** `fluid0d` uses this formula itself, so its check only shows that the code has no typing error in it.
`fluid1d-relax` solves the full equations, so its small error is a check of the friction term.
The formula leaves out the vertical motion of the ocean, so the difference grows with the depth.

```@raw html
<details><summary>Test details</summary>
```

- Reference. [Farhat et al. (2025)](../reference/bibliography.md#Fluid-tides), equation 28, without a crust and without deformation of the mantle.
- Planet. Radius 6371 km, a rigid body with a density of 5500 kg/m³ and an ocean with 3000 kg/m³. For `fluid1d-relax`, the rigid body has a shear modulus of 10¹⁶ Pa and the ocean a bulk modulus of 10¹⁶ Pa.
- Grid. Steps of 100 m to 1 km, with the ocean floor on a boundary of the grid. The depths are therefore not exactly 10 km and 50 km.
- Tolerance. 10⁻¹² for `fluid0d` and 10⁻³ for `fluid1d-relax`, for the complex number.
- Test id. `Thin ocean with friction against Farhat et al. (2025)`.
- Command. `julia --project=. test/test_fluid_references.jl`.
- Plot. `python test/fluid_plots.py`, which needs `proteus-mpl`.

```@raw html
</details>
```

## Limits of the comparison

These checks have an ocean directly on a solid mantle.
No program that we know covers a magma ocean on a layer of rock with melt in its pores.
For that planet, `test/test_fluid1d_relax.jl` compares the heat of all layers with the work of the tide.
The checks cover the Love number, not the depth at which the friction makes its heat.
