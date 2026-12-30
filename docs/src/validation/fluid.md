# Magma ocean

## What this page checks

This page checks how a liquid layer at the surface of a planet, such as a magma ocean, reacts to a tide.
We compare 2 solvers with a second program and with a published formula.
An error here would give a wrong orbit evolution and a wrong tidal heat of a young planet or a lava planet.
The first case has no friction in the liquid, the second has rock with melt in its pores below the ocean, and the third adds friction.
Each case says why it exists, what it tests, where the right answer comes from and how to read its plot.

## Love number and solvers

The tide moves the liquid, and the moved mass has its own gravitational potential.
The tidal Love number ``k`` is this new potential at the surface divided by the potential of the tide.
Its real part is in phase with the tide.
The heat that friction makes is proportional to the frequency times minus the imaginary part of ``k``.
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
The ocean is about 50 km or about 200 km deep, and the core and the ocean both move with the tide.
`fluid1d-relax` computes the tidal Love number at 4 frequencies from 1.5 × 10⁻⁴ to 5 × 10⁻⁴ rad/s, which are periods from 12 to 3.5 hours.
A planet without friction makes no heat, so the imaginary part of ``k`` must be 0.
The solver needs a viscosity in the ocean, and with 10⁻³ Pa s the size of the imaginary part stays below 10⁻⁹.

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

- Reference. 16 Love numbers of LNTools, stored with 9 digits in `test/data/lntools_ocean.csv`. To build the program, follow the test details of [Tidal response of a buried porous layer](porous.md#Tidal-response-of-a-buried-porous-layer).
- Planet. The core has a radius of 3480 km and the planet 6371 km. The ocean floor lies 49.922 or 200.200 km below the surface with the steps of 400 m to 4 km, and 50.037 or 200.038 km with 100 m to 1 km. From the core up, densities of 10977, 4500 and 3300 kg/m³, a mantle shear modulus of 140 GPa and bulk moduli of 800, 300 and 100 GPa.
- Grid. Steps of 400 m to 4 km and of 100 m to 1 km. The test asserts that each depth of the table lies on a boundary of the grid.
- Tolerance. A relative difference of 10⁻⁵ for the real part, and an absolute limit of 10⁻⁹ for the imaginary part.
- Control. An ocean that is about 1 % deeper must change ``k`` by a relative amount of more than 10⁻³.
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

## Ocean on a layer with melt in its pores

**Why this check exists.** Below a magma ocean, the rock is often partly molten.
Melt can flow between the ocean and the pores of the rock, and this flow makes heat.
A wrong condition at the boundary between the 2 layers changes this heat.

**What it tests.** The planet has a liquid core, an elastic mantle, a porous layer of 100 km and a magma ocean of 50 km at the surface.
The porosity is the part of the porous layer that is melt, here 0.1 or 0.3.
The mobility is the permeability divided by the viscosity of the melt, here 10⁻⁶ to 10⁻⁴ m²/(Pa s).
`fluid1d-relax` computes the complex Love number at 3 frequencies, without friction in the ocean.
The flow through the pores then makes almost all of the heat.

**How we know the right answer.** [LNTools](https://doi.org/10.5281/zenodo.7804175) solves the same planet.
[Kamata (2023)](../reference/bibliography.md#Porous-tides) gives its equations for the porous layer and, in equations 147 to 150, for the boundary with the liquid.

**Why it matters.** A planet that cools from a magma ocean has such a boundary for a long time.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Minus imaginary part of the Love number of a planet with an ocean on a porous layer against mobility, and the relative error.](../assets/validation/ocean_porous.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Minus imaginary part of the Love number of a planet with an ocean on a porous layer against mobility, and the relative error.](../assets/validation/ocean_porous_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The left panel gives minus the imaginary part of ``k`` against the mobility.
Circles are LNTools and lines `fluid1d-relax`; the colour gives the frequency.
Solid lines have a porosity of 0.3 and dashed lines 0.1.
The right panel gives the relative error of all 18 cases, with squares for the real part and crosses for the imaginary part.
Each dotted line is the limit for the part with the same colour, and a point above it is a failed test.

**Known limit.** LNTools includes the inertia of the melt that moves through the pores, and Obliqua does not.
Most differences grow with the mobility, as this term does, but the test does not show their cause.
The largest one is 1.5 % of the imaginary part, in a case where this part is below 10⁻⁴.
LNTools loses precision for a mobility of 3 × 10⁻⁸ m²/(Pa s) or less, so the table starts well above it.

```@raw html
<details><summary>Test details</summary>
```

- Reference. 18 Love numbers of LNTools, stored with 9 digits in `test/data/lntools_ocean_porous.csv`. To build the program, follow the test details of [Tidal response of a buried porous layer](porous.md#Tidal-response-of-a-buried-porous-layer). A porous model needs the change of the source that is described there.
- Planet. The block below has all values. The solver grid has steps of 100 m to 1 km, and both boundaries of the porous layer lie on it.
- Tolerance. A relative difference of 10⁻³ for the real part and 2 × 10⁻² for the imaginary part.
- Control. In a planet with closed pores, where no melt flows between the ocean and the rock, the imaginary part must keep its sign and have less than half of the size of the reference in each case.
- Viscosity. A permeability and a melt viscosity that are both 10 times larger must give the same Love number and the same heat to 10⁻⁹. The heat must equal the work of the tide to 1 %.
- Stability of LNTools. Between its error limits of 10⁻⁹ and 3 × 10⁻¹⁰, no value changes by more than 2 × 10⁻⁵ of its size.
- Test id. `Ocean on a porous layer against LNTools`.
- Command. `julia --project=. test/test_fluid_references.jl`.
- Plot. `python test/fluid_plots.py`, which needs `proteus-mpl`.

To calculate a value again, save the block below as `model.txt` and run `prog_vargrid.exe model.txt TOL=1e-9 MIN_GRID=20001 MAX_GRID=400001`.
Each list in the file runs from the surface down, and -1 selects the default of the program.
The run gives `Re[k] = -7.93701700E-01` and `Im[k] = -1.61348812E-01`.

```text
4                                             # Number of layers
6371, 6320.96286806449, 6220.97706317832, 3480   # Outer radius (km)
cl_dy, cp, cv, cl_dy                          # Moving liquid, porous, viscoelastic, moving liquid
2700, -1, 4500, 10977                         # Density (kg/m3)
0, 60, 140, 0                                 # Shear modulus (GPa)
100, -1, 300, 800                             # Bulk modulus (GPa)
0, 1e30, 1e30, 0                              # Viscosity (Pa s)
0.3                                           # Porosity
3300                                          # Grain density (kg/m3)
2700                                          # Melt density (kg/m3)
200                                           # Grain bulk modulus (GPa)
-1                                            # Grain shear modulus, not used
10                                            # Melt bulk modulus (GPa)
1e-5                                          # Permeability (m2)
1.0                                           # Melt viscosity (Pa s)
0.9                                           # Biot coefficient
-1                                            # Added mass coefficient
-1                                            # Viscosity correction, real part
-1                                            # Viscosity correction, imaginary part
-1                                            # Stiffness parameter, not used
2                                             # Degree
2e-4                                          # Angular frequency (rad/s)
```

```@raw html
</details>
```

## Thin ocean with friction

**Why this check exists.** Friction in the liquid turns the energy of the tide into heat.
An error in the friction term would give a wrong tidal heat of a magma ocean.
No other program that we know has this friction term in a column of layers, so the check uses a formula.

**What it tests.** The planet is a rigid body with an ocean of constant density, 10 km or 50 km deep.
The friction slows the horizontal flow at a rate of 10⁻⁶, 10⁻⁴ or 10⁻³ per second (Rayleigh drag).
Both solvers compute the complex Love number at 3 frequencies from 3 × 10⁻⁵ to 3 × 10⁻⁴ rad/s and at the resonance of each ocean.

**How we know the right answer.** Equation 28 of [Farhat et al. (2025)](../reference/bibliography.md#Fluid-tides) gives the Love number of a thin ocean with this friction on a planet that does not rotate.
For a rigid body below the ocean it is

```math
k = -\frac{\xi\,\omega_0^2}{\omega(\omega - i\sigma_R) - (1-\xi)\,\omega_0^2}, \qquad \omega_0^2 = \frac{6 g H}{R^2}, \qquad \xi = \frac{3}{5}\frac{\rho}{\bar\rho} .
```

Here ``\omega`` is the frequency of the tide, ``\sigma_R`` the friction rate, ``H`` the depth of the ocean, ``g`` the gravity at the surface and ``R`` the radius of the planet.
Without the gravity of the moved liquid, the wave of degree 2 would have the frequency ``\omega_0``.
This gravity weakens the force that pulls the liquid back, so the resonance lies at ``\sqrt{1-\xi}\,\omega_0``.
The number ``\xi`` sets the size of this effect.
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
A small friction rate gives a high and narrow peak close to the resonance, and a large rate a low and wide one.
At 10⁻³ per second, the peak is at a much lower frequency than the resonance.
For a tide of constant strength, the heat also has the frequency as a factor, so its largest value stays at the resonance.
The right panel gives the relative error of the imaginary part for all 24 cases: squares are `fluid0d` and crosses `fluid1d-relax`.
Each dotted line is the limit for the solver with the same colour, and a point above it is a failed test.
A square at 10⁻¹⁷ has an error of 0.
The test also checks the real part, which the plot does not show.

**Known limit.** `fluid0d` uses this formula itself, so its check only shows that the code has no typing error in it.
`fluid1d-relax` solves the full equations, so its small error is a check of the friction term.
The formula has a rigid body and a thin ocean, and the test planet is only very stiff, so small differences remain.
The resonance of `fluid1d-relax` lies within 0.01 % of that of the formula.
At the lowest friction rate, the peak is so narrow that this small shift changes the real part by up to 3 % of the size of ``k``.

```@raw html
<details><summary>Test details</summary>
```

- Reference. [Farhat et al. (2025)](../reference/bibliography.md#Fluid-tides), equation 28, without a crust and without deformation of the mantle.
- Planet. Radius 6371 km, a rigid body with a density of 5500 kg/m³ and an ocean with 3000 kg/m³. For `fluid1d-relax`, the body has a shear modulus of 10¹⁶ Pa and a bulk modulus of 10¹⁸ Pa, and the ocean a bulk modulus of 10¹⁶ Pa. The body is split at 3000 km into a solid core and a mantle with the same values.
- Grid. Steps of 100 m to 1 km, with the ocean floor on a boundary of the grid. The depths are therefore not exactly 10 km and 50 km.
- Tolerance. For `fluid0d`, a relative difference of 10⁻¹² for the complex value and for the imaginary part. For `fluid1d-relax`, 10⁻³ for the imaginary part. The real part can be 0, so its limit for `fluid1d-relax` is a part of the size of ``k``: 10⁻³, and 3 × 10⁻² at the resonance with the lowest friction rate.
- Resonance. At the lowest friction rate, the real part of `fluid1d-relax` must change its sign between 0.9999 and 1.0001 times the resonance of the formula.
- Test id. `Thin ocean with friction against Farhat et al. (2025)`.
- Command. `julia --project=. test/test_fluid_references.jl`.
- Plot. `python test/fluid_plots.py`, which needs `proteus-mpl`.

```@raw html
</details>
```

## Limits of the comparison

No case has both friction in the ocean and melt in the pores of the rock below.
The checks cover the Love number, not the depth at which the heat is made.
`test/test_fluid1d_relax.jl` compares the heat of all layers with the work of the tide.
Both solvers treat a planet that does not rotate, so these checks say nothing about the effect of rotation on the ocean.
