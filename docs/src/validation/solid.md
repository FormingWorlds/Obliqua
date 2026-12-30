# Solid layers

## What this page checks

This page checks how a planet with solid layers and no melt deforms under a tide or a surface load.
We compare the Love numbers of 3 solvers with a closed formula and with 2 programs of other authors.
An error here would give a wrong orbit evolution and a wrong tidal heat.
The cases go from a uniform sphere to a layered planet, and then to a compressible planet with inertia.
Each case says why it exists, what it tests, where the right answer comes from and how to read its plot.

## Love numbers and solvers

A tide bends the rock of a planet, and the moved mass has its own gravitational potential.
The tidal Love number ``k`` is this new potential at the surface divided by the potential of the tide.
The load Love number ``k'`` is the same ratio for a mass that lies on the surface, such as an ocean tide.
The potential of the load itself does not count in ``k'``.
Both depend on the degree ``n``: degree 2 is a planet with 2 opposite bulges, and higher degrees have shorter waves.
The real part of ``k`` is in phase with the tide, and the imaginary part gives the energy that the rock turns into heat.

The 3 solvers are:

- [`solid1d`](../reference/solid/solid1d.md) steps through the layers from the core to the surface (shooting method).
- [`solid1d-relax`](../reference/solid/solid1d_relax.md) solves the same equations on all grid points at once (relaxation method).
- [`fluid1d-relax`](../reference/solid/fluid1d_relax.md) solves the whole interior as 1 column, which can also have liquid layers.

## Uniform sphere

**Why this check exists.** A wrong factor in the gravity or in the elastic equations changes the Love number of every planet.
A uniform sphere has an exact formula, so no error of a second program enters the comparison.

**What it tests.** The sphere has a radius of 6000 km and a density of 5000 kg/m³, and it does not change its volume.
Its effective rigidity ``\hat\mu`` is the rigidity of the rock divided by a pressure from its own gravity.
The size ``x`` of this complex number is small for a nearly liquid sphere and large for a stiff one.
Its phase is 0 for elastic rock, and 0.3 or 1.2 rad for rock that loses energy.
The solvers `solid1d` and `fluid1d-relax` compute degrees ``n`` = 2, 3 and 4.
The test has the tidal Love number for both, and the load Love number for `solid1d` only.

**How we know the right answer.** The tidal Love number is ``k_n = \frac{3}{2(n-1)} \frac{1}{1 + \hat\mu}``, and the load Love number is ``k'_n = -\frac{1}{1 + \hat\mu}``.
Here ``\hat\mu = \frac{2n^2+4n+3}{n} \frac{\mu}{\rho g R}``, with the rigidity ``\mu`` of the rock, the density ``\rho``, the gravity ``g`` at the surface and the radius ``R``.
The first formula is equation 3 of [Efroimsky (2012)](../reference/bibliography.md#Viscoelastic-tides).
The second follows from it: ``k'_n = k_n - h_n``, where ``h_n = \frac{2n+1}{3} k_n`` is the tidal Love number of the radial displacement of this sphere.
Both hold for every rigidity, so the check covers nearly liquid and very stiff planets.

**Why it matters.** The Love number sets how fast the orbit of a moon or a planet changes, for a soft body and for a stiff one.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Tidal Love number of a uniform sphere against its effective rigidity, and the largest relative error of 2 solvers.](../assets/validation/sphere.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Tidal Love number of a uniform sphere against its effective rigidity, and the largest relative error of 2 solvers.](../assets/validation/sphere_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The left panel gives the tidal Love number of the elastic sphere against ``x``; both have no unit.
Lines show the formula, squares `solid1d` and crosses `fluid1d-relax`; the colour gives the degree.
The right panel gives the largest relative error over all degrees and phases at each ``x``.
There green marks the real part and blue the imaginary part.
The dotted line is the limit of the test: a point above it is a failed test.
The blue points leave out the elastic sphere, whose imaginary part is 0.
The load Love number has the same limit and is not drawn.

**Known limit.** The grid of `solid1d-relax` is too coarse for a nearly liquid sphere, whose imaginary part is small.
At degree 2 and steps of 100 m to 1 km, the absolute error of the imaginary part reaches 4 × 10⁻⁵, near ``x`` = 3 × 10⁻⁵.
At the default steps of 300 m to 3 km it reaches 1.1 × 10⁻⁴, near ``x`` = 10⁻⁴.
For ``x`` up to 3 × 10⁻⁵, and at the default steps up to 10⁻⁴, the error can therefore be larger than the imaginary part itself.
For ``x`` of 10⁻³ or more it is below 0.03 % of the imaginary part at steps of 100 m to 1 km, and below 0.3 % at the default steps.

```@raw html
<details><summary>Test details</summary>
```

- Reference. [Efroimsky (2012)](../reference/bibliography.md#Viscoelastic-tides), equation 3, for an elastic sphere. A complex rigidity gives the formula for rock that loses energy. [Melini et al. (2022)](../reference/bibliography.md#Viscoelastic-tides) print this form for degree 2 and the Maxwell law in equations 29 to 31.
- Cases. ``x`` = 10⁻⁴, 10⁻², 1 and 1000. The frequency is 10⁻⁴ rad/s, without the inertia terms.
- Tolerance. 2 × 10⁻⁶ for the real part and for the imaginary part. The imaginary part of the elastic sphere is 0, with an absolute limit of 10⁻¹⁰.
- Relaxation solver. The testset `Analytical limit (homogeneous sphere)` in `test/test_obliqua.jl` compares `solid1d-relax` and the other solid solvers with `solid0d`, which uses this formula for degree 2. The limits are 10⁻³ for the heat and the real parts, and 5 × 10⁻³ for the imaginary parts. At the lowest frequency, 2 × 10⁻¹⁵ rad/s, the sphere is nearly liquid and the size of the tidal imaginary part is only 0.0015, so its limit is 5 × 10⁻² there. Command: `julia --project=. test/runtests.jl obliqua`.
- Test id. `Uniform incompressible sphere against the closed form`.
- Command. `julia --project=. test/test_solid_references.jl`.
- Plot. `python test/solid_plots.py`, which needs `proteus-mpl`.

```@raw html
</details>
```

## Layered planet at periods from 30 seconds to 100 000 years

**Why this check exists.** Rock reacts like a spring to a fast tide and like a thick liquid to a slow load.
A wrong rheology or a wrong condition between 2 layers shows only at some periods.

**What it tests.** The planet has a liquid core and 2 mantle layers with different density, rigidity and viscosity.
It does not change its volume, and the inertia of the rock is left out.
We compute the tidal and the load Love number for degrees 2 and 3 at 10 periods.
The mantle follows the Maxwell, the Andrade or the Burgers law, see [rheology](../reference/rheology.md).
The solvers are `solid1d` and `solid1d-relax`.

**How we know the right answer.** [ALMA3](https://github.com/danielemelini/ALMA3) solves the same planet with a different method: it multiplies analytical matrices of each layer with 128 digits.
[Melini et al. (2022)](../reference/bibliography.md#Viscoelastic-tides) describe the program.

**Why it matters.** The period of the tide changes by many orders of magnitude while an orbit evolves.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Love number of a layered planet from Obliqua and ALMA3 against the period, and the largest relative error.](../assets/validation/alma3.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Love number of a layered planet from Obliqua and ALMA3 against the period, and the largest relative error.](../assets/validation/alma3_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The top panels show the degree 2 tidal Love number against the period in kyr (1000 years).
The real part is on the left and minus the imaginary part on the right.
Circles are ALMA3 and lines are `solid1d`; the colour gives the rheology.
The bottom panels give the largest relative error at each period over all 12 combinations of rheology, degree, and tide or load.
Squares are `solid1d` and crosses `solid1d-relax`, and each dotted line is the limit of the solver with the same colour.
A point above its limit is a failed test; the limits are too small to see in the top panels.

```@raw html
<details><summary>Test details</summary>
```

- Reference. 120 Love numbers of ALMA3, stored with 8 digits in `test/data/alma3.csv`. Commit `43cc702b28f17366f361d436f34adf6f5c84f97c` with 1 change: the gravitational constant in `src/alma.f90` is 6.6743 × 10⁻¹¹ as in Obliqua, not 6.674 × 10⁻¹¹.
- Planet. From the core up, outer radii of 3480, 5971 and 6371 km, densities of 10977, 4518 and 3300 kg/m³, mantle rigidities of 145 and 60 GPa and viscosities of 10¹⁹ and 10²⁰ Pa s.
- Laws. Andrade with an exponent of 0.3. Burgers with a ratio of the 2 rigidities of 2 (`Δ` = 0.5) and of the 2 viscosities of 0.02.
- Tolerance. `solid1d`: 10⁻⁶ for the real part and 10⁻⁵ for the imaginary part. `solid1d-relax` with steps of 100 m to 1 km: 10⁻³ and 5 × 10⁻³. An absolute difference of 10⁻¹⁴ also passes for the imaginary part.
- Test id. `Love numbers of a layered planet against ALMA3`.
- Command. `julia --project=. test/test_solid_references.jl`.
- Plot. `python test/solid_plots.py`, which needs `proteus-mpl`.

To calculate the values for the Maxwell law, degree 2 and the tide again, save the first block as `MODELS/m.dat` and the second as `c.dat`, and run `alma.exe c.dat`.
For the other laws, replace `maxwell` by `andrade 0.3 1.0` or `burgers 2.0 0.02`.

```text
 6.371e6 3300 0.60e11 1e20 maxwell
 5.971e6 4518 1.45e11 1e19 maxwell
 3480e3 10977. 0.e11 0.e21 fluid
```

```text
128            # Number of digits
8              # Order of the inversion
Tidal          # Or Loading
2              # First degree
2              # Last degree
1              # Step of the degree
log            # Scale of the periods
9              # Number of periods minus 1
-9 2           # Range of log10(period in kyr)
step           # Not used for complex Love numbers
1.0            # Not used
3              # Number of layers with the core
MODELS/m.dat
alma.log
Complex
ln_vs_t
h.dat
l.dat
k.dat
```

```@raw html
</details>
```

## Compressible planet with inertia

**Why this check exists.** Rock changes its volume under pressure, and at short periods its inertia adds to the forces.
Neither effect is in the 2 checks above.

**What it tests.** The planet has a liquid core and 3 mantle layers that can change their volume.
The core is a liquid: a static core has no inertia, and a moving core follows the tide (`core = "inertial-liquid"`).
Each of the 46 cases is 1 Love number of degree 2 or 3:

| Cases | Core | Love number | Rheology | Frequency (rad/s) |
|---|---|---|---|---|
| 1 to 16 | Static | Tide and load | Maxwell | 10⁻⁹ to 10⁻⁴ |
| 17 to 32 | Static | Tide and load | Andrade | 10⁻⁹ to 10⁻⁴ |
| 33 to 46 | Moving | Tide | Maxwell | 10⁻⁵ to 5 × 10⁻⁴ |

Cases 1 to 4 have viscosities of 10³⁰ Pa s, so they are practically elastic.
`solid1d` and `solid1d-relax` compute all cases.
`fluid1d-relax` takes a moving core where it can, so it computes cases 33 to 46 only.

**How we know the right answer.** [LNTools](https://doi.org/10.5281/zenodo.7804175) solves the same equations on its own grid.
[Kamata (2023)](../reference/bibliography.md#Porous-tides) describes the program.

**Why it matters.** At a period of 17 hours, the inertia of the mantle changes the real part of the tidal ``k`` of cases 1 to 32 by up to about 0.2 % and the imaginary part by up to about 0.4 %.
The change is larger at shorter periods.
Close-in planets have such periods.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Relative error of 46 Love numbers from 3 solvers against LNTools, with the limits.](../assets/validation/lntools_solid.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Relative error of 46 Love numbers from 3 solvers against LNTools, with the limits.](../assets/validation/lntools_solid_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The horizontal axis gives the case number, which is the row in `test/data/lntools_solid.csv`.
The left panel gives the relative error of the real part and the right panel that of the imaginary part.
Squares are `solid1d`, crosses `solid1d-relax` and circles `fluid1d-relax`.
Each dotted line is a limit of the test, and a point above its limit is a failed test.
The relaxation solvers have the limit 10⁻³, and `solid1d` has 10⁻⁶ except in cases 37 and 38, where it has 3 × 10⁻⁵.
The right panel leaves out cases 1 to 4, whose imaginary part is below 10⁻¹⁴.

**Known limit.** With a moving core, LNTools is less exact for slower tides.
The difference from `solid1d` therefore grows from case 46 to case 37, as the frequency falls.
With a bulk modulus of 800 GPa, a real compressibility of iron, the result for the slower tides depends on the error limit of LNTools.
We ran 20 cases with a moving core, and the table has the 14 that are stable.
The 6 others have a core bulk modulus of 800 GPa at 10⁻⁵, 5 × 10⁻⁵ and 10⁻⁴ rad/s.
At these 3 frequencies, the moving core is checked only with a nearly incompressible core of 10⁶ GPa.

```@raw html
<details><summary>Test details</summary>
```

- Reference. 46 Love numbers of LNTools, stored with 9 digits in `test/data/lntools_solid.csv`, with viscosities (Pa s) of the 3 mantle layers from the core up. The program is the one of the page [Melt flow in a porous layer](porous.md).
- Planet. From the core up, outer radii of 3480, 5000, 5971 and 6371 km and densities of 10977, 5000, 4500 and 3300 kg/m³. The mantle layers have rigidities of 200, 140 and 60 GPa and bulk moduli of 450, 300 and 130 GPa. The core has a bulk modulus of 800 GPa, or of 10⁶ GPa in 10 of the 14 cases with a moving core.
- Laws. Maxwell, and Andrade with an exponent of 0.3.
- Tolerance. 10⁻⁶ for `solid1d` (3 × 10⁻⁵ at 10⁻⁵ rad/s with the moving core), and 10⁻³ for `solid1d-relax` and `fluid1d-relax` with steps of 100 m to 1 km. Both parts have the same limit, and an absolute difference of 10⁻¹⁴ also passes for the imaginary part.
- Stability of LNTools. Between its error limits of 10⁻⁶ and 10⁻⁹, the 14 cases with a moving core in the table change by at most 0.021 %. In each of the 6 others, one of the 2 parts changes by 2 % or more, and in the worst case by a factor of about 120.
- Control. Without the inertia terms, both parts of `solid1d` must differ by more than 10⁻³ in 1 case. With a static core in place of the moving one, the real part of case 35 must differ by more than 1 %.
- Test id. `Love numbers of a compressible planet with inertia against LNTools`.
- Command. `julia --project=. test/test_solid_references.jl`.
- Plot. `python test/solid_plots.py`, which needs `proteus-mpl`.

Save the block below as `model.txt`; each list in the file runs from the surface down.
The run `prog_vargrid.exe model.txt TOL=1e-6 MIN_GRID=2001 MAX_GRID=400001` gives `Re[k] = 3.49339846E-01` and `Im[k] = -8.61370028E-03`.
For the moving core, `cl_st` becomes `cl_dy`, with `TOL=1e-9` and `MIN_GRID=20001`.
With a core bulk modulus of 10⁶ GPa (`1e6` in the file) this gives `Re[k] = 3.49658066E-01` and `Im[k] = -8.62760384E-03`.

```text
4                               # Number of layers
6371, 5971, 5000, 3480          # Outer radius (km)
cv, cv, cv, cl_st               # Viscoelastic mantle, static liquid
3300, 4500, 5000, 10977         # Density (kg/m3)
60, 140, 200, 0                 # Shear modulus (GPa)
130, 300, 450, 800              # Bulk modulus (GPa)
1e18, 1e16, 1e17, 0             # Viscosity (Pa s)
2                               # Degree
1e-4                            # Angular frequency (rad/s)
```

```@raw html
</details>
```

## Limits of the comparison

These checks cover the Love numbers, not the heating profile.
ALMA3 and LNTools have no melt in these cases; [Melt flow in a porous layer](porous.md) has cases with melt.
