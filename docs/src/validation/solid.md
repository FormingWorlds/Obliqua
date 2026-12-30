# Solid layers

### What this page checks

A tide bends the rock of a planet, and the moved mass changes the gravity of the planet.
The tidal Love number ``k`` is this change divided by the tide itself.
The load Love number ``k'`` is the same ratio for a mass that lies on the surface, such as an ocean tide.
Both depend on the degree ``n``: degree 2 is a planet with 2 opposite bulges, and higher degrees have shorter waves.
The real part of ``k`` is in phase with the tide, and the imaginary part gives the energy that the rock turns into heat.
We compare the Love numbers of 3 solvers with a closed formula and with 2 programs of other authors, and the heat of each layer with one of them.
An error here would give a wrong orbit evolution and a wrong tidal heat.
The planets on this page have solid layers over a liquid or solid core, without melt.

### Uniform sphere

**Why this check exists.** A wrong factor in the gravity or in the elastic equations changes the Love number of every planet.
A uniform sphere has an exact formula, so no error of a second program enters the comparison.

**What it tests.** The sphere has a radius of 6000 km and a density of 5000 kg/m³, and it does not change its volume.
Its effective rigidity ``\hat\mu`` is the rigidity of the rock divided by a pressure from its own gravity.
The size ``x`` of this complex number is small for a nearly liquid sphere and large for a stiff one.
The solvers are `solid1d` and `fluid1d-relax`, for degrees ``n`` = 2, 3 and 4.
The phase ``φ`` of ``\hat\mu = x e^{iφ}`` is 0 for elastic rock, and 0.3 or 1.2 rad for rock that loses energy.

**How we know the right answer.** The tidal Love number is ``k_n = \frac{3}{2(n-1)} \frac{1}{1 + \hat\mu}``, and the load Love number is ``k'_n = -\frac{1}{1 + \hat\mu}``.
[Melini et al. (2022)](../reference/bibliography.md#Viscoelastic-tides) give these formulas in equations 29 to 31 and 38.

**Why it matters.** The formula holds for every rigidity, so the check covers nearly liquid and very stiff planets.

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

**How to read the plot.** The left panel gives the Love number of the elastic sphere against ``x``.
Lines show the formula, squares `solid1d` and crosses `fluid1d-relax`.
The right panel gives the largest relative error over all degrees and phases, with the same symbols.
The dotted line is the limit of the test: a point above it is a failed test.

```@raw html
<details><summary>Test details</summary>
```

- Reference. [Melini et al. (2022)](../reference/bibliography.md#Viscoelastic-tides), equations 29 to 31 and 38, with ``\hat\mu = \frac{2n^2+4n+3}{n} \frac{\mu}{\rho g R}``.
- Cases. ``x`` = 10⁻⁴, 10⁻² and 1 for both solvers, 1000 for `solid1d` and 10 for `fluid1d-relax`. The test has the load Love number for `solid1d` only.
- Tolerance. 2 × 10⁻⁶ for the real part and for the imaginary part. The imaginary part of the elastic sphere is 0, with an absolute limit of 10⁻¹⁰.
- Relaxation solver. The testset `Analytical limit (homogeneous sphere)` in `test/test_obliqua.jl` compares `solid1d-relax` and the other solid solvers with `solid0d`, which uses this formula for degree 2. The limits are 10⁻³ for the heat and the real parts, and 5 × 10⁻³ for the imaginary parts. An absolute difference of 10⁻⁴ (tide) or 10⁻⁵ (load) also passes for the imaginary part, because the sphere is nearly liquid at the lowest frequencies and the imaginary part is small there.
- Test id. `Uniform incompressible sphere against the closed form`.
- Command. `julia --project=. test/test_solid_references.jl`.
- Plot. `python test/solid_plots.py`, which needs `proteus-mpl`.

```@raw html
</details>
```

### Layered planet at periods from 30 seconds to 100 000 years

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

**How to read the plot.** The top panels show the degree 2 tidal Love number: the real part on the left and minus the imaginary part on the right.
Circles are ALMA3 and lines are `solid1d`; the colour gives the rheology.
A circle off its line is an error.
The bottom panels give the largest relative error at each period over all 12 combinations of rheology, degree and type.
Each dotted line is the limit of the solver with the same colour: a point above it is a failed test.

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

### Compressible planet with inertia

**Why this check exists.** Rock changes its volume under pressure, and at short periods its inertia adds to the forces.
Neither effect is in the 2 checks above.

**What it tests.** The planet has a liquid core and 3 mantle layers that can change their volume.
The core is a liquid without inertia, or a liquid that moves with the tide (`core = "inertial-liquid"`).
Cases 1 to 32 have the core without inertia, and give the tidal and the load Love number for degrees 2 and 3.
They have the Maxwell or the Andrade law and 4 choices of viscosity and frequency, from 10⁻⁹ to 10⁻⁴ rad/s.
Cases 33 to 46 have the moving core, the Maxwell law and the tide only, with frequencies from 10⁻⁵ to 5 × 10⁻⁴ rad/s.
The solvers are `solid1d` and `solid1d-relax` for the first core, and `solid1d-relax` and `fluid1d-relax` for the second.

**How we know the right answer.** [LNTools](https://doi.org/10.5281/zenodo.7804175) solves the same equations on its own grid.
[Kamata (2023)](../reference/bibliography.md#Porous-tides) describes the program.

**Why it matters.** At a period of 17 hours, the inertia terms change the real part of ``k`` by up to 0.2 % and the imaginary part by up to 0.5 %.
They change ``k`` more at shorter periods.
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

**How to read the plot.** The horizontal axis counts the 46 Love numbers in the order of the table.
The left panel gives the relative error of the real part and the right panel that of the imaginary part.
Squares are `solid1d`, crosses `solid1d-relax` and circles `fluid1d-relax`.
Each dotted line is a limit of the test: 10⁻⁶ for `solid1d` and 10⁻³ for the other 2 solvers.
A point above its limit is a failed test.
The right panel leaves out 4 elastic cases without an imaginary part.

**Known limit.** With a moving core and a real compressibility of iron, LNTools finds no stable result for the slower tides.
Its result then depends on its own error limit.
We ran 20 cases with a moving core, and the table has the 14 that are stable.
The 6 others have a core bulk modulus of 800 GPa at 10⁻⁵, 5 × 10⁻⁵ and 10⁻⁴ rad/s.

```@raw html
<details><summary>Test details</summary>
```

- Reference. 46 Love numbers of LNTools, stored with 9 digits in `test/data/lntools_solid.csv`, with viscosities (Pa s) of the 3 mantle layers from the core up. The program is the one of the page [Melt flow in a porous layer](porous.md).
- Planet. The input file below gives the layers. The core has a bulk modulus of 800 GPa, or of 10⁶ GPa in 10 of the 14 cases with a moving core.
- Laws. Maxwell, and Andrade with an exponent of 0.3.
- Tolerance. 10⁻⁶ for `solid1d`, and 10⁻³ for `solid1d-relax` and `fluid1d-relax` with steps of 100 m to 1 km. Both parts have the same limit, and an absolute difference of 10⁻¹⁴ also passes for the imaginary part.
- Stability of LNTools. Between its error limits of 10⁻⁶ and 10⁻⁹, the 14 cases with a moving core in the table change by at most 0.021 %. In each of the 6 others, one of the 2 parts changes by 2 % or more, and in the worst case by a factor of 120.
- Control. Without the inertia terms, both parts of `solid1d` must differ by more than 10⁻³ in 1 case.
- Test id. `Love numbers of a compressible planet with inertia against LNTools`.
- Command. `julia --project=. test/test_solid_references.jl`.
- Plot. `python test/solid_plots.py`, which needs `proteus-mpl`.

Each list in the file runs from the surface down.
The run `prog_vargrid.exe model.txt TOL=1e-6 MIN_GRID=2001 MAX_GRID=400001` gives `Re[k] = 3.49339846E-01` and `Im[k] = -8.61370028E-03`.
For the moving core, `cl_st` becomes `cl_dy`, with `TOL=1e-9` and `MIN_GRID=20001`.
With a core bulk modulus of `1e6` this gives `Re[k] = 3.49658066E-01` and `Im[k] = -8.62760384E-03`.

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

### Heat in each layer

**Why this check exists.** The Love number gives the total heat, but not the depth at which it appears.
A solver can have the right Love number and still put the heat in the wrong layer.

**What it tests.** The planet is the one of the check above, with the core without inertia and degree 2.
Its 3 mantle layers have very different viscosities, so their shares of the heat differ by up to a factor of 8000.
Cases 1 to 3 have the Maxwell law and cases 4 to 6 the Andrade law, at 10⁻⁴, 10⁻⁶ and 10⁻⁹ rad/s.
The solvers are `solid1d`, `solid1d-relax` and `fluid1d-relax`.

**How we know the right answer.** LNTools gives the heat of each layer from its own solution.
A second condition needs no other program: the heat of all layers must equal the work of the tide, which follows from the imaginary part of ``k``.
[Kamata (2023)](../reference/bibliography.md#Porous-tides) gives this law in equation 179.

**Why it matters.** The depth of the heat decides which layer melts first.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Share of 3 layers in the tidal work for 6 cases, and the relative errors of 3 solvers with the limits.](../assets/validation/heating.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Share of 3 layers in the tidal work for 6 cases, and the relative errors of 3 solvers with the limits.](../assets/validation/heating_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The left panel gives the share of each layer in the work of the tide, on a logarithmic axis.
Each short line is LNTools and the cross on it is `solid1d-relax`.
The right panel gives the relative errors: open symbols and crosses for the worst layer, faint symbols with a dotted line for the sum of the layers.
A layer must stay below the dashed line and a sum below the dotted grey line.

**Known limit.** The heat of `solid1d-relax` can differ from the work of its own Love number when a planet has many thin layers.
We measured it on a rock mantle of 98 layers of 29 km, with a soft layer at the core, at 1.2 × 10⁻⁶ rad/s.
With the default steps of 300 m to 3 km, the imaginary part of ``k`` is 2.0 % too small, while the total heat is right within 0.2 %.
The error of ``k`` falls to 0.7 % with steps of 100 m to 1 km, and to 0.2 % with 30 m to 300 m.
With `enforce_ec = true` the heat is scaled to the work, so it takes over the error of ``k``.
`solid1d` with 1000 sublayers has no such difference: its heat and its work agree within 0.02 %.

```@raw html
<details><summary>Test details</summary>
```

- Reference. The share of each layer in the work, from LNTools, stored with 9 digits in `test/data/lntools_heat.csv`. The columns give the law, the frequency and the viscosities (Pa s) of the 3 layers from the core up.
- Planet. The input file of the check above, with the core `cl_st`, a tide of degree 2 and `TOL=1e-6`.
- Tolerance. 1 % for each layer and 0.1 % for the sum, with 2000 sublayers for `solid1d` and steps of 100 m to 1 km for the other 2 solvers.
- Test id. `Heating of each layer against LNTools`.
- Command. `julia --project=. test/test_solid_references.jl`.
- Plot. `python test/solid_plots.py`, which needs `proteus-mpl`.

```@raw html
</details>
```

### Limits of the comparison

These checks cover 1 depth profile of the heat, not the pattern of the heat over the surface.
ALMA3 and LNTools have no melt in these cases; [Melt flow in a porous layer](porous.md) has cases with melt.
