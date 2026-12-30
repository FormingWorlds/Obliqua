# Solid layers

### What this page checks

A tide bends the rock of a planet.
The Love number ``k`` gives the size of the gravity change that follows, compared with the tide itself.
Its real part is in phase with the tide, and its imaginary part gives the energy that the rock turns into heat.
We compare the Love numbers of 3 solvers with a closed formula and with 2 programs of other authors.
An error here would give a wrong orbit evolution and a wrong tidal heat.
The planets on this page have solid layers over a liquid or solid core, without melt.

### Uniform sphere

**Why this check exists.** A wrong factor in the gravity or in the elastic equations changes the Love number of every planet.
The uniform sphere is the one planet whose Love number has an exact formula.

**What it tests.** The sphere has a radius of 6000 km and a density of 5000 kg/m³, and it does not change its volume.
Its softness ``x`` is the effective rigidity ``\hat\mu``: the strength of the rock divided by the strength of its own gravity.
A small ``x`` is a nearly liquid sphere, and a large ``x`` is a stiff one.
The solvers are `solid1d` and `fluid1d-relax`, for degrees ``n`` = 2, 3 and 4.
A complex rigidity with a phase of 0, 0.3 and 1.2 rad covers elastic and lossy rock.

**How we know the right answer.** The tidal Love number is ``k_n = \frac{3}{2(n-1)} \frac{1}{1 + x}``, and the load Love number is ``k'_n = -\frac{1}{1 + x}``.
[Melini et al. (2022)](../reference/bibliography.md#Viscoelastic-tides) give these formulas in equations 29 to 31 and 38.

**Why it matters.** The formula holds for every softness, so the check covers the whole range from a liquid to a rigid planet.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Tidal Love number of a uniform sphere against its softness, and the largest relative error of 2 solvers.](../assets/validation/sphere.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Tidal Love number of a uniform sphere against its softness, and the largest relative error of 2 solvers.](../assets/validation/sphere_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The left panel gives the Love number of the elastic sphere against ``x``.
Lines show the formula, squares `solid1d` and crosses `fluid1d-relax`.
The right panel gives the largest relative error over all degrees and phases.
All points must lie below the dotted line.

```@raw html
<details><summary>Test details</summary>
```

- Reference. [Melini et al. (2022)](../reference/bibliography.md#Viscoelastic-tides), equations 29 to 31 and 38, with ``x = \frac{2n^2+4n+3}{n} \frac{\mu}{\rho g R}``.
- Cases. ``x`` = 10⁻⁴, 10⁻² and 1 for both solvers, 1000 for `solid1d` and 10 for `fluid1d-relax`. The test has the load Love number for `solid1d` only.
- Tolerance. 10⁻⁶ for the real part and for the imaginary part, or an absolute difference of 10⁻¹⁰ for the imaginary part.
- Relaxation solver. `test/test_obliqua.jl` compares `solid1d-relax` with the same formula, with a limit of 10⁻³ for the heat and for the real part of the load Love number. In a nearly liquid sphere its imaginary part has an absolute error of about 10⁻⁵, so the limit there is 10 %.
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
The bottom panels give the largest relative error at each period over all 12 combinations of rheology, degree and type.
Each dotted line is the limit of the solver with the same colour.

```@raw html
<details><summary>Test details</summary>
```

- Reference. 120 Love numbers of ALMA3, stored with 8 digits in `test/data/alma3.csv`. Commit `43cc702b28f17366f361d436f34adf6f5c84f97c` with 1 change: the gravitational constant in `src/alma.f90` is 6.6743 × 10⁻¹¹ as in Obliqua, not 6.674 × 10⁻¹¹.
- Planet. From the core up, outer radii of 3480, 5971 and 6371 km, densities of 10977, 4518 and 3300 kg/m³, mantle rigidities of 145 and 60 GPa and viscosities of 10¹⁹ and 10²⁰ Pa s.
- Laws. Andrade with an exponent of 0.3. Burgers with a ratio of the 2 rigidities of 2 (`Δ` = 0.5) and of the 2 viscosities of 0.02.
- Tolerance. `solid1d`: 10⁻⁶ for the real part and 10⁻⁵ for the imaginary part. `solid1d-relax` with steps of 100 m to 1 km: 10⁻³ and 5 × 10⁻³.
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
For the core without inertia, 4 states combine elastic or lossy rock with frequencies from 10⁻⁹ to 10⁻⁴ rad/s.
For the moving core, the frequencies go from 10⁻⁵ to 5 × 10⁻⁴ rad/s.
The core is a liquid without inertia, or a liquid that moves with the tide (`core = "inertial-liquid"`).
The solvers are `solid1d` and `solid1d-relax` for the first core, and `solid1d-relax` and `fluid1d-relax` for the second.

**How we know the right answer.** [LNTools](https://doi.org/10.5281/zenodo.7804175) solves the same equations on its own grid.
[Kamata (2023)](../reference/bibliography.md#Porous-tides) describes the program.

**Why it matters.** The inertia terms change ``k`` by up to 0.5 % at a period of 17 hours, and more at shorter ones.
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
Cases 1 to 32 have a core without inertia, and cases 33 to 46 have a moving core.
The left panel gives the relative error of the real part and the right panel that of the imaginary part.
Each dotted line is the limit of the solver with the same colour; `fluid1d-relax` has the limit of `solid1d-relax`.
The right panel leaves out 4 elastic cases without an imaginary part.

**Known limit.** With a moving core and a real compressibility of iron, LNTools finds no stable result for the slower tides.
Its result then changes with its own error limit, for some cases by more than 100 %.
The table has the 14 of 20 cases that change by less than 0.02 %.

```@raw html
<details><summary>Test details</summary>
```

- Reference. 46 Love numbers of LNTools, stored with 9 digits in `test/data/lntools_solid.csv`, with viscosities (Pa s) of the 3 mantle layers from the core up. The program is the one of the page [Melt flow in a porous layer](porous.md).
- Planet. The input file below gives the layers. The core has a bulk modulus of 800 GPa, or of 10⁶ GPa in 10 of the 14 cases with a moving core.
- Laws. Maxwell, and Andrade with an exponent of 0.3.
- Tolerance. 10⁻⁶ for `solid1d`, and 10⁻³ for `solid1d-relax` and `fluid1d-relax` with steps of 100 m to 1 km. Both parts have the same limit.
- Control. Without the inertia terms, the real part of `solid1d` must differ by more than 10⁻³ in 1 case.
- Test id. `Love numbers of a compressible planet with inertia against LNTools`.
- Command. `julia --project=. test/test_solid_references.jl`.
- Plot. `python test/solid_plots.py`, which needs `proteus-mpl`.

Each list in the file runs from the surface down.
The run `prog_vargrid.exe model.txt TOL=1e-6 MIN_GRID=2001 MAX_GRID=400001` gives `Re[k] = 3.49339846E-01` and `Im[k] = -8.61370028E-03`.
For the moving core, `cl_st` becomes `cl_dy`, with `TOL=1e-9` and `MIN_GRID=20001`.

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

### Limits of the comparison

These checks cover the Love numbers, not the heating profile.
ALMA3 and LNTools have no melt in these cases; [Melt flow in a porous layer](porous.md) has cases with melt.
