# Rheology and tidal spectrum

## What this page checks

This page checks 2 inputs of the solvers: the stiffness of rock at the frequency of the tide, and the strength of the tide at each frequency.
We compare the code with formulas from mechanics and from the geometry of an orbit.
An error here would give a wrong tidal heat in all solvers that use the input, so a comparison between 2 solvers could not find it.
Each case says why it exists, what it tests, where the right answer comes from and how to read its plot.

## Viscoelastic laws

**Why this check exists.** Rock reacts like a spring to a fast force and like a thick liquid to a slow force.
A viscoelastic law describes the change between the two, and a wrong exponent or sign changes the heat by a large factor.

**What it tests.** The function `complex_modulus` gives the complex shear modulus of the [viscoelastic laws](../reference/rheology.md#Viscoelastic-laws).
Its real part is the stiffness, and its imaginary part gives the energy that the rock turns into heat.
The test has the laws of Maxwell, Andrade, Burgers, and Sundberg and Cooper at 41 frequencies over 10 powers of 10.
The Burgers and the Sundberg-Cooper law have an extra spring and damper with a shorter time, which gives a second peak.

**How we know the right answer.** Each law is a set of springs and dampers.
Elements in a row have the same force, so their compliances (deformation per force) add up.
The test adds the compliances of the elements one by one.
The code uses 1 short formula for the Maxwell law, 1 for the Andrade law and a sum of ratios for the other 2.
Table 1 of [Melini et al. (2022)](../reference/bibliography.md#Viscoelastic-tides) gives the Maxwell, Andrade and Burgers laws, and Table 2 of [Renaud and Henning (2018)](../reference/bibliography.md#Viscoelastic-laws) all 4.

**Why it matters.** The tidal heat of a planet is proportional to the imaginary part of its tidal Love number, which follows from this modulus.
The page [Magma ocean](fluid.md) explains the Love number.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Imaginary part of the shear modulus against frequency for 4 viscoelastic laws, and the relative errors.](../assets/validation/rheology.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Imaginary part of the shear modulus against frequency for 4 viscoelastic laws, and the relative errors.](../assets/validation/rheology_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The horizontal axis gives the frequency multiplied by the Maxwell time, which is the viscosity divided by the rigid modulus (the shear modulus under a very fast force).
Left of about 1 on this axis the rock is mostly a liquid, and right of it mostly a solid.
The two parts of the modulus are equal at 1 for the Maxwell law, and between 0.5 and 0.7 for the other laws.
The left panel gives the imaginary part of the modulus divided by the rigid modulus.
Lines show the sum of the compliances and crosses the code; the colour gives the law.
The right panel gives the largest relative error of the 4 laws at each frequency.
The dotted line is the limit of the test: a point above it is a failed test.

```@raw html
<details><summary>Test details</summary>
```

- Symbols. ``\mu_0`` is the rigid modulus, ``\eta`` the viscosity, ``\omega`` the frequency, ``\tau_M = \eta/\mu_0`` the Maxwell time and ``\Gamma`` the gamma function. The complex modulus is 1 divided by the compliance.
- Maxwell. The compliance is ``\frac{1}{\mu_0} + \frac{1}{i\omega\eta}``.
- Andrade. The Maxwell law with the extra term ``\frac{\Gamma(1+\alpha)}{\mu_0}(i\omega\tau_M)^{-\alpha}``. The exponent ``\alpha`` is 0.2, 0.3 and 0.4, and the plot has 0.3.
- Burgers. The Maxwell law with the extra term ``1/(\mu_0/\Delta + i\omega r\eta)``, a spring and a damper side by side, with ``\Delta = 0.5`` and ``r = 0.001``. The Sundberg-Cooper law has the Andrade term too.
- Tolerance. A relative difference of 10⁻¹² for the real part and for the imaginary part at each frequency.
- Test id. `Viscoelastic laws against the sum of compliances`. Tests in `test/test_rheology.jl` check the limits between the laws and that no law gives negative heat.
- Command. `julia --project=. test/test_rheology_laws.jl`.
- Plot. `python test/material_plots.py`, which needs `proteus-mpl`.

```@raw html
</details>
```

## Tidal spectrum of an eccentric orbit

**Why this check exists.** On an eccentric orbit, the distance to the star and the direction of the star change during each orbit.
The tide is then a sum of many waves with different frequencies, and the solver needs the strength of each wave.

**What it tests.** The Hansen coefficient ``X_k`` gives the strength of the tidal wave with ``k`` periods per orbit.
The function `hansen_spectrum` calculates the coefficients from the position of the planet at equal steps in time.
The test has the tide of degree 2 with the orders ``m = 0`` and ``m = 2``, which is the number of bulges around the equator.
The eccentricities go from 0.05 to 0.99.
The page [Tidal potentials](../reference/tidal-potentials.md) shows where the coefficients enter.

**How we know the right answer.** The sum of the squares of all Hansen coefficients must equal the mean of ``(a/r)^6`` over 1 orbit, where ``r`` is the distance and ``a`` the semi-major axis.
This mean has the closed form ``(1 + 3e^2 + \frac{3}{8}e^4)/(1-e^2)^{9/2}`` for the eccentricity ``e``.
The sum does not depend on ``m``.
A second test calculates single coefficients with an integral over another angle of the orbit, which does not need the solution of Kepler's equation.

**Why it matters.** The heat of each wave is proportional to the square of its coefficient.
It also depends on the frequency of the wave as the rotating planet sees it, and on the Love number at this frequency.
At an eccentricity of 0.9, the sum of the squares is about 6500 times that of a circular orbit.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Sum of the squared Hansen coefficients against eccentricity from the closed form and from Obliqua, and the relative error.](../assets/validation/spectrum.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Sum of the squared Hansen coefficients against eccentricity from the closed form and from Obliqua, and the relative error.](../assets/validation/spectrum_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The left panel gives the sum of the squared Hansen coefficients against the eccentricity.
The line shows the closed form, squares the code for ``m = 0`` and crosses for ``m = 2``.
The right panel gives the relative error with the same symbols.
The dotted line is the limit of the test: a point above it is a failed test.

```@raw html
<details><summary>Test details</summary>
```

- Reference. The closed form of the mean of ``(a/r)^6`` over the mean anomaly. The integral over the eccentric anomaly uses the trapezoidal rule with 262144 points, for eccentricities of 0.6 and 0.95.
- Single coefficients. ``X_0 = (1-e^2)^{-3/2}`` for ``m = 0`` and ``X_0 = 0`` for ``m = 2`` at every eccentricity, and ``X_3 = X_{-3}`` for ``m = 0``. For ``m = 2`` at ``e`` = 0.02, series in ``e`` for ``k`` = 1, 2 and 3.
- Tolerance. A relative difference of 10⁻¹⁰ for the sum. For the integral, 10⁻¹² of the largest coefficient, for 9 values of ``k`` and both orders. For ``X_0``, 10⁻¹⁰, for ``X_3``, 10⁻⁹, and for the series an absolute difference of 10⁻⁹ (``k`` = 1 and 2) or 10⁻⁷ (``k`` = 3).
- Test id. `spectrum against closed forms` and `spectrum against quadrature over the eccentric anomaly` in `test/test_hansen.jl`.
- Command. `julia --project=. test/test_hansen.jl`.
- Plot. `python test/material_plots.py`, which needs `proteus-mpl`.

```@raw html
</details>
```

## Limits of the comparison

These checks show that the code solves the formulas of the laws.
They do not show which law describes the rock of a real planet.
The spectrum case checks the full spectrum, but a run keeps only a range of waves.
The test `mode selection by spectral weight` in `test/test_hansen.jl` checks how the code chooses this range.
