# Rheology and tidal spectrum

## What this page checks

This page checks 2 inputs of every solver: the stiffness of rock at the frequency of the tide, and the strength of the tide at each frequency.
We compare the code with formulas from mechanics and from the geometry of an orbit.
An error here would give a wrong tidal heat in every solver at the same time, so a comparison between 2 solvers could not find it.
Each case says why it exists, what it tests, where the right answer comes from and how to read its plot.

## Viscoelastic laws

**Why this check exists.** Rock reacts like a spring to a fast force and like a thick liquid to a slow force.
A viscoelastic law describes the change between the two, and a wrong exponent or sign changes the heat by a large factor.

**What it tests.** The function `complex_modulus` gives the complex shear modulus of the [viscoelastic laws](../reference/rheology.md#Viscoelastic-laws).
Its real part is the stiffness, and its imaginary part gives the energy that the rock turns into heat.
The test has the laws of Maxwell, Andrade, Burgers, and Sundberg and Cooper at 41 frequencies over 10 powers of 10.

**How we know the right answer.** Each law is a set of springs and dampers.
Elements in a row have the same force, so their compliances (deformation per force) add up.
The test adds the compliances of the elements one by one, while the code uses the short formula of the law.
Table 1 of [Melini et al. (2022)](../reference/bibliography.md#Viscoelastic-tides) gives the Maxwell, Andrade and Burgers laws, and Table 2 of [Renaud and Henning (2018)](../reference/bibliography.md#Viscoelastic-laws) all 4.

**Why it matters.** The tidal heat of a planet is proportional to the imaginary part of its Love number, which follows from this modulus.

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

**How to read the plot.** The horizontal axis gives the frequency multiplied by the Maxwell time, which is the viscosity divided by the rigid modulus.
At 1 on this axis, the rock changes from a liquid (left) to a solid (right).
The left panel gives the imaginary part of the modulus divided by the rigid modulus.
Lines show the closed form and crosses the code; the colour gives the law.
The second peak of the Burgers law and of the Sundberg-Cooper law comes from an extra spring and damper with a shorter time.
The right panel gives the relative error of the complex modulus, with the same colours.
The dotted line is the largest limit of the test, and a point at 10⁻¹⁷ has an error of 0.

```@raw html
<details><summary>Test details</summary>
```

- Reference. Maxwell: ``\mu = \mu_0 s/(1+s)`` with ``s = i\omega\tau_M``. Andrade: the compliance has the extra term ``\Gamma(1+\alpha)\,s^{-\alpha}/\mu_0``, with ``\alpha = 0.3``.
- Burgers. A spring, a damper, and a spring and damper side by side with the modulus ``\mu_0/\Delta`` and the viscosity ``r\eta``, with ``\Delta = 0.5`` and ``r = 0.001``. The Sundberg-Cooper law has the Andrade term too.
- Tolerance. 10⁻¹³ for Maxwell and Andrade, and 10⁻¹² for the other 2, for the norm over all frequencies.
- Test id. `closed forms` in `test/test_rheology.jl`. Other tests in this file check the limits between the laws and that no law gives negative heat.
- Command. `julia --project=. test/runtests.jl unit`, which runs all unit tests.
- Plot. `python test/material_plots.py`, which needs `proteus-mpl`.

```@raw html
</details>
```

## Tidal spectrum of an eccentric orbit

**Why this check exists.** On an eccentric orbit, the distance to the star and the direction of the star change during each orbit.
The tide is then a sum of many waves with different frequencies, and the solver needs the strength of each wave.

**What it tests.** The Hansen numbers ``X_s`` give the strength of the wave with ``s`` periods per orbit.
The function `hansen_spectrum` calculates them from the position of the planet at equal steps in time.
The test has eccentricities from 0.05 to 0.99, for the waves around the axis with ``m = 0`` and ``m = 2``.

**How we know the right answer.** The sum of the squares of all Hansen numbers must equal the mean of ``(a/r)^6`` over 1 orbit, where ``r`` is the distance and ``a`` the semi-major axis.
This mean has the closed form ``(1 + 3e^2 + \frac{3}{8}e^4)/(1-e^2)^{9/2}`` for the eccentricity ``e``.
The sum does not depend on ``m``.
A second test calculates single numbers with an integral over another angle of the orbit, which does not need the solution of Kepler's equation.

**Why it matters.** At an eccentricity of 0.9, the mean of ``(a/r)^6`` is about 6000 times that of a circular orbit.
A spectrum that leaves out some waves gives too little heat.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Sum of the squared Hansen numbers against eccentricity from the closed form and from Obliqua, and the relative error.](../assets/validation/spectrum.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Sum of the squared Hansen numbers against eccentricity from the closed form and from Obliqua, and the relative error.](../assets/validation/spectrum_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The left panel gives the sum of the squared Hansen numbers against the eccentricity.
The line shows the closed form, squares the code for ``m = 0`` and crosses for ``m = 2``.
The right panel gives the relative error with the same symbols.
The dotted line is the limit of the test: a point above it is a failed test.

```@raw html
<details><summary>Test details</summary>
```

- Reference. The closed form of the mean of ``(a/r)^6`` over the mean anomaly. The integral over the eccentric anomaly uses the trapezoidal rule with 262144 points, for eccentricities of 0.6 and 0.95.
- Single numbers. ``X_0 = (1-e^2)^{-3/2}`` for ``m = 0`` and ``X_0 = 0`` for ``m = 2`` at every eccentricity, and series in ``e`` for ``s`` = 1, 2 and 3 at ``e`` = 0.02.
- Tolerance. 10⁻¹⁰ for the sum, and 10⁻¹² of the largest number for the integral.
- Test id. `spectrum against closed forms` and `spectrum against quadrature over the eccentric anomaly` in `test/test_hansen.jl`.
- Command. `julia --project=. test/runtests.jl unit`, which runs all unit tests.
- Plot. `python test/material_plots.py`, which needs `proteus-mpl`.

```@raw html
</details>
```

## Limits of the comparison

These checks show that the code solves the formulas of the laws.
They do not show which law describes the rock of a real planet.
