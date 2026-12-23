# Melt flow in a porous layer

## What this page checks

A tide can force melt through the spaces between solid grains.
Friction then converts part of the tidal energy into heat.
We compare the tidal response with a second program and the permeability with 2 published laws.
Both checks use the same [layer inputs](../reference/melt.md) as the solvers.

## Tidal response of a buried porous layer

**Why this check exists.** Multiplication of the intrinsic melt density by the melt fraction counts that fraction twice in the mass flux.
This changes the gravitational response of the layer.

**What it tests.** A 50 km porous layer lies beneath a 20 km solid lid.
The grains have a density of 3300 kg/m³.
The melt has the same density or is 10 % or 20 % lighter.
The real part of the degree 2 tidal Love number measures the response in phase with the tide.
Its imaginary part measures the response out of phase.

**How we know the right answer.** [LNTools](https://doi.org/10.5281/zenodo.7804175) solves the same layered problem with separate grain and melt densities.
It retains the inertia of melt relative to grains, which Obliqua omits.
The lid seals the porous layer in both models.
See [Kamata (2023)](../reference/bibliography.md#Porous-tides) for the field equations.

**Why it matters.** The rate of tidal energy loss depends on the imaginary part.
A comparison of 2 heat estimates from the same model can miss an error in a shared density.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Largest relative error in each part of the Love number by mobility and melt density.](../assets/validation/porous.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Largest relative error in each part of the Love number by mobility and melt density.](../assets/validation/porous_dark.svg)

```@raw html
</div>
```

**How to read the plot.** Mobility is Darcy permeability divided by melt viscosity, in m²/(Pa s).
Each point gives the largest absolute relative error in percent at one mobility and melt density.
The panels separate the real and imaginary parts.
All points must lie below their limits.

```@raw html
<details><summary>Test details</summary>
```

- Reference. LNTools, tidal response, 72 models. The input generator is `test/data/lntools.py`.
- Tolerance. 0.5 % for the real part. 1 % for the imaginary part except at 0.01 m²/(Pa s), where the limit is 3 %.
- Test id. `Tidal Love number of a buried porous layer`.
- Command. `julia --project=. test/runtests.jl two_phase`.

```@raw html
</details>
```

## Permeability at low and intermediate melt fractions

**Why this check exists.** A law for the speed of melt gives too much flux if the entire area of rock is available for flow.
Only the pores carry melt.

**What it tests.** The melt volume fraction is ``φ`` and the grain radius is ``a`` in metres.
The test uses radii of 1 mm and 10 mm.
Darcy permeability must increase with melt fraction and scale with the square of the radius.

**How we know the right answer.** Equations 4.3 and 4.4 of [McKenzie (1984)](../reference/bibliography.md#Melt-transport) give the 2 laws.
At ``φ = 0.01`` the reference is ``a^2 φ^3/[1000(1-φ)^2]``.
At ``φ = 0.2`` it is ``a^2 φ^{5.5}/1.4``.
The model blends the laws smoothly.
The separate high melt limit ``2a^2 φ/9`` follows the SPIDER and Aragog convention.

**Why it matters.** Permeability controls how far a pressure difference drives melt in each tidal cycle.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Darcy permeability for two grain radii and reference values at three melt fractions.](../assets/validation/permeability.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Darcy permeability for two grain radii and reference values at three melt fractions.](../assets/validation/permeability_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The horizontal axis gives melt fraction and the vertical axis gives permeability in m².
The symbols mark the reference values and the lines show the model.
The differences at the reference points are too small to see on the logarithmic scale.

```@raw html
<details><summary>Test details</summary>
```

- Reference. McKenzie, page 727, equations 4.3 and 4.4. The fully molten limit tests the model convention.
- Tolerance. 0.3 % at 0.01 and 0.1 % at 0.2 and 1. Dry permeability must be zero.
- Test id. `Darcy permeability for grains of radius a`.
- Command. `julia --project=. test/runtests.jl two_phase`.

```@raw html
</details>
```
