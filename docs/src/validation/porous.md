# Melt flow in a porous layer

### What this page checks

A tide can force melt through the spaces between solid grains.
Friction then converts part of the tidal energy into heat.
We compare the tidal response with a second program and the permeability with 2 published laws.
An error here would give a wrong Love number and a wrong heating profile.
Both checks use the same [layer inputs](../reference/rheology.md#Two-phase-layers) as the solvers.

### Tidal response of a buried porous layer

**Why this check exists.** In a porous layer the melt flows relative to the grains.
That flow carries melt mass, which changes the gravity of the layer, and its friction turns tidal energy into heat.
Both depend on the melt density, the porosity and the mobility.
Two Obliqua solvers that shared an error in these terms would still agree with each other, so the check needs an independent code.

**What it tests.** The relaxation solver `solid1d-mush-relax` and the whole-column solver `fluid1d-relax` compute the response of a buried layer.
A 50 km porous layer lies beneath a 20 km solid lid.
The grains have a density of 3300 kg/m³.
The melt has the same density or is 10 % or 20 % lighter.
The real part of the degree 2 tidal Love number measures the response in phase with the tide.
Its imaginary part measures the response out of phase.

**How we know the right answer.** [LNTools](https://doi.org/10.5281/zenodo.7804175) solves the same layered problem with separate grain and melt densities.
It retains the inertia of melt relative to grains, which Obliqua omits.
That inertia compared with the Darcy friction is of order ``\omega k \rho_l/(\eta_l \phi)``, with ``\omega`` the forcing frequency and ``k/\eta_l`` the mobility.
For these cases this estimate is 0.4 % to 1.4 % at the largest mobility and 10 times less at the next, which fits the larger difference at the largest mobility.
The tests do not isolate the cause of the residual difference.
The lid seals the porous layer in both models.
See [Kamata (2023)](../reference/bibliography.md#Porous-tides) for the field equations.

**Why it matters.** The rate of tidal energy loss depends on the imaginary part.
A comparison of 2 heat estimates from the same model can miss an error in a shared density.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Love number of a buried porous layer from Obliqua and LNTools against mobility, and the largest relative error.](../assets/validation/porous.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Love number of a buried porous layer from Obliqua and LNTools against mobility, and the largest relative error.](../assets/validation/porous_dark.svg)

```@raw html
</div>
```

**How to read the plot.** Mobility is Darcy permeability divided by melt viscosity, in m²/(Pa s).
The top panels show the real part and minus the imaginary part of the Love number for the 24 cases with a Biot coefficient of 0.99 and a melt modulus of 1 GPa.
Circles are LNTools and lines are `solid1d-mush-relax`; the colour gives the melt density and the line style the porosity.
`fluid1d-relax` differs from these lines by less than 0.04 % and is not drawn.
The bottom panels give the largest relative error of each solver over all 72 cases at each mobility.
The short horizontal marks are the limits, and all points must lie below them.
The 3 % limit at the largest mobility is a test criterion for two models with different inertia terms.
It gives no estimate of the error in a planet.

```@raw html
<details><summary>Test details</summary>
```

- Reference. The tidal response of 72 LNTools models, stored in `test/data/lntools.csv`.
- Cases. Combine the 3 melt densities with porosities 0.1 and 0.3 and mobilities from 10⁻⁵ to 10⁻² m²/(Pa s) in steps of a factor of 10.
- Material. The pairs of Biot coefficient and melt bulk modulus are (0.01, 1 GPa), (0.99, 1 GPa) and (0.99, 200 GPa).
- Tolerance. 0.5 % for the real part. 1 % for the imaginary part except at 0.01 m²/(Pa s), where the limit is 3 %. Both solvers have the same limits.
- Test id. `Tidal Love number of a buried porous layer`.
- Command. `julia --project=. test/test_two_phase.jl`.
- Plot. `python test/porous_plots.py`, which needs `proteus-mpl`.

To calculate a reference value again, take `LNTools.tar.gz` from the archive (SHA-256 `3df95ee0ce04dcb8727e3af635eab97a3eac2892fd06e47384d74f96f2770d57`).
In `src/mod_poro.f90`, delete the diagnostic `print` and `stop` statements at line 874, because they end every porous run.
Build with `compile.sh`, save the block below as `model.txt` and run `prog_vargrid.exe model.txt`.
Each list in the file runs from the surface down: lid, porous layer, inner mantle, core.
A value of -1 selects the LNTools default.

```text
4                               # Number of layers
1821.6, 1801.6, 1751.6, 700     # Outer radius (km)
cv, cp, cv, cl_st               # Viscoelastic, porous, viscoelastic, static liquid
3000, -1, 3300, 7640            # Density (kg/m3)
60, 60, 60, 0                   # Shear modulus (GPa)
200, -1, 200, 200               # Bulk modulus (GPa)
1e30, 1e30, 1e30, 0             # Viscosity (Pa s)
0.1                             # Porosity (melt volume fraction)
3300                            # Grain density (kg/m3)
2640                            # Melt density (kg/m3)
200                             # Grain bulk modulus (GPa)
-1                              # Grain shear modulus, not used
1                               # Melt bulk modulus (GPa)
0.0001                          # Permeability (m2)
1.0                             # Melt viscosity (Pa s)
0.01                            # Biot coefficient
-1                              # Added mass coefficient
-1                              # Viscosity correction, real part
-1                              # Viscosity correction, imaginary part
-1                              # Stiffness parameter, not used
2                               # Degree
4.11e-5                         # Angular frequency (rad/s)
```

This case gives `Re[k] = 3.67812473E-02` and `Im[k] = -3.96409508E-04` under `Tidal Love numbers`.

```@raw html
</details>
```

### Permeability from low porosity to pure melt

**Why this check exists.** The permeability sets how easily melt flows through the pores, so it scales the Darcy friction and the heat.
It must follow the published laws for a packing of grains.

**What it tests.** The melt volume fraction is ``φ`` and the grain radius is ``a`` in metres.
The test uses radii of 1 mm and 10 mm.
Darcy permeability must increase with porosity and scale with the square of the radius.

**How we know the right answer.** Equations 4.3 and 4.4 of [McKenzie (1984)](../reference/bibliography.md#Melt-transport) give the 2 laws.
At ``φ = 0.01`` the reference is ``a^2 φ^3/[1000(1-φ)^2]``.
At ``φ = 0.2`` it is ``a^2 φ^{5.5}/1.4``.
The model blends the laws smoothly.
The separate high melt limit ``2a^2 φ/9`` follows the SPIDER and Aragog convention.
The point at pure melt checks this limiting formula only.

**Why it matters.** Permeability controls how far a pressure difference drives melt in each tidal cycle.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Darcy permeability for two grain radii and reference values at three porosities.](../assets/validation/permeability.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Darcy permeability for two grain radii and reference values at three porosities.](../assets/validation/permeability_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The horizontal axis gives the porosity (melt volume fraction) and the vertical axis gives permeability in m².
The symbols mark the reference values and the lines show the model.
The differences at the reference points are too small to see on the logarithmic scale.

```@raw html
<details><summary>Test details</summary>
```

- Reference. [McKenzie (1984)](../reference/bibliography.md#Melt-transport), page 727, equations 4.3 and 4.4. The fully molten limit tests the model convention.
- Tolerance. 0.3 % at 0.01 and 0.1 % at 0.2 and 1. Dry permeability must be zero.
- Test id. `Darcy permeability for grains of radius a`.
- Command. `julia --project=. test/test_two_phase.jl`.
- Plot. `python test/porous_plots.py`, which needs `proteus-mpl`.

```@raw html
</details>
```

### Limits of the comparison

The LNTools comparison covers the buried layer in `solid1d-mush-relax` and in `fluid1d-relax` without a molten layer.
The exposed surface has different liquid boundary conditions in the two codes.
For that geometry, `Shooting and relaxation for a porous surface layer` compares the 2 Obliqua solvers without inertia terms.
Both parts of the Love number must agree to 0.1 % for each of the 3 densities at porosities 0.1 and 0.3 and mobilities of 10⁻⁶ and 10⁻⁴ m²/(Pa s).
One more case has the inertia terms.

Other tests in `test/test_two_phase.jl` check the dry and immobile limits, the heat integral against the tidal work and the matrix scales.
The tests also check the density of refined layers and the passage of the density profile to each solver.
For a mush beside a molten layer, a change in the response of `fluid1d-relax` with melt density tests the input path only.
There is no independent accuracy estimate for that case.
