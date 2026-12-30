# Melt flow in a porous layer

## What this page checks

A tide can force melt through the spaces between solid grains.
Friction then converts part of the tidal energy into heat.
We compare the tidal response with a second program, the heat with a published figure and the permeability with 2 published laws.
An error here would give a wrong Love number and a wrong heating profile.
All checks use the same [layer inputs](../reference/rheology.md#Two-phase-layers) as the solvers.
Each case says why it exists, what it tests, where the right answer comes from and how to read its plot.

## Tidal response of a buried porous layer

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
The bottom panels give the largest relative error of each solver over the 18 cases at each mobility, 72 in total.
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

To calculate a reference value again, take `LNTools_Open_230406.tar.gz` from the archive (SHA-256 `3df95ee0ce04dcb8727e3af635eab97a3eac2892fd06e47384d74f96f2770d57`).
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

## Heat from melt flow at different mobilities

**Why this check exists.** The heat from melt flow is largest at one mobility.
A wrong melt density in the flow equations changes the height of this peak.

**What it tests.** The model is a moon like Io with a 50 km porous layer beneath a 20 km solid lid.
The porosity is 0.1 and both melt and grains have a density of 3300 kg/m³.
The grains are elastic, so all heat comes from friction in the moving melt (Darcy heat).
The mobility is the Darcy permeability divided by the melt viscosity, in m²/(Pa s).
The solver `solid1d-mush-relax` gives the imaginary part of the tidal Love number ``k_2``.
The heat in watts is ``-\frac{21}{2} \, \mathrm{Im}(k_2) \, (ωR)^5 e^2 / G``.
This holds for a moon that always turns the same side to its planet, with a small eccentricity and no tilt of its axis.
Here ``ω`` is the orbital frequency in rad/s, ``R`` the radius in m, ``e`` the eccentricity and ``G`` the gravitational constant.
The 6 curves combine 2 Biot coefficients ``α`` with 3 bulk moduli of the melt ``K_l``.
The Biot coefficient sets how strongly the pressure in the melt acts on the rock.
In a real rock it is at least as large as the porosity, so the 3 curves with a Biot coefficient of 0.01 only compare the 2 programs.
Each peak must lie at the published mobility, and its height must differ from the published height by a known amount (see Known limit).

**How we know the right answer.** Figure 4a of [Hay et al. (2025)](../reference/bibliography.md#Porous-tides) shows these curves.
The authors published the values in a [data archive](https://doi.org/10.5281/zenodo.17048152).
The figure also has 2 curves for an incompressible melt, one for each Biot coefficient, which this comparison leaves out.
Obliqua and Love.jl, the program of the authors, have a common origin.
This case is therefore not independent and cannot find an error that both programs share.
LNTools, used in the section above, is an independent program.
The page [Solid layers](solid.md) compares layers without melt with 2 other programs.

**Why it matters.** The peak is the largest heat that melt flow can supply in this layer.
An error in it would give a wrong heating profile.

```@raw html
<div class="display-light-only" style="width:100%">
```

![Darcy heat against mobility for six cases, and the difference of each peak from the published value.](../assets/validation/darcy_heat.svg)

```@raw html
</div>
<div class="display-dark-only" style="width:100%">
```

![Darcy heat against mobility for six cases, and the difference of each peak from the published value.](../assets/validation/darcy_heat_dark.svg)

```@raw html
</div>
```

**How to read the plot.** The left panel gives the heat in W against mobility in m²/(Pa s).
Lines show Obliqua: the line style gives the Biot coefficient and the colour the bulk modulus of the melt.
Dots show every third value of the authors and the highest value of each curve; the curves away from the peaks are context.
The right panel gives the difference of each Obliqua peak from the published height in percent.
The short horizontal marks are the test range, 1 percentage point above and below the known difference of each peak.
The test also asserts, without a mark, that the mobility of each peak agrees with the published one within 1 %.

**Known limit.** The Obliqua peaks are 0.1 % to 11.8 % higher than the published peaks.
Away from the peaks the difference reaches 24 %, where the heat is about 3700 times below the peak.

The cause is a sign convention for the gravitational potential at the surface of the liquid core.
Obliqua uses the signs that agree with LNTools, and the program of the authors uses the other signs (see Test details).

```@raw html
<details><summary>Test details</summary>
```

- Reference. Arrays `E_Darcy_total` and `M` in `data/data_ED.jld` of the archive (CC BY 4.0, MD5 `8d27d17e23abe9199f80d108fb16e035`), stored with 7 digits in `test/data/hay2025.csv`.
- Inputs. Radius 1820 km, layer boundaries at 1800 km, 1750 km and 700 km, frequency 4.1 × 10⁻⁵ rad/s and eccentricity 0.0048, as in the archive. The text of the paper gives a period of 42 h, which is 4.16 × 10⁻⁵ rad/s.
- Cases. Biot coefficients 0.01 and 0.99 with melt bulk moduli of 1, 10 and 200 GPa, at 206 points with 5 mobilities per factor of 10.
- Tolerance. The difference of each peak from the published height must lie within 1 percentage point of its known value. For melt bulk moduli of 1, 10 and 200 GPa this value is +0.1 %, +0.2 % and +11.8 % at a Biot coefficient of 0.01, and +2.4 %, +8.5 % and +11.8 % at 0.99. The mobility must agree within 1 %.
- Sensitivity. The test fails with the plus signs of the paper, with a melt density of 3000 kg/m³ and with a porous layer of 45 km below the same lid.
- Control. At the mobility of each published peak, a melt density multiplied by the porosity must give less than 80 % of the published height. Over the full curves, the highest value with this density is 1 % to 12 % of the published height.
- Heat profile. At each published peak, the heat of all layers must agree with the work of the tide within 0.1 %. Each elastic layer must hold less than 0.3 % of this work. This is about the share of 1 solver cell, because the solver grid has no point at the layer boundary.
- Melt viscosity. A viscosity of 10 Pa s with 10 times the permeability must give the same heat.
- Peak mobility. The points are a factor of 1.58 apart. The mobility of a peak is the top of a parabola through the largest heat and its 2 neighbours, on logarithmic scales. The height of a peak is the largest heat of the points.
- Sign convention. Equations S4.6 and S5.15 in the supplement of the paper take the potential with opposite signs. Both programs use S4.6 in the mantle. With S4.6, the 3 potential terms at the core need a minus sign. The [core matrix](../reference/solid-phase.md) of Obliqua has these minus signs, and Love.jl uses the plus signs of S5.15. Two calculations show the effect. With plus signs, Obliqua gives the published peaks to 0.05 % but fails the comparison with LNTools above. With minus signs, Love.jl agrees with LNTools to 0.4 % at mobilities below 0.01 m²/(Pa s).
- Test id. `Darcy heat against the mobility of the melt`.
- Command. `julia --project=. test/test_two_phase.jl`.

```@raw html
</details>
```

## Permeability from low porosity to pure melt

**Why this check exists.** The permeability sets how easily melt flows through the pores, so it scales the Darcy friction and the heat.
It must follow the published laws for a packing of grains.

**What it tests.** The melt volume fraction is ``φ`` and the grain radius is ``a`` in metres.
The test uses radii of 1 mm and 10 mm.
Darcy permeability must never decrease with porosity, and at the reference points it must scale with the square of the radius.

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

## Limits of the comparison

The LNTools comparison covers the buried layer in `solid1d-mush-relax` and in `fluid1d-relax` without a molten layer.
The comparison with the published figure covers the buried layer in `solid1d-mush-relax`.
The exposed surface has different liquid boundary conditions in Obliqua and LNTools.
For that geometry, `Shooting and relaxation for a porous surface layer` compares the 2 Obliqua solvers without inertia terms.
Both parts of the Love number must agree to 0.1 % for each of the 3 densities at porosities 0.1 and 0.3 and mobilities of 10⁻⁶ and 10⁻⁴ m²/(Pa s).
One more case has the inertia terms.

Other tests in `test/test_two_phase.jl` check the dry and immobile limits, the heat integral against the tidal work and the matrix scales.
The tests also check the density of refined layers and the passage of the density profile to each solver.
For a mush beside a molten layer, a change in the response of `fluid1d-relax` with melt density tests the input path only.
There is no independent accuracy estimate for that case.
