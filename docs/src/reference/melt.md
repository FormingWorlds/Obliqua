# Melt density and permeability

Liquid rock can move through the pores between solid grains while a tide deforms the mantle.
This movement is called melt flow, and its friction turns tidal energy into heat.
Three models include it: `solid1d-mush`, `solid1d-mush-relax` and `fluid1d-relax`.
This page lists their inputs and limits.

## Inputs for melt flow

The interior model supplies 1 value per layer, from the core to the surface.
The melt density `rho_liq` follows the bulk density `rho` in the arguments of `run_tides`, `run_solid1d_mush`, `run_solid1d_mush_relax` and `run_fluid1d_relax`.
Models without melt flow do not read `rho_liq` and `bulk_liq`, so a caller may pass zeros for them.

| Input | Meaning | Unit |
|:--|:--|:--|
| `rho` | Mass of both phases per unit volume of the layer | kg/m³ |
| `rho_liq` | Melt mass per unit volume of melt | kg/m³ |
| `bulk_visc` | Bulk viscosity of the frame | Pa s |
| `bulk` | Grain bulk modulus | Pa |
| `bulkd` | Drained bulk modulus of the frame | Pa |
| `bulk_liq` | Melt bulk modulus | Pa |
| `phi` | Porosity: the fraction of the layer volume occupied by melt | 1 |
| `perm` | Darcy permeability | m² |

For a model with melt flow, supply a positive finite melt density in every layer, even where no melt flows.
`phi` is a volume fraction and must lie between 0 and 1.
An interior model that gives the melt fraction by mass converts it with the two phase densities before the call.
Supply a finite, nonnegative `perm` in each layer.
An entry of `orbit.obliqua.interfaces` with `variable = "permeability"` compares its value with the Darcy permeability in m².
In pure melt both densities describe the same liquid, so they must agree to 1 part in 10⁸.
`run_tides` requires a finite positive `bulk_liq` in every layer of a model with melt flow.
For a zero `bulk_visc` the code uses `visc / (phi + 1e-15)` with `phi` set to zero below the porosity threshold.
For a layer with grains, the implied grain density must be finite and positive.
An input that breaks a rule for `rho_liq`, `perm`, `bulk_liq` or the grain density stops the run with an error.

## Permeability from the melt fraction

`Obliqua.interior.get_permeability` calculates `perm` from `phi` and the grain radius ``a`` in metres (`grain_size` in the configuration).
Three laws give the Darcy permeability in m²:

| Melt fraction | Permeability |
|:--|:--|
| Low | ``a^2φ^3/[1000(1-φ)^2]`` |
| Intermediate | ``a^2φ^{5.5}/1.4`` |
| High | ``2a^2φ/9`` |

Smooth transitions join the laws near ``φ = 0.077`` and ``φ = 0.771``.
The first 2 laws are equations 4.3 and 4.4 of [McKenzie (1984)](bibliography.md#Melt-transport).
`Obliqua.interior.limit_porosity` then sets `perm` to zero where `phi` is below `porosity_thresh`, because isolated pockets of melt do not flow.
For example, grains with a radius of 1 mm and a melt fraction of 0.2 give a permeability of 1.0 × 10⁻¹⁰ m².

## Limits of the models

The shooting model `solid1d-mush` permits melt flow only in the top layer of the solid segment.
It lowers a melt fraction above 0.3 there to 0.3 without a message and keeps the supplied densities and permeability.
It treats the deeper layers as solid, uses the grain modulus there and gives no message.
Its mobility, the permeability divided by the melt viscosity, is tested at 10⁻⁶ and 10⁻⁴ m²/(Pa s).
In a 300 km layer the solver is unstable below about 10⁻⁷ m²/(Pa s) and can return a wrong Love number without a warning.
Use `solid1d-mush-relax` for a smaller mobility, a larger melt fraction or a buried layer.

A porous layer traps its melt if its permeability is zero or its melt fraction is below `porosity_thresh`.
It then deforms at its undrained bulk modulus, the stiffness with the melt held inside.
In `solid1d-mush` this rule applies only to the top layer.

In `fluid1d-relax`, sub-layers interpolate the bulk density, the melt volume fraction and the melt mass per unit bulk volume.
They interpolate the permeability too, so with `n_sub` above 1 melt can also flow in the edge of a layer that has no melt or no permeability.

## Why the two densities differ

A displacement of the entire layer transports both phases.
Melt can also move relative to the grains.
This extra flow transports only melt.
Its volume flux already includes the fraction of the area through which the melt flows.
The mass flux therefore uses the intrinsic melt density.
[Hay et al. (2025)](bibliography.md#Porous-tides) describe both contributions.

For example, consider 1 m³ of rock with 10 % melt by volume.
Grains at 3300 kg/m³ contribute 2970 kg and melt at 2640 kg/m³ contributes 264 kg.
The bulk density is 3234 kg/m³.
For melt volume fraction ``φ < 1``, the implied grain density is ``(ρ - φρ_l)/(1 - φ)``.
Here ``ρ`` is `rho` and ``ρ_l`` is `rho_liq`, both in kg/m³.

**Where this is checked.** See the [buried layer and permeability tests](../validation/porous.md).

## Try a layer with lighter melt

Run this example from the root of the Obliqua repository with `julia --project=.`.
A dry inner layer lies beneath 300 km of rock with 10 % melt.
The imposed permeability is 0.0001 m² in the outer layer.
The two arrays for density differ there.

```julia
using Obliqua
cfg = Obliqua.open_config("test/test.toml")
cfg["params"]["out"]["path"] = mktempdir()
o = cfg["orbit"]["obliqua"]
o["module_solid"] = "solid1d-mush-relax"
o["module_mushy"] = o["module_fluid"] = "none"
o["material_mu"] = "maxwell"
o["material_k"] = "elastic"
o["visc_l"] = 1.0

r = [700e3, 1521.6e3, 1821.6e3]
phi = [0.0, 0.1]
rho = [3300.0, 3234.0]
rho_liq = [3300.0, 2640.0]
visc = fill(1e21, 2)
bulk = fill(200e9, 2)
bulkd = [200e9, 100e9]
bulk_liq = fill(10e9, 2)
perm = [0.0, 1e-4]
omega = 4.11e-5
q, power, modes, freq, k = Obliqua.run_tides(
    omega, omega, 0.0048, 4.218e8, 1.898e27, rho, rho_liq, r, visc, visc, fill(60e9, 2),
    bulk, bulkd, bulk_liq, phi, perm, cfg)
@assert (rho[2] - phi[2]*rho_liq[2]) / (1 - phi[2]) ≈ 3300
println(only(k))
```

The last line prints the complex Love number of the single tidal mode, about `0.038669 - 0.0020989im`; the last digits depend on the machine.
Pass `rho` as the melt density too to compare with melt and grains of equal density at the same bulk density.
The grain density is then 3234 kg/m³ instead of 3300 kg/m³.
