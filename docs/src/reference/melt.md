# Melt density and permeability

## Inputs for melt flow

The interior model supplies 1 value per layer, from the core to the surface.
Use the keyword `rho_liq` with `run_tides` for `solid1d-mush`, `solid1d-mush-relax` and `fluid1d-relax`.
Their direct entry points require the same keyword.
Models without melt flow use the positional call.

| Input | Meaning | Unit |
|:--|:--|:--|
| `rho` | Mass of both phases per unit volume of the layer | kg/m³ |
| `rho_liq` | Melt mass per unit volume of melt | kg/m³ |
| `bulk_visc` | Bulk viscosity of the frame | Pa s |
| `bulk` | Grain bulk modulus | Pa |
| `bulkd` | Drained bulk modulus of the frame | Pa |
| `bulk_liq` | Melt bulk modulus | Pa |
| `phi` | Fraction of the layer volume occupied by melt | 1 |
| `perm` | Darcy permeability | m² |

Supply a positive finite density for melt in every layer, even where no melt flows.
The melt fraction must lie between 0 and 1.
Supply a finite, nonnegative `perm` in each layer.
A permeability threshold in a layer interface refers to Darcy permeability in m².
In pure melt both densities describe the same liquid, so they must agree to 1 part in 10⁸.
`run_tides` requires a finite positive `bulk_liq` in every layer of a model with melt flow.
For a zero `bulk_visc` the code uses `visc / (phi + 1e-15)` with `phi` set to zero below the porosity threshold.
For a layer with grains, the implied grain density must be finite and positive.

## Limits of the models

The shooting model `solid1d-mush` permits melt flow only in the surface layer.
It caps the melt fraction there at 0.3 and keeps the supplied densities and permeability.
It treats the deeper layers as solid and uses the grain modulus there.
Use `solid1d-mush-relax` for a larger melt fraction or a buried layer.
In `fluid1d-relax`, sub-layers interpolate the bulk density, the melt volume fraction and the melt mass per unit bulk volume.
A porous layer with zero permeability traps the melt and deforms at its undrained bulk modulus.
In `solid1d-mush` this rule applies only to the surface layer.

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

**Where this is checked.** See the [buried layer, heat and permeability tests](../validation/porous.md).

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
    omega, omega, 0.0048, 4.218e8, 1.898e27, rho, r, visc, visc, fill(60e9, 2),
    bulk, bulkd, bulk_liq, phi, perm, cfg; rho_liq=rho_liq
)
@assert (rho[2] - phi[2]*rho_liq[2]) / (1 - phi[2]) ≈ 3300
@assert isfinite(only(k))
```

Inspect `only(k)`, the complex Love number of the single tidal mode.
Repeat the call with `rho_liq=rho` to see how the response changes at fixed bulk density.
This also changes the implied grain density.
