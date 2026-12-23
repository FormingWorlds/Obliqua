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
| `phi` | Fraction of the layer volume occupied by melt | 1 |
| `perm` | Darcy permeability | m² |

Supply a positive finite density for melt in every layer, even where no melt flows.
The melt fraction must lie between 0 and 1.
For pure melt the two densities coincide.
For a layer with grains, the implied grain density must be finite and positive.

The shooting model `solid1d-mush` permits melt flow only in the surface layer.
It caps the melt fraction there at 0.3 and keeps both supplied densities.
Use `solid1d-mush-relax` for a larger melt fraction or a buried layer.
In `fluid1d-relax`, sub-layers interpolate the bulk density, the melt volume fraction and the melt mass per unit bulk volume.
At zero permeability the melt stays in the pores and the frame deforms at its undrained bulk modulus.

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

**Where this is checked.** See the [buried layer and permeability tests](../validation/porous.md).

## Try a layer with lighter melt

Run this example from the root of the Obliqua repository with `julia --project=.`.
It computes permeability for grains of radius 1 mm and recovers the grain density.

```julia
using Obliqua
phi = [0.1]
rho = [3234.0]
rho_liq = [2640.0]
cfg = Dict("interior_energetics" => Dict("grain_size" => 1e-3))
perm = Obliqua.interior.get_permeability(phi, cfg)
@assert only(perm) > 0
@assert only((rho .- phi .* rho_liq) ./ (1 .- phi)) ≈ 3300
```

For the full solver example, run `julia --project=. test/runtests.jl two_phase`.
The function `porous_tide` in `test/test_two_phase.jl` constructs the layers and calls both mush solvers.
