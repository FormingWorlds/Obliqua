### Reference (2)

# Rheology

A layer of the interior responds to the tide through its material properties.
Obliqua describes a layer either as one phase, a solid or a liquid, or as two phases: a frame of solid grains with melt in the pores between them.
This page describes the properties of both, the inputs that carry them, and the viscoelastic laws that turn a modulus and a viscosity into a complex modulus at the forcing frequency.
The [table of inputs](../how-to-guides/running_output.md#Input-parameters) shows which inputs each model reads.

### One-phase layers

A one-phase layer has 5 properties, each given as one value per layer from the core to the surface.

| Input | Symbol | Property | Unit |
|:--|:--:|:--|:--|
| `rho` | ``\rho`` | Density | kg/m³ |
| `shear` | ``\mu`` | Shear modulus | Pa |
| `bulk` | ``\kappa`` | Bulk modulus | Pa |
| `visc` | ``\eta`` | Shear viscosity | Pa s |
| `bulk_visc` | ``\zeta`` | Bulk viscosity | Pa s |

`solid1d` and `solid1d-relax` combine the shear modulus with the shear viscosity, and the bulk modulus with the bulk viscosity, through the [viscoelastic laws](#Viscoelastic-laws) chosen by `material_mu` and `material_k`.
With a two-phase model in another phase, their bulk modulus is elastic.
`solid0d` is incompressible and uses only the shear modulus and the shear viscosity.
Where `bulk_visc` is not a finite positive number, Obliqua uses the compaction viscosity

```math
\zeta \approx \frac{\eta}{\phi},
```

with the porosity ``\phi`` (see below) set to zero below `porosity_thresh`.
A layer without connected melt then has a very large bulk viscosity, and its bulk modulus stays nearly elastic.

### Two-phase layers

`solid1d-mush`, `solid1d-mush-relax` and `fluid1d-relax` describe a layer as a porous frame of grains with melt in its pores.
A tide squeezes the frame, and the melt flows relative to the grains.
The friction of that flow turns tidal energy into heat.
These models read 5 more profiles than a one-phase model, and they read `bulk` as the modulus of the grains alone.

| Input | Symbol | Property | Unit |
|:--|:--:|:--|:--|
| `rho` | ``\rho`` | Bulk density: mass of both phases per unit volume of the layer | kg/m³ |
| `rho_liq` | ``\rho_l`` | Melt density: mass of melt per unit volume of melt | kg/m³ |
| `phi` | ``\phi`` | Porosity: volume of melt per unit volume of the layer | 1 |
| `bulk` | ``\kappa_s`` | Grain bulk modulus | Pa |
| `bulkd` | ``\kappa_d`` | Drained bulk modulus of the frame | Pa |
| `bulk_liq` | ``\kappa_l`` | Melt bulk modulus | Pa |
| `perm` | ``k`` | Darcy permeability | m² |

#### Porosity

The porosity ``\phi`` is the melt volume fraction, between 0 and 1.
Obliqua works with volume fractions only and has no input for the melt fraction by mass.
An interior model that gives the melt fraction by mass converts it with the two phase densities before the call.
PROTEUS, for example, writes the melt volume fraction as ``v`` and the mass fraction as ``\phi``.

#### Densities

The bulk density includes both phases,

```math
\rho = (1 - \phi)\,\rho_s + \phi\,\rho_l ,
```

where ``\rho_s`` is the density of the grains.
Obliqua takes ``\rho`` and ``\rho_l`` as inputs, and for ``\phi < 1`` the grain density follows as

```math
\rho_s = \frac{\rho - \phi\,\rho_l}{1 - \phi} .
```

For example, consider 1 m³ of rock with 10 % melt by volume.
Grains at 3300 kg/m³ contribute 2970 kg and melt at 2640 kg/m³ contributes 264 kg, so the bulk density is 3234 kg/m³.

A displacement of the whole layer moves both phases, so its inertia and gravity use the bulk density.
The melt can also move relative to the grains, and this extra flow moves only melt.
Its volume flux already includes the fraction of the area through which the melt flows, so its mass flux uses the melt density ``\rho_l``, not ``\phi\rho_l``.
[Hay et al. (2025)](bibliography.md#Porous-tides) describe both contributions.

Passing `rho` as `rho_liq` gives grains and melt of equal density.
This is a valid limit, and the choice to make when the interior model gives no melt density.

#### Moduli

The grain modulus ``\kappa_s`` is the stiffness of the solid material itself, and stays elastic in the two-phase models.
The drained modulus ``\kappa_d`` is the stiffness of the frame when the melt can leave its pores freely.
`material_k` and `bulk_visc` make it viscoelastic.
From these and the melt modulus ``\kappa_l``, Obliqua computes at each forcing frequency the Biot coefficient ``\alpha`` and the storativity ``S``:

```math
\alpha = 1 - \frac{\kappa_d}{\kappa_s}, \qquad S = \frac{\phi}{\kappa_l} + \frac{\alpha - \phi}{\kappa_s} .
```

``\alpha`` sets how strongly the pore pressure pushes on the frame, and ``S`` is the volume of melt that a unit rise of the pore pressure stores in a unit volume of the layer while the frame keeps its volume.
Melt cannot flow where `perm` is zero or `phi` is below `porosity_thresh`, because isolated pockets of melt are not connected.
Such a layer deforms at its undrained (Gassmann) modulus, the stiffness with the melt held inside,

```math
K_u = \kappa_d + \frac{\alpha^2}{S} ,
```

which equals ``\kappa_s`` for ``\phi = 0``.
In `solid1d-mush` this holds for the top layer of its segment only.
That solver treats the deeper layers as solid: their motion follows from the grain modulus.
Their heating profile uses `bulkd` twice: in the strain, and in the loss, because the bulk heat is proportional to ``\mathrm{Im}\,\kappa_d``.

`Obliqua.interior.get_drained_bulk` gives a drained modulus from the porosity, with the exponent ``b`` (`dbulk_power`) and the critical porosity ``\phi_c`` (`dbulk_phi_crit`, default 0.7715) of `[orbit.obliqua.solid]`:

```math
\kappa_d = \begin{cases}
\kappa_s & \phi < 0.0769 \\
\kappa_s\,(0.0769/\phi)^b & 0.0769 \le \phi < \phi_c \\
0 & \phi \ge \phi_c .
\end{cases}
```

#### Melt flow

In Darcy's law the melt flux relative to the grains is the driving pressure gradient times the mobility ``k/\eta_l``.
The melt viscosity ``\eta_l`` is `visc_l` in `[orbit.obliqua]`, one value in Pa s for all layers.
Darcy's law here has no inertia of the melt relative to the grains.
The [porous validation page](../validation/porous.md) compares the two-phase solvers with a code that includes it.

`Obliqua.interior.get_permeability` calculates `perm` from `phi` and the grain radius ``a`` in metres (`grain_size` in the configuration).
Three laws give the Darcy permeability in m²:

| Porosity | Permeability |
|:--|:--|
| Low | ``a^2\phi^3/[1000(1-\phi)^2]`` |
| Intermediate | ``a^2\phi^{5.5}/1.4`` |
| High | ``2a^2\phi/9`` |

Smooth transitions join the laws near ``\phi = 0.077`` and ``\phi = 0.771``.
The first 2 laws are equations 4.3 and 4.4 of [McKenzie (1984)](bibliography.md#Melt-transport).
`Obliqua.interior.limit_porosity` then sets `perm` to zero where `phi` is below `porosity_thresh`.
For example, grains with a radius of 1 mm and a porosity of 0.2 give a permeability of 1.0 × 10⁻¹⁰ m².
An entry of `orbit.obliqua.interfaces` with `variable = "permeability"` compares its value with the Darcy permeability in m².

#### Input rules

The two-phase models stop with an error when an input breaks one of these rules:

- `rho_liq` is finite and positive in every layer, also where no melt flows.
- `phi` lies between 0 and 1.
- The grain density is finite and positive in every layer with grains.
- In pure melt (``\phi = 1``) both densities describe the same liquid, so `rho_liq` equals `rho` to 1 part in 10⁸.
- `perm` is finite and nonnegative in every layer.
- `bulk_liq` is finite and positive in every layer.

These rules cover the whole column, so they also apply to the layers of other models in the same run.

The one-phase models do not read `rho_liq`, `bulkd`, `bulk_liq` and `perm`, so a caller may pass zeros for them if no two-phase model is configured.
They read `phi` only to replace a `bulk_visc` that is not finite and positive.
An interface on porosity or permeability also reads `phi` or `perm`, whatever the model.

#### Try a layer with lighter melt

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

### Viscoelastic laws

The frequency response of each layer enters through its complex moduli: the shear modulus ``\tilde\mu(\sigma)`` and the bulk modulus.
With one-phase models only, the bulk rheology applies to the bulk modulus. With a two-phase model in any phase, it applies to the drained modulus of the frame, and the grain modulus is elastic in every layer.
Obliqua uses the time dependence ``e^{\mathrm{i}\sigma t}``, so ``\mathrm{Im}\,\tilde\mu > 0`` for ``\sigma > 0`` is dissipation.
The rheology is chosen separately for shear (`material_mu`) and bulk (`material_k`); for the bulk modulus replace ``\mu`` with ``\kappa`` and ``\eta`` with the bulk viscosity ``\zeta``.

Below, ``\mu`` is the unrelaxed (elastic) modulus, ``\eta`` the viscosity, ``\tau_M = \eta/\mu`` the Maxwell time and ``s = \mathrm{i}\sigma\tau_M``.

#### Models in series

Maxwell, Andrade, Burgers and Sundberg-Cooper are elements in series, so their compliances ``J = 1/\tilde\mu`` add. Each starts from the elastic compliance ``1/\mu`` and the Maxwell dashpot ``1/(\mathrm{i}\sigma\eta)``:

```math
\frac{\mu}{\tilde\mu(\sigma)} = 1 + \frac{1}{s}
  \;+\; \underbrace{\Gamma(1+\alpha)\, s^{-\alpha}}_{\text{Andrade}}
  \;+\; \underbrace{\frac{\Delta}{1 + \mathrm{i}\sigma\tau_K}}_{\text{Kelvin-Voigt}} .
```

| `material` | Andrade term | Kelvin-Voigt term |
|:--|:--:|:--:|
| `"maxwell"` | – | – |
| `"andrade"` | ✔️ | – |
| `"burgers"` | – | ✔️ |
| `"sundberg-cooper"` | ✔️ | ✔️ |

- **Maxwell**: elastic at high frequency (``\sigma\tau_M \gg 1``), viscous at low frequency, with a single relaxation time ``\tau_M``.
- **Andrade** adds transient creep with exponent ``0 < \alpha < 1`` (`alpha`, 0.3 in the example configurations) and the Andrade time taken equal to ``\tau_M``. Its attenuation falls off as ``\sigma^{-\alpha}`` above the Maxwell frequency, as observed for mantle rocks, instead of the ``\sigma^{-1}`` of Maxwell.
- **Burgers** adds a Kelvin-Voigt element (a spring ``\mu/\Delta`` in parallel with a dashpot ``\eta_K``) in series with the Maxwell body. `kelvin_delta` sets ``\Delta``, the compliance of the element relative to ``1/\mu`` (default 0.2), and `kelvin_eta_ratio` sets ``\eta_K/\eta`` (default 0.02), which gives the relaxation time ``\tau_K = \Delta\eta_K/\mu``. Between the two times (``\tau_K \ll 1/\sigma \ll \tau_M``) the modulus sits on the relaxed plateau ``\mu/(1+\Delta)``, and the element adds a Debye peak to the loss compliance at ``\sigma\tau_K = 1``, of height ``\Delta/(2\mu)``.
- **Sundberg-Cooper** combines both terms: Andrade background with a Kelvin-Voigt peak ([Sundberg and Cooper, 2010](bibliography.md#Viscoelastic-laws)), using the same three parameters.

With a finite viscosity, all four are fully relaxed at ``\sigma = 0`` and in a layer with zero viscosity (``\tilde\mu = 0``). With an infinite viscosity, all four are elastic at every frequency (``\tilde\mu = \mu``). For ``\Delta = 0`` Burgers reduces exactly to Maxwell and Sundberg-Cooper to Andrade.

#### Models in parallel and limits

- **Voigt** (`"voigt"`, Kelvin-Voigt solid): spring and dashpot in parallel, ``\tilde\mu = \mu + \mathrm{i}\sigma\eta``. Elastic at ``\sigma = 0``, increasingly viscous at high frequency.
- **Newton** (`"newton"`, Newtonian fluid): ``\tilde\mu = \mathrm{i}\sigma\eta``; ``\mu`` is not used.
- **Elastic** (`"elastic"`, equivalent to `"none"`): ``\tilde\mu = \mu``, no dissipation. This is useful as a dissipation-free limit for testing and for isolating the elastic part of the tidal response.

Voigt and Newton have no finite modulus in a layer with infinite viscosity.
`solid0d` then takes the whole planet as rigid: the Love numbers of all modes with ``\sigma \neq 0`` are 0, and a mode with ``\sigma = 0`` stops the run with an error.
`solid1d` and `solid1d-relax` stop with an error at ``\sigma \neq 0``.

Every model satisfies ``\tilde\mu(-\sigma) = \overline{\tilde\mu(\sigma)}``, so negative forcing frequencies give the same dissipation.

---

### Function Documentation

```@docs
Obliqua.complex_modulus
```
