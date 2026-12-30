
# Configuration file

Obliqua uses [TOML](https://toml.io/en/) to structure its configuration files. This page lists the main parameters with their types and descriptions. The [configuration reference](@ref "Configuration") lists every parameter, topic by topic.

For worked examples, see the [tutorials](@ref "Zero-dimensional test case: The Moon").

---

### Global Parameters

These define metadata and output behavior.

```@raw html
<div class="attributes-table">
```

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `title` | str | Identifier for the simulation setup. |
| `version` | str | Configuration file version for reproducibility. |

```@raw html
</div>
```

---

### Execution Parameters

This block controls output.

```@raw html
<p class="class-header"><span class="class-label">config</span> <span class="class-name">[params.out]</span></p>
```

```@raw html
<div class="attributes-table">
```

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `path` | str | Directory where output files are stored. |
| `time` | float | Current time of the simulation run in years (used for output file naming). |
| `logging` | str | Not read by Obliqua. |
| `plot_fmt` | str | Not read by Obliqua. |

```@raw html
</div>
```

---

### Tidal Model Parameters

Controls the tidal response model.

```@raw html
<p class="class-header"><span class="class-label">config</span> <span class="class-name">[orbit.obliqua]</span></p>
```

```@raw html
<div class="attributes-table">
```

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `store_3D` | bool | Boolean flag to store 3D tidal response data. |
| `enforce_ec` | bool | Boolean flag to enforce energy conservation in tidal response calculations. |
| `optimize_scales` | bool | Boolean flag to optimize scaling factors for numerical stability. |
| `solid_shell` | bool | Boolean flag to make the first grid point of a solid segment, normally above the core, solid to couple y2 and y4 in fluid mantles. |
| `cap_LN` | bool | Boolean flag to cap the Love number response to avoid divergences. |
| `min_frac` | float | Minimum segment thickness, as a fraction of the mantle thickness. The [configuration reference](@ref "Configuration") gives the thinner segments that are merged into their neighbours. |
| `visc_l` | float | Liquid viscosity. |
| `interfaces` | array of tables | Required, unless the older keys `visc_sus` and `visc_lus` are set. Phase interfaces (`lower`, `upper`, `variable`, `value`), e.g. the solid-mush and mush-fluid viscosities; see the configuration reference. |
| `n` | array | Radial dependence exponent in $(r/a)^n$. |
| `m` | array | Tidal harmonic (e.g., $m=2$ for semidiurnal tides). |
| `spectrum` | str | Frequency sampling strategy (`"full"`, `"adaptive"`, or `"legacy"`). |
| `N_sigma` | int | Number of sampled forcing frequencies. |
| `p_min` | float | Minimum period ($\log_{10}$ kyr). |
| `p_max` | float | Maximum period ($\log_{10}$ kyr). |
| `s_min` | int or `"none"` | Minimum Fourier mode. `"none"` selects it from the Hansen spectrum (`hansen_tail_tol`). |
| `s_max` | int or `"none"` | Maximum Fourier mode. `"none"` selects it from the Hansen spectrum (`hansen_tail_tol`). |
| `material_mu` | str | Rheology of the complex shear modulus: `"elastic"` (or `"none"`), `"maxwell"`, `"andrade"`, `"burgers"`, `"sundberg-cooper"`, `"voigt"` or `"newton"`. See [Rheology](@ref). |
| `material_k` | str | Rheology of the complex bulk modulus, same options as `material_mu`. If a two-phase solver (`solid1d-mush`, `solid1d-mush-relax`, `fluid1d-relax`, `veitchii`) is configured for any phase, it applies to the drained frame modulus, and the bulk modulus of the grains is elastic in every layer. Otherwise it applies to the bulk modulus. |
| `alpha` | float | Andrade creep exponent, 0 < `alpha` < 1. Used by `"andrade"` and `"sundberg-cooper"`. |
| `kelvin_delta` | float | Optional, default `0.2`. Compliance of the Kelvin-Voigt element relative to the unrelaxed compliance ($\Delta$), a finite number $\geq 0$. Used by `"burgers"` and `"sundberg-cooper"`. |
| `kelvin_eta_ratio` | float | Optional, default `0.02`. Viscosity of the Kelvin-Voigt element relative to the viscosity ($\eta_K/\eta$), a finite number $> 0$. Used by `"burgers"` and `"sundberg-cooper"`. |
| `module_solid` | str | Solid interior model (`"none"`, `"solid0d"`, `"solid1d"`, `"solid1d-relax"`, `"solid1d-mush"`, `"solid1d-mush-relax"`, `"solid1d-equil-relax"`, `"fluid1d-relax"` or `"veitchii"`, experimental and blocked for now). |
| `module_mushy` | str | Mushy layer model (`"none"`, `"interp"`, `"solid1d-mush"`, `"solid1d-mush-relax"`, `"fluid1d-relax"` or `"veitchii"`, experimental and blocked for now). |
| `module_fluid` | str | Fluid layer model (`"none"`, `"fluid0d"`, `"fluid1d"`, `"fluid1d-relax"` or `"veitchii"`, experimental and blocked for now). |

```@raw html
</div>
```

---

### Solid Interior Parameters

```@raw html
<p class="class-header"><span class="class-label">config</span> <span class="class-name">[orbit.obliqua.solid]</span></p>
```

```@raw html
<div class="attributes-table">
```

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `ncalc` | int | Approximate number of radial sublayers (shooting method). |
| `dr_min` | int | Minimum grid spacing for relaxation solver [m]. Also needed with `solid1d` and `solid1d-mush`: their zero-frequency modes are solved with `solid1d-equil-relax`. |
| `dr_max` | int | Maximum grid spacing for relaxation solver [m]. Also needed with `solid1d` and `solid1d-mush`: their zero-frequency modes are solved with `solid1d-equil-relax`. |
| `core` | str | Core boundary condition (`"liquid"`, `"solid"`, `"inertial-liquid"`, `"inertial"`). The `solid1d*` models need `"liquid"` for modes of zero frequency. |
| `core_props` | str | Source of the core density, shear modulus and bulk modulus: `[struct]` (`"core"`) or the lowest mantle layer (`"mantle"`). |
| `inertial_terms` | bool | Boolean flag to include inertial terms in the motion matrix. |
| `dbulk_power` | float | Drained bulk modulus power-law scaling exponent. |
| `porosity_thresh` | float | Percolation threshold: melt volume fraction below which the pore space is closed and no melt flows. |

```@raw html
</div>
```

---

### Fluid Parameters

```@raw html
<p class="class-header"><span class="class-label">config</span> <span class="class-name">[orbit.obliqua.fluid]</span></p>
```

```@raw html
<div class="attributes-table">
```

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `sigma_R` | float | Rayleigh drag at the interface; for `fluid1d-relax` in all of the surface fluid, and with `fluid_criterion = "skeleton"` also below it, down to where the loss modulus stops exceeding the storage modulus. |
| `sigma_R_inf` | float | Drag in the bulk fluid. |
| `sigma_R_prf` | str | Vertical profile of the drag heating (`"uniform"`, `"exp"`, `"linear"`, `"quadratic"`, `"dynamic"`, `"dynamic_interp"`). |
| `H_R` | float | Scale height [m]. |
| `efficiency` | float | Drag efficiency factor. |

```@raw html
</div>
```

---

### Mushy Layer Parameters

```@raw html
<p class="class-header"><span class="class-label">config</span> <span class="class-name">[orbit.obliqua.mushy]</span></p>
```

```@raw html
<div class="attributes-table">
```

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `b_width` | float | Width of the bottom dissipation peak as a fraction of the thickness of the mush segment. |
| `t_width` | float | Width of the top dissipation peak as a fraction of the thickness of the mush segment. |

```@raw html
</div>
```

---

### Planetary Structure

Defines bulk planetary properties.

```@raw html
<p class="class-header"><span class="class-label">config</span> <span class="class-name">[struct]</span></p>
```

```@raw html
<div class="attributes-table">
```

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `core_density` | float | Core density [kg m$^{-3}$]. |
| `core_shear` | float | Core shear modulus [Pa]. |
| `core_bulk` | float | Core bulk modulus [Pa]. |

```@raw html
</div>
```

---

### Interior Energetics

Defines interior energy transfer dynamics related properties.

```@raw html
<p class="class-header"><span class="class-label">config</span> <span class="class-name">[interior_energetics]</span></p>
```

```@raw html
<div class="attributes-table">
```

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `grain_size` | float | Grain size [m]. |

```@raw html
</div>
```



