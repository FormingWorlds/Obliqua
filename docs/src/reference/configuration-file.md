```@meta
CollapsedDocStrings = true
```

### Reference (0)

# Configuration

The configuration files follow the conventions used within PROTEUS. The default `all_options.toml` file (`res/config/all_options.toml`) contains all available parameters with a value for each; the main parameters are also listed on the [Configuration file](@ref) how-to-guide page. This page walks through the `[orbit.obliqua]` block topic by topic and links each group of parameters to the reference page that derives the underlying model. A key without a default is needed only when the configured models, spectrum, materials or core read it (for example `ncalc` only with `solid1d` or `solid1d-mush`); `run_tides` reports every missing needed key and every value outside its allowed set in one error.

### Globals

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
| `store_3D` | bool | Store the heating maps over colatitude and longitude of each layer and mode. Generates large output files; if `false`, their integrals over the sphere are stored instead. `solid0d`, `solid1d`, `solid1d-mush`, `fluid0d` and `interp` give no maps, and their layers hold zeros. The radial heating profile is stored in every case. |
| `enforce_ec` | bool | Enforce energy conservation in tidal response calculations. Improves stability in fluid-mush cases at low forcing frequencies (< 1e-7 rad/s). Of the Love numbers, only that of an `interp` segment and the sum over the planet can change, as the first follows from the heating next to it. |
| `optimize_scales` | bool | Optimize the non-dimensionalization scales of the `solid1d*` models, for numerical stability at low forcing frequencies. Zero-frequency modes and `solid1d-equil-relax` keep the default scales. Do not combine with BigFloat precision. |
| `solid_shell` | bool | Make the first grid point of a solid segment, normally above the core, solid to patch a $y_2$/$y_4$ decoupling instability in fluid layers. Only relevant for `solid1d-relax` or `solid1d-mush-relax`. |
| `cap_LN` | bool | Clamp each mode's Re(k2)/Im(k2) to 3x/2x the fluid Love-number limit for its degree n. The heating is scaled by the same factor as Im(k2), also with `enforce_ec = false`. Exception: `veitchii`, and `fluid1d-relax` when it uses frequency tables, rescale it only with `enforce_ec = true`. |

#### Rheology and Viscosity

See [Rheology](@ref) for the underlying model.

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `min_frac` | float | Minimal segment thickness, as a fraction of the mantle thickness [dimensionless]. Thinner segments sandwiched between two segments of the same phase are merged into them, and thinner segments at the CMB or at the surface into a neighbour that is thick enough itself; a liquid layer at the surface is never merged and always stays a fluid segment. |
| `visc_l` | float | Pure liquid viscosity [Pa s]. |
| `material_mu` | str | Rheology of the complex shear modulus: `"elastic"` (or `"none"`), `"maxwell"`, `"andrade"`, `"burgers"`, `"sundberg-cooper"`, `"voigt"` or `"newton"`. See [Rheology](@ref). |
| `material_k` | str | Rheology of the complex bulk modulus, same options as `material_mu`. If a two-phase solver (`solid1d-mush`, `solid1d-mush-relax`, `fluid1d-relax`, `veitchii`) is configured for any phase, it applies to the drained frame modulus, and the bulk modulus of the grains is elastic in every layer. Otherwise it applies to the bulk modulus. |
| `alpha` | float | Andrade creep exponent, 0 < `alpha` < 1. Used by `"andrade"` and `"sundberg-cooper"`. |
| `kelvin_delta` | float | Optional, default `0.2`. Compliance of the Kelvin-Voigt element relative to the unrelaxed compliance ($\Delta$), a finite number $\geq 0$. Used by `"burgers"` and `"sundberg-cooper"`. |
| `kelvin_eta_ratio` | float | Optional, default `0.02`. Viscosity of the Kelvin-Voigt element relative to the viscosity ($\eta_K/\eta$), a finite number $> 0$. Used by `"burgers"` and `"sundberg-cooper"`. |
| `interfaces` | array of tables | Phase interfaces, each with `lower`, `upper` (`"solid"`, `"mush"`, `"fluid"`), `variable` (`"viscosity"`, `"porosity"`, `"permeability"`, `"radius"`) and `value`, e.g. solid \| mush and mush \| fluid at two viscosities. See [Main loop](@ref). Without this key, `visc_sus` and `visc_lus` of earlier versions are used as these two viscosities, with a warning. |

#### Spectral and Forcing Parameters

See [Forcing Frequency](@ref) for the underlying model.

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `n` | array | Radial dependence exponent(s) in $(r/a)^n$; since $r \ll a$, only $n=2$ contributes significantly. |
| `m` | array | Tidal harmonic(s) of the true anomaly (e.g. $m=2$ semidiurnal, $m=1$ diurnal). |
| `spectrum` | str | Frequency sampling strategy: `"full"` samples the whole k2 spectrum, `"adaptive"` samples only the region of interest, `"legacy"` reproduces the original LovePy module (hardcoded low-eccentricity, spin-synchronous $(n,m,k) = (2,0,1),(2,2,1),(2,2,3)$ triplet evaluated at a single forcing frequency $\omega$). `"legacy"` overrides `n`, `m`, `s_min`, and `s_max`. |
| `N_sigma` | int | Number of probe frequencies to evaluate k2 at (used when `spectrum = "full"`). |
| `p_min` | float | Shortest forcing period of `spectrum = "full"` [$\log_{10}$ kyr]. |
| `p_max` | float | Longest forcing period of `spectrum = "full"` [$\log_{10}$ kyr]. |
| `s_min` | int or `"none"` | Minimum tidal mode (Fourier index in mean anomaly). `"none"` selects it from the Hansen spectrum (`hansen_tail_tol`). |
| `s_max` | int or `"none"` | Maximum tidal mode (Fourier index in mean anomaly). `"none"` selects it from the Hansen spectrum (`hansen_tail_tol`). |
| `hansen_tail_tol` | float | Optional, default `1e-6`. Adaptive spectrum: the automatic mode range is the smallest one that leaves less than this fraction of the total weight $\sum_s (1 + \lvert s \rvert) X_s^2$ outside on each side ($X_s$ the Hansen coefficient of mode $s$). Smaller values give a wider range. Valid for any eccentricity below 1. |
| `tables` | `"auto"`, bool | Optional, default `"auto"`. Interpolate the response over frequency with rational tables ([Frequency tables](@ref)): `"auto"` for `veitchii` only, `true` for every model with a table response (`veitchii`, `fluid1d-relax`), `false` for none (every distinct frequency solved). Tables need `store_3D = false` and the adaptive or legacy spectrum. |
| `table_rtol_k` | float | Optional, default `1e-3`. Table tolerance on the sums of Im k that PROTEUS forms. |
| `table_rtol_h` | float | Optional, default `1e-2`. Table tolerance on the heating distribution. |
| `table_dx0` | float | Optional, default `0.5`. Initial table spacing in ln σ. |
| `table_prior` | bool | Optional, default `false`. Start from the previous call's table of the same output folder. Results then depend on earlier calls, so a resumed run does not exactly reproduce an uninterrupted one. |

#### Phase specific Tidal Models

See [Tidal Models](@ref) for all included models.

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `module_solid` | str | Solid-phase tidal model, see below. |
| `module_mushy` | str | Mushy-phase tidal model, see below. |
| `module_fluid` | str | Fluid-phase tidal model, see below. |

Neighbouring phases with the same model are solved as one segment when the model can span phases (`solid1d-mush`,
`solid1d-mush-relax`, `fluid1d-relax`, `veitchii`).

```@raw html
</div>
```

---

### Tidal Models

```@raw html
<p class="class-header"><span class="class-label">models</span> <span class="class-name">[orbit.obliqua.module_solid]</span></p>
```

See [Solid-Phase](@ref) for the underlying theory.

* **`"none"`**: No solid-phase tidal model.
* **`"solid0d"`**: Homogeneous solid approximation. The solid region is treated as a single effective layer with averaged mechanical properties; fast, but cannot resolve radial structure.
* **`"solid1d"`**: Radially resolved structure, solved with the shooting method. Allows realistic rigidity, density, and rheology profiles.
* **`"solid1d-relax"`**: Same as `solid1d`, but uses the relaxation method instead of shooting. Generally more stable, but slightly slower.
* **`"solid1d-mush"`**: Same as `solid1d`, but accounts for a partially molten/porous ("mushy") (interface) layer.
* **`"solid1d-mush-relax"`**: Same as `solid1d-relax`, but accounts for partially molten/porous ("mushy") regions. Uses the relaxation method instead of shooting.
* **`"solid1d-equil-relax"`**: Same as `solid1d-relax`, but limited to the fully fluid interior case (equilibrium tide). Automatically selected by the other `solid1d*` models when the absolute forcing frequency is below `1e-18` rad/s.
* **`"fluid1d-relax"`**, **`"veitchii"`**: whole-column models, set on every phase (see below).

```@raw html
<p class="class-header"><span class="class-label">models</span> <span class="class-name">[orbit.obliqua.module_mushy]</span></p>
```

See [Mush layer - interp](@ref) for the underlying model.

* **`"none"`**: No explicit mushy layer treatment.
* **`"interp"`**: The heating at the two boundaries of the mush segment decays exponentially into the segment. Accounts for imaginary part of the Lovenumber, but not the real part.
* **`"solid1d-mush"`**, **`"solid1d-mush-relax"`**: solved together with the solid phase below, which must use the same model; any other model there is an error.
* **`"fluid1d-relax"`**, **`"veitchii"`**: whole-column models, set on every phase (see below).

```@raw html
<p class="class-header"><span class="class-label">models</span> <span class="class-name">[orbit.obliqua.module_fluid]</span></p>
```

See [Liquid-Phase](@ref) for the underlying model.

* **`"none"`**: No fluid-phase tidal model.
* **`"fluid0d"`**: Bulk fluid approximation. The fluid region is treated as a single effective layer with averaged mechanical properties; fast, but cannot resolve radial structure.
* **`"fluid1d"`**: Same as `fluid0d`, but allows a user-specified radial heating distribution (see `[orbit.obliqua.fluid].sigma_R_prf`).
* **`"fluid1d-relax"`**: Non-rotating, radially resolved column. The whole interior (solid, mush and fluid layers, in any order) is solved in one relaxation recursion from the core to the surface. Set it on every phase, or set interfaces that make the whole column one phase.

```@raw html
<!-- Restore with the Veitchii code:
* **`"veitchii"`** (experimental, blocked for now): The whole column on face nodes with slaved mush cells, an adapted grid and frequency tables; same equations as `fluid1d-relax`. Set it on every phase. See [Whole column - Veitchii](@ref). -->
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
| `ncalc` | int | Approximate number of sublayers for `solid1d` solvers using the shooting method. |
| `dr_min` | int | Minimum spacing between grid points, relaxation method [m]. Also needed with `solid1d` and `solid1d-mush`: their zero-frequency modes are solved with `solid1d-equil-relax`. |
| `dr_max` | int | Maximum spacing between grid points, relaxation method [m]. Also needed with `solid1d` and `solid1d-mush`: their zero-frequency modes are solved with `solid1d-equil-relax`. |
| `core` | str | Core solution used as the CMB boundary condition: `"liquid"`, `"solid"`, `"inertial-liquid"`, or `"inertial"`. See [Solid-Phase](@ref) ("The four `core` options"). `solid1d-equil-relax`, which the `solid1d*` models also use at zero frequency, needs `"liquid"`. |
| `core_props` | str | Source of the core density, shear modulus and bulk modulus: `[struct]` (`"core"`) or the lowest mantle layer (`"mantle"`). |
| `inertial_terms` | bool | Include inertial terms in the solid tidal response equations. |
| `dbulk_power` | float | Drained bulk modulus power-law scaling exponent. |
| `dbulk_phi_crit` | float | Optional, default `0.7715`. Melt volume fraction above which the drained bulk modulus is zero (no coherent skeleton; Biot coefficient 1; [Hay et al. 2025](bibliography.md#Porous-tides), Eq. 4.7). Must lie in (0.0769, 1]. |
| `porosity_thresh` | float | Percolation threshold, at which there is a first-order transition from fully connected to fully isolated pore space [dimensionless]. |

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
| `sigma_R` | float | Rayleigh drag rate at the interface; for `fluid1d-relax` in all of the surface fluid, and with `fluid_criterion = "skeleton"` also below it, down to where the loss modulus stops exceeding the storage modulus [s^-1]. |
| `sigma_R_inf` | float | Rayleigh drag rate in the bulk (pure) fluid [s^-1]. |
| `sigma_R_prf` | str | Vertical profile of the drag heating: `"uniform"`, `"exp"`, `"linear"`, `"quadratic"`, `"dynamic"`, or `"dynamic_interp"`. See [Liquid-Phase](@ref) for the physical meaning of each. |
| `H_R` | float | Rayleigh drag scale height [m]. |
| `efficiency` | float | Rayleigh drag efficiency at the core interface [dimensionless]. |
| `visc_fluid` | float | Optional, default `1e8`. `fluid1d-relax`, `veitchii`: the contiguous layers from the surface down with a viscosity below this value [Pa s] are fluid, at every forcing frequency. |
| `n_sub` | int | Optional, default `1`. `fluid1d-relax`: split every interior layer into this many sub-layers, with the layer values interpolated between the layer centres, so that the fluid interface moves in smaller steps. (Note: `dr_min` and `dr_max` set the solver grid.) |
| `fluid_criterion` | str | Optional, default `"viscosity"`. `fluid1d-relax`, `veitchii`: fluid where the viscosity is below `visc_fluid`, or (`"skeleton"`) where the drained frame has failed. |
| `slip` | str | Optional, default `"freeslip"`. `fluid1d-relax`, `veitchii`: tangential condition at solid or mush to fluid faces (`"freeslip"`, `"noslip"`). |
| `pores` | str | Optional, default `"open"`. `fluid1d-relax`, `veitchii`: pore condition at mush to fluid faces (`"open"`, `"closed"`). |
| `drag_law` | str | Experimental, blocked for now (see [Veitchii Parameters](@ref)). Optional, default `"uniform"`. `veitchii`: drag profile; `"uniform"` applies `sigma_R` from the top fluid-like layer down to the first layer that is not fluid-like. |

```@raw html
</div>
```

---

### Veitchii Parameters

!!! warning "Experimental"
    The model `"veitchii"`, the keys of this table and `drag_law` are blocked for now: a configuration that sets one
    of them stops with an `ArgumentError`. The blocked options are listed in `EXPERIMENTAL` (`src/config.jl`).

```@raw html
<p class="class-header"><span class="class-label">config</span> <span class="class-name">[orbit.obliqua.veitchii]</span></p>
```

```@raw html
<div class="attributes-table">
```

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `profile` | str | Optional, default `"limited"`. Material between the layer centres: `"limited"` is a limited profile (`common.limited_faces`), in which a step between uniform layers stays at their face and a smooth front moves continuously with the layer values; `"layers"` keeps the values constant per layer. |
| `grid_tol` | float | Optional, default `1e-3`. Tolerance of the adapted grid on Im k and the heating. |
| `grid_edges` | bool | Optional, default `true`. Keep the interior layer edges as grid nodes. |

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
| `b_width` | float | Width of the bottom dissipation peak, as a fraction of the thickness of the mush segment. |
| `t_width` | float | Width of the top dissipation peak, as a fraction of the thickness of the mush segment. |

```@raw html
</div>
```

---

### Planetary Structure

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

---

### References

* Hay, H. C. F. C., Hewitt, I., Rovira-Navarro, M., & Katz, R. F. (2025). Poro-viscoelastic tidal heating of Io. *Proceedings of the Royal Society A*, 481(2324), 20250607. [doi:10.1098/rspa.2025.0607](https://doi.org/10.1098/rspa.2025.0607)
