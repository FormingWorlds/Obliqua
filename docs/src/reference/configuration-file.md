```@meta
CollapsedDocStrings = true
```

### Reference (0)

# Configuration

The configuration files follow the conventions used within PROTEUS. The default `all_options.toml` file (`res/config/all_options.toml`) contains all available parameters together with their defaults; the full parameter table is also available on the [Configuration file](@ref) how-to-guide page. This page instead walks through the `[orbit.obliqua]` block topic by topic and links each group of parameters to the reference page that derives the underlying model. A key without a default is needed only when the configured models, spectrum, materials or core read it (for example `ncalc` only with `solid1d` or `solid1d-mush`); `run_tides` reports every missing needed key and every value outside its allowed set in one error.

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
| `logging` | str | Logging level (e.g. `"INFO"`, `"DEBUG"`). |
| `plot_fmt` | str | Output format for generated plots (`"png"` or `"pdf"` recommended). |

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
| `store_3D` | bool | Store 3D tidal response (displacement, stress, strain) for each layer. Generates large output files; if `false`, radial profiles are stored instead. |
| `enforce_ec` | bool | Enforce energy conservation in tidal response calculations. Improves stability in fluid-mush cases at low forcing frequencies (< 1e-7 Hz); does not affect the Love numbers. |
| `optimize_scales` | bool | Optimize the non-dimensionalization scales of the `solid1d*` models, for numerical stability at low forcing frequencies. Zero-frequency modes keep the default scales. Do not combine with BigFloat precision. |
| `solid_shell` | bool | Insert an infinitesimal solid shell around the core to patch a $y_2$/$y_4$ decoupling instability in fluid layers. Only relevant for `solid1d-relax` or `solid1d-mush-relax`. |
| `cap_LN` | bool | Clamp each mode's Re(k2)/Im(k2) to 3x/2x the fluid Love-number limit for its degree n. The heating is rescaled to the tidal work of the clamped Love number, also with `enforce_ec = false`. Exception: `veitchii`, and `fluid1d-relax` with `tables = true`, rescale it only with `enforce_ec = true`. |

#### Rheology and Viscosity

See [Rheology](@ref) for the underlying model.

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `min_frac` | float | Minimal segment radius fraction before smoothing [dimensionless]. Thinner segments at the CMB or sandwiched between two segments of the same phase are merged into their neighbours; a liquid layer at the surface is never merged and always stays a fluid segment. |
| `visc_l` | float | Pure liquid viscosity [Pa s]. |
| `material_mu` | str | Rheology of the complex shear modulus: `"elastic"` (or `"none"`), `"maxwell"`, `"andrade"`, `"burgers"`, `"sundberg-cooper"`, `"voigt"` or `"newton"`. See [Rheology](@ref). |
| `material_k` | str | Rheology of the complex bulk modulus, same options as `material_mu`. The one-phase solvers (`solid1d`, `solid1d-relax`) apply it to the bulk modulus, the two-phase solvers (`solid1d-mush`, `solid1d-mush-relax`, `fluid1d-relax`, `veitchii`) to the drained frame modulus. |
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
| `p_min` | float | Minimum period for orbital and axial frequencies [$\log_{10}$ kyr]. |
| `p_max` | float | Maximum period for orbital and axial frequencies [$\log_{10}$ kyr]. |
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
* **`"solid1d-equil-relax"`**: Same as `solid1d-relax`, but limited to the fully fluid interior case (equilibrium tide). Automatically selected by the other `solid1d*` models when the forcing frequency is below the inverse Hubble time.
* **`"fluid1d-relax"`**, **`"veitchii"`**: whole-column models, set on every phase (see below).

```@raw html
<p class="class-header"><span class="class-label">models</span> <span class="class-name">[orbit.obliqua.module_mushy]</span></p>
```

See [Mush layer - interp](@ref) for the underlying model.

* **`"none"`**: No explicit mushy layer treatment.
* **`"interp"`**: Tidal dissipation transitions smoothly between solid and fluid regimes using interpolation across the melt fraction range. Accounts for imaginary part of the Lovenumber, but not the real part.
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
* **`"veitchii"`**: The whole column on face nodes with slaved mush cells, an adapted grid and frequency tables; same equations as `fluid1d-relax`. Set it on every phase. See [Whole column - Veitchii](@ref).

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
| `ncalc` | int | Number of sublayers for `solid1d` solvers using the shooting method. |
| `dr_min` | float | Minimum spacing between grid points, relaxation method [m]. Also needed with `solid1d` and `solid1d-mush`: their zero-frequency modes are solved with `solid1d-equil-relax`. Not used by `veitchii`, whose grid is adapted to `veitchii.grid_tol`. |
| `dr_max` | float | Maximum spacing between grid points, relaxation method [m]. Also needed with `solid1d` and `solid1d-mush`: their zero-frequency modes are solved with `solid1d-equil-relax`. Not used by `veitchii`, whose grid is adapted to `veitchii.grid_tol`. |
| `core` | str | Core solution used as the CMB boundary condition: `"liquid"`, `"solid"`, `"inertial-liquid"`, or `"inertial"`. See [Solid-Phase](@ref) ("The four `core` options"). |
| `core_props` | str | Core properties (shear modulus, bulk modulus) to use for the CMB boundary condition: `"core"` or `"mantle"`. Veitchii with `"mantle"` starts on a seed sphere of the lowest layer's material and class, and does not read `core` (see [Seed sphere](@ref)). |
| `inertial_terms` | bool | Include inertial terms in the solid tidal response equations. |
| `dbulk_power` | float | Drained bulk modulus power-law scaling exponent. |
| `dbulk_phi_crit` | float | Optional, default `0.7715`. Melt volume fraction above which the drained bulk modulus is zero (no coherent skeleton; Biot coefficient 1; Hay et al. 2025, Eq. 48). Must lie in (0.0769, 1]. |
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
| `sigma_R` | float | Rayleigh drag rate at the interface [s^-1]. |
| `sigma_R_inf` | float | Rayleigh drag rate in the bulk (pure) fluid [s^-1]. |
| `sigma_R_prf` | str | Vertical drag profile: `"uniform"`, `"exp"`, `"linear"`, `"quadratic"`, `"dynamic"`, or `"dynamic_interp"` (default). See [Liquid-Phase](@ref) for the physical meaning of each. |
| `H_R` | float | Rayleigh drag scale height [m]. |
| `efficiency` | float | Rayleigh drag efficiency at the core interface [dimensionless]. |
| `visc_fluid` | float | Optional, default `1e8`. `fluid1d-relax`, `veitchii`: the contiguous layers from the surface down with a viscosity below this value [Pa s] are fluid, at every forcing frequency. |
| `n_sub` | int | Optional, default `1`. `fluid1d-relax`: split every interior layer into this many sub-layers, with the layer values interpolated between the layer centres, so that the fluid interface moves in smaller steps. (Note: `dr_min` and `dr_max` set the solver grid.) |
| `fluid_criterion` | str | Optional, default `"viscosity"`. `fluid1d-relax`, `veitchii`: fluid where the viscosity is below `visc_fluid`, or (`"skeleton"`) where the drained frame has failed. |
| `slip` | str | Optional, default `"freeslip"`. `fluid1d-relax`, `veitchii`: tangential condition at solid or mush to fluid faces (`"freeslip"`, `"noslip"`). |
| `pores` | str | Optional, default `"open"`. `fluid1d-relax`, `veitchii`: pore condition at mush to fluid faces (`"open"`, `"closed"`). |
| `drag_law` | str | Optional, default `"uniform"`. `veitchii`: drag profile; `"uniform"` applies `sigma_R` from the top fluid-like layer down to the first layer that is not fluid-like. |

```@raw html
</div>
```

---

### Veitchii Parameters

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
| `grid_edges` | bool | Optional, default `false`. Keep the interior layer edges as grid nodes. |
| `coriolis` | str | Optional, default `"none"`. Coriolis force of the spin (`axial`): `"none"`, `"full"`, or `"traditional"` (the tangential part only). With the force on, each mode (n, m) couples the spheroidal degrees of the parity of n and the toroidal degrees of the other parity up to `n_max`, and the response depends on m and on the sign of the forcing frequency. |
| `n_max` | int or str | Optional, default `12`. Highest degree coupled by the Coriolis force; at least every degree in `n`. The cost of a solve grows faster than the square of the number of degrees. `"auto"` chooses it per frequency class: 12 above 1.2 × 2Ω, and 12 to 60 in the inertial band and below σ_R / 10, each group (n, m, sign of σ, class) to the tolerance `table_rtol_k` on the sums PROTEUS forms, so a sum over several groups can be off by their number times it (every degree in `n` at most 12). |
| `fluid_class` | str | Optional, default `"auto"`. Class of the surface-connected fluid: `"fluid"` (viscous), `"inviscid"` (no shear stress; the tangential motion follows from the other states, four states per degree), or `"auto"` (per fluid piece: inviscid where its shear dissipation is below 0.1 `grid_tol` of the tidal power, else viscous; see [Fluid form per piece](@ref)). |
| `buried_class` | str | Optional, default `"off"`. Fluid-like regions not connected to the surface (under a solid lid, between two solids, a liquid core in the column): `"off"` classes them as mush or solid; `"fluid"`, `"inviscid"` or `"auto"` (as for `fluid_class`) solves them as a fluid of that class, dragged at `sigma_R` over their own extent, with closed pores at their faces. |
| `coriolis_off` | list | Optional, default `[]`. Regions without the Coriolis force (with `coriolis` on), among `"surface_fluid"` (the fluid connected to the surface), `"buried_fluid"` (every fluid below a solid, with `buried_class` on: a liquid core in the column, a basal ocean, or a magma ocean under a lid), `"mush"` and `"solid"`. Example: `["buried_fluid"]`, a liquid core in the column that does not rotate. See [Whole column - Veitchii](@ref) ("Coriolis per region"). |

```@raw html
</div>
```

---

### Gas Piece Parameters

```@raw html
<p class="class-header"><span class="class-label">config</span> <span class="class-name">[orbit.obliqua.veitchii.gas]</span></p>
```

The atmosphere on top of the Veitchii column (see [Gas-Phase](@ref)). The profiles come from the `atmosphere` keyword of `run_tides`, a dictionary with, per level from the ground up, `"p"` [Pa] (decreasing), `"T"` [K], `"Rs"` [J kg⁻¹ K⁻¹] and `"gamma"` (Γ1; both per level or one value), and `"cooling"` [s⁻¹] with `cooling = "input"`; with `thermal`, `"heating"` [W kg⁻¹], the absorbed stellar heating for the star overhead at the semi-major axis, and optionally `"ground_flux"` [W m⁻²], the flux absorbed at the ground then (at another zenith angle both scale with its cosine μ0 with a fixed vertical profile, the separable law of Auclair-Desrotour et al. 2026, not the thin limit). The Love numbers then include the air; the heating profile stays the interior's, and with `enforce_ec` it is the interior's share of the tidal work (the rest goes into the air and out of its top). The gas needs Veitchii on every phase and `solid.inertial_terms = true`: without inertia the air is a static load and has no Lamb wave.

```@raw html
<div class="attributes-table">
```

| NAME | TYPE | DESCRIPTION |
| :--- | :--- | :--- |
| `enabled` | bool | Optional, default `false`. Put the atmosphere of `run_tides`' `atmosphere` argument on top of the column. An atmosphere without `enabled`, or `enabled` without an atmosphere, is an error. |
| `cooling` | float or str | Required with `enabled`. Newtonian cooling rate σ_C [s⁻¹], or `"input"` for the profile `atmosphere["cooling"]`. |
| `drag` | float | Required with `enabled`. Rayleigh drag rate σ_R of the horizontal gas motion [s⁻¹]. |
| `drag_radial` | float | Required with `enabled`. Rayleigh drag rate of the radial gas motion [s⁻¹]. |
| `x_top` | float or str | Optional, default `15.0`. Top of the gas piece in x = ln(p_s / p), or `"profile"` for the top level of the atmosphere. |
| `per_H` | float | Optional, default `20`. Gas nodes per pressure scale height. |
| `law` | str | Optional, default `"fixed_p"`. Newtonian cooling at fixed pressure (`"fixed_p"`) or at a fixed point (`"eulerian"`). |
| `thermal` | bool | Optional, default `false`. Solve the thermal tide of `atmosphere["heating"]` too: `run_tides` then returns a sixth value, the thermal Love number k_J = Φ_J / U of every mode. The torque and the orbital power of a mode are those of k + k_J; the heating profile is that of k alone. Needs the signed lines of the spectrum `"adaptive"` (the `"legacy"` modes drop the sign of the frequency, which sets the sign of Im k_J) and, with the Coriolis force, an integer `n_max`. |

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
| `b_width` | float | Width of the bottom dissipation peak, as a fraction of layer thickness. |
| `t_width` | float | Width of the top dissipation peak, as a fraction of layer thickness. |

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

The sources are listed in the [Bibliography](@ref).
