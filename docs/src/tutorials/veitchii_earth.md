# Whole-planet test case: a rotating Earth

This test case extends the one-dimensional Earth to the whole planet in one column: a solid inner core, a liquid outer core, a solid mantle, a partially molten mush and a lithosphere (the lid). The [Whole column - Veitchii](@ref) model solves it from a small sphere at the centre to the surface, with the Coriolis force of the spin. We compute the degree-2 Love number ``k_2`` from ``10^{-16}`` to ``10^{-2}`` rad s⁻¹. This band runs from the equilibrium tide of a fluid planet, through the viscous relaxation of the lid and the mantle, to the free oscillations of the whole planet. We then find which part of the planet causes each feature.

---

### Prerequisite

- Ensure that you have the `Obliqua` package installed.
- Attempt the zero- and one-dimensional test cases first.
- For the figures: Python with `numpy`, `matplotlib` and `proteus_mpl`.

---

### The data file

The interior is provided in `res/interior_data/veitchii_earth.json`. Its `source` field records where every value comes from:

| REGION | RADIUS [km] | DENSITY [kg m⁻³] | SHEAR MODULUS [GPa] | VISCOSITY [Pa s] | MELT FRACTION |
| :--- | :--- | :--- | :--- | :--- | :--- |
| solid inner core | 0 to 1221.5 | 13082 to 12789 | 176 to 158 | ``5\times10^{14}`` | 0 |
| liquid outer core | 1221.5 to 3480 | 12125 to 10019 | none (inviscid) | ``10^{-2}`` | 1 |
| solid mantle | 3480 to 6151 | 5528 to 3489 | 292 to 77 | ``10^{22}`` | 0 |
| mush | 6151 to 6291 | 3124 | 42 | ``7.2\times10^{20}`` | 0.21 |
| lid and crust | 6291 to 6371 | 3378 to 2600 | 68 to 27 | ``10^{25}`` | 0 |

Everything except the mush is the Preliminary Reference Earth Model, PREM ([Dziewonski and Anderson (1981)](../reference/bibliography.md#Earth-structure-and-free-oscillations)), as in `res/interior_data/core_prem_solid.json`, with the viscosities of that file. The mush replaces the PREM low-velocity zone, 80 to 220 km below the surface. Its values are those under the lid of `res/interior_data/core_azd_lid.json`, a mantle from the Aragog interior model 1 Gyr into a coupled run. There is no fully molten layer and no ocean.

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="panels/veitchii_earth_column.svg" alt="Density, shear modulus and viscosity of the column against radius, shaded by region.">
<img class="display-dark-only" src="panels/veitchii_earth_column_dark.svg" alt="Density, shear modulus and viscosity of the column against radius, shaded by region.">
</div>
```

**How to read the plot.** The three properties of each layer of the file against radius. The shading marks the regions: inner core, outer core, mush (red) and lid (blue).

The file also holds the present Earth and Moon. The Earth spins at ``\Omega = 7.292\times10^{-5}`` rad s⁻¹ and the Moon orbits at ``n = 2.662\times10^{-6}`` rad s⁻¹. The main tide M₂ is then forced at ``\sigma = 2(\Omega - n) = 1.405\times10^{-4}`` rad s⁻¹ (12.42 h), just below ``2\Omega``, the upper edge of the band in which the liquid outer core carries inertial waves.

---

### The configuration file

The configuration is provided in `res/config/veitchii_earth.toml`. Its key parameters are:

```toml
[orbit.obliqua]
    n           = [2]
    m           = [2]
    spectrum    = "full"        # A sweep over forcing frequency
    N_sigma     = 169           # Number of forcing frequencies, 12 per decade
    p_min       = -7.701        # Shortest period [log10 kyr]: 1e-2 rad/s
    p_max       = 6.299         # Longest period [log10 kyr]: 1e-16 rad/s
    tables      = false         # Solve at every frequency, no interpolation between them

    material_mu = "andrade"     # Andrade rheology for the shear modulus
    material_k  = "elastic"
    alpha       = 0.3           # Andrade exponent

    module_solid = "veitchii"   # One column from the centre to the surface
    module_mushy = "veitchii"
    module_fluid = "veitchii"

    [orbit.obliqua.solid]
        core_props  = "mantle"  # Start on a seed sphere of the first layer, not on a core

    [orbit.obliqua.fluid]
        sigma_R     = 1e-5      # Rayleigh drag rate of the liquid outer core [s^-1]

    [orbit.obliqua.veitchii]
        coriolis     = "full"     # Coriolis force of the spin in every region
        n_max        = 20         # Degrees coupled by the Coriolis force
        buried_class = "inviscid" # The liquid outer core carries no shear stress
```

Veitchii solves all three phases in one column, so it is assigned to each. With `core_props = "mantle"` the column starts on a sphere of 70 km radius made of the first layer, so the inner core and the outer core are part of the column (see [Seed sphere](@ref)). The outer core is a buried fluid. `buried_class = "inviscid"` solves it without shear stress, with a drag at the rate `sigma_R`. With `coriolis = "full"` the Coriolis force couples the degree-2 tide to the degrees up to `n_max` (see [Rotation](@ref)).

---

### Running the test case

Create a new Julia script called `run_veitchii_earth.jl` in the root directory of the Obliqua package:

```julia
using Obliqua, JSON

# Clean up output directory
out = "out/veitchii_earth/call"
rm(out, force=true, recursive=true)
mkpath(out)

# Load configuration
cfg = Obliqua.open_config("res/config/veitchii_earth.toml")

# Load interior model
d = JSON.parsefile("res/interior_data/veitchii_earth.json")
v(key) = Float64.(d[key])
omega, axial, ecc, sma, S_mass = d["omega"], d["axial"], d["ecc"], d["sma"], d["S_mass"]
rho, radius, visc, shear, bulk = v("density"), v("radius"), v("visc"), v("shear"), v("bulk")
rho_liq = copy(rho)             # no melt density given: the melt takes the density of its layer
bulkd, bulk_liq, phi, perm = v("bulkd"), v("bulk_liq"), v("phi"), v("perm")
bulk_visc = zero(visc)          # no bulk viscosity given: run_tides uses visc / phi

# Limit the porosity of the mush
perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)

# Run tidal calculation
power_prf, power_blk, nmk, σ_range, LNk = Obliqua.run_tides(
    omega, axial, ecc, sma, S_mass, rho, rho_liq, radius, visc, bulk_visc, shear, bulk, bulkd, bulk_liq, phi, perm, cfg
)
```

!!! check
    The filetree should look like this:

    ```bash
    Obliqua/
    ├── 📂 res/
    │   ├── 📂 config
    |   │   └── 📄 veitchii_earth.toml
    │   └── 📂 interior_data
    │       └── 📄 veitchii_earth.json
    ├── 📄 run_veitchii_earth.jl
    ```

Run the script using

```bash
julia --project run_veitchii_earth.jl
```

---

### Expected output

The call takes a few minutes, most of it compiling the solver:

```bash
[ Info: Using configuration 'Rotating Earth'
┌ Warning: bulk_visc not positive in 45 of 45 layers; using visc / phi there
[ Info: Using (n, m, k) = (2, 2, 1) for full spectrum.
[ Info: Veitchii grid: 110 nodes (tolerance 1e-03, estimated error 2.8e-04, 5 frequencies, 3 passes) in 56.87 s
[ Info: Writing results to out/veitchii_earth/call/0_obliqua.nc
[ Info: Expected bulk heating: 7.855217968428716e10
[ Info: Obtained bulk heating: 7.855213437445593e10
```

The line `Using full inertial solution for core boundary conditions.`, printed for the seed sphere, is left out here. The warning says that the file has no bulk viscosity, so each layer takes its viscosity divided by its melt fraction. Veitchii then places 110 nodes for the whole planet, adapted at five frequencies of the sweep, with an estimated error of ``2.8\times10^{-4}`` in the Love number and the heating. The obtained bulk heating, the heating integrated over the column, agrees with the work done by the tide to ``6\times10^{-7}``.

---

### The spectrum

The script `examples/veitchii_earth.jl` makes every number on this page. It solves three kinds of forcing:

- `n2`: degree 2 without rotation (`coriolis = "none"`), the reference,
- `m2`: order ``m = 2``, the semidiurnal tides such as M₂,
- `m0`: order ``m = 0``, the long-period tides such as the monthly tide.

It solves 24 frequencies per decade, then refines each peak of ``-\mathrm{Im}\,k_2`` with calls of 25 frequencies until its height changes by less than ``10^{-3}``. Run it and plot the results with

```bash
julia --project examples/veitchii_earth.jl spectrum n2
julia --project examples/veitchii_earth.jl spectrum m2
julia --project examples/veitchii_earth.jl spectrum m0
julia --project examples/veitchii_earth.jl profiles
python examples/veitchii_earth_plot.py
```

Each spectrum takes 2 to 10 minutes on one thread. The rotating ones solve 20 coupled degrees and take longer.

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="panels/veitchii_earth_spectrum.svg" alt="Minus Im k2 and Re k2 against forcing frequency from 1e-16 to 1e-2 rad/s, without rotation and for m = 0 and m = 2.">
<img class="display-dark-only" src="panels/veitchii_earth_spectrum_dark.svg" alt="Minus Im k2 and Re k2 against forcing frequency from 1e-16 to 1e-2 rad/s, without rotation and for m = 0 and m = 2.">
</div>
```

**How to read the plot.** Top: the dissipation, ``-\mathrm{Im}\,k_2``. Bottom: the in-phase response, ``\mathrm{Re}\,k_2``, on an axis that is linear between ``\pm1`` and logarithmic outside. Grey: no rotation. Green dashed: ``m = 0``. Blue: ``m = 2``. The dotted line marks ``2\Omega``. On this scale the three curves overlap below ``10^{-3}`` rad s⁻¹.

**What the plot shows.**

- At ``10^{-16}`` rad s⁻¹, ``\mathrm{Re}\,k_2 = 0.928555``. The equilibrium tide, the response of the planet with every layer fluid, is 0.928556 (the `profiles` step solves it at zero frequency). The dynamic solve meets this static limit to ``6\times10^{-7}``.
- Between ``10^{-16}`` and ``10^{-13}`` rad s⁻¹ the lid relaxes: its rate ``\mu/\eta`` is about ``4\times10^{-15}`` rad s⁻¹. Below ``10^{-14}`` rad s⁻¹ the lid takes 40 to 68 % of the heating, and ``-\mathrm{Im}\,k_2`` shows a shoulder near ``10^{-14}`` rad s⁻¹.
- The mantle relaxation peak lies at ``5.95\times10^{-12}`` rad s⁻¹, with ``-\mathrm{Im}\,k_2 = 0.191``. The mantle rates ``\mu/\eta`` are ``8\times10^{-12}`` to ``3\times10^{-11}`` rad s⁻¹, and the mantle takes 99.3 % of the heating at the peak. ``\mathrm{Re}\,k_2`` falls across the peak, from 0.917 at ``10^{-13}`` to 0.383 at ``10^{-10}`` rad s⁻¹.
- From ``10^{-9}`` to ``10^{-4}`` rad s⁻¹ the planet is almost elastic: ``\mathrm{Re}\,k_2`` falls from 0.340 to 0.2995. ``-\mathrm{Im}\,k_2`` falls with a slope of ``-0.29`` to ``-0.32`` per decade, the Andrade exponent ``\alpha = 0.3``. The mantle takes 96 to 99 % of the heating from ``10^{-10}`` rad s⁻¹ up to M₂.
- Above ``10^{-3}`` rad s⁻¹ the tide meets the free oscillations of the planet. The peaks lie at ``1.9477\times10^{-3}`` rad s⁻¹ (309.99 µHz, 53.8 min, ``-\mathrm{Im}\,k_2 = 115``) and ``4.2842\times10^{-3}`` rad s⁻¹ (681.86 µHz, 24.4 min, 10.1). These are ``{}_0S_2`` and ``{}_1S_2``. A weak third peak at ``6.92\times10^{-3}`` rad s⁻¹ (1102 µHz, ``-\mathrm{Im}\,k_2 = 9\times10^{-3}``) is not identified here.
- At ``10^{-2}`` rad s⁻¹, ``\mathrm{Re}\,k_2 = -0.016``: above its modes the planet responds out of phase.

For PREM, ``{}_0S_2`` and ``{}_1S_2`` lie at 309.28 and 679.85 µHz ([Masters and Widmer (1995)](../reference/bibliography.md#Earth-structure-and-free-oscillations)), 0.23 and 0.30 % below the peaks here. The PREM column without the mush (variant `prem`) puts them 0.40 and 0.52 % above PREM, so the mush lowers them and is not the cause. The rest of the difference may come from the column itself (isotropic, no ocean, merged layers) or from the Andrade rheology. We have not separated these causes. The quality factors of the two peaks are 410 and 380. At ``{}_0S_2`` the drag in the outer core takes 53 % of the heating, so the heights and widths of the peaks depend on `sigma_R`.

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="panels/veitchii_earth_peaks.svg" alt="Minus Im k2 near the 0S2 and 1S2 peaks on a linear frequency axis, without rotation and for m = 0 and m = 2.">
<img class="display-dark-only" src="panels/veitchii_earth_peaks_dark.svg" alt="Minus Im k2 near the 0S2 and 1S2 peaks on a linear frequency axis, without rotation and for m = 0 and m = 2.">
</div>
```

**How to read the plot.** The two peaks on a linear frequency axis, with the frequencies of the sweep and of the refinement calls. Between the refined points the lines join the points of the sweep, 10 % apart.

**What the plot shows.**

- Rotation splits each oscillation by order ``m``. The ``m = 2`` peak of ``{}_0S_2`` lies ``5.84\times10^{-5}`` rad s⁻¹ (``0.80\,\Omega``) above the peak without rotation. The ``m = 0`` peak moves by ``0.02\,\Omega``.
- With half the spin (variant `half_spin`) the ``m = 2`` peak moves by ``0.40\,\Omega``, half as far: the shift is proportional to the spin.
- Without the Coriolis force in the outer core it moves by ``0.40\,\Omega``, and without it anywhere the peak returns to that without rotation. About half of the shift comes from the liquid outer core.

At M₂, ``k_2 = 0.2987 - 6.78\times10^{-4}\,i`` for ``m = 2``, against ``0.3000 - 6.84\times10^{-4}\,i`` without rotation. Rotation lowers ``\mathrm{Re}\,k_2`` by 0.44 %, of which 0.28 % remains without the Coriolis force in the outer core. Different grids move ``\mathrm{Re}\,k_2`` by about ``2\times10^{-4}``, so these percentages are good to about 0.03 %.

---

### What each part of the planet does

The effects of rotation and of single layers are too small to see on the spectrum. The script therefore solves the same sweep with one change at a time:

```bash
julia --project examples/veitchii_earth.jl spectrum m0 core_no_coriolis   # no Coriolis force in the outer core
julia --project examples/veitchii_earth.jl spectrum m2 core_no_coriolis
julia --project examples/veitchii_earth.jl spectrum n2 stiff_inner_core   # inner core viscosity 1e24 Pa s
julia --project examples/veitchii_earth.jl spectrum n2 solid_mush         # mantle in place of the mush
julia --project examples/veitchii_earth.jl spectrum n2 mush_density       # only the density of the mantle
julia --project examples/veitchii_earth.jl spectrum n2 mush_rheology      # all but the density of the mantle
julia --project examples/veitchii_earth.jl spectrum n2 prem               # PREM column without the mush
julia --project examples/veitchii_earth.jl spectrum m2 half_spin          # half the spin
julia --project examples/veitchii_earth.jl spectrum m2 no_coriolis        # no Coriolis force anywhere
```

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="panels/veitchii_earth_switches.svg" alt="Change of minus Im k2 by rotation, with and without the Coriolis force in the outer core, and by the inner core and the mush, against forcing frequency.">
<img class="display-dark-only" src="panels/veitchii_earth_switches_dark.svg" alt="Change of minus Im k2 by rotation, with and without the Coriolis force in the outer core, and by the inner core and the mush, against forcing frequency.">
</div>
```

**How to read the plot.** Top: the change of ``-\mathrm{Im}\,k_2`` by rotation, against the sweep without rotation. Dashed: the same without the Coriolis force in the outer core. Bottom: what one layer adds to ``-\mathrm{Im}\,k_2``, against the column with that layer made inactive. The lower axis is linear between ``\pm1`` % and logarithmic outside.

**What the plot shows.**

- ``m = 0``: the dissipation is 5.8 % larger near ``1.3\times10^{-5}`` rad s⁻¹, close to the drag rate ``\sigma_R = 10^{-5}`` s⁻¹. The share of the outer core in the heating rises from 0.2 % to 5.9 %, all of it by drag. Without the Coriolis force in the outer core the bump disappears: the Coriolis force drives a flow in the liquid core, and the drag damps it most near its own rate.
- ``m = 0`` at low frequency: ``-\mathrm{Im}\,k_2`` is 0.2 to 1.2 % lower and ``\mathrm{Re}\,k_2`` 0.40 % lower than without rotation, down to ``10^{-16}`` rad s⁻¹. This offset does not depend on the outer core. With the Coriolis force switched off in the solid layers, ``\mathrm{Re}\,k_2`` returns to within ``2\times10^{-5}`` of the value without rotation. The ratio of the Coriolis force to the viscous stress, ``2\Omega\rho r^2/\eta``, does not depend on frequency. It is ``6\times10^{-3}`` in the inner core and below ``3\times10^{-8}`` in the other solid layers, so the creep of the inner core is the likely source.
- ``m = 2``: the dissipation falls towards ``10^{-3}`` rad s⁻¹, by 8.1 % at ``10^{-3}`` rad s⁻¹ (4.9 % without the Coriolis force in the outer core). Below ``10^{-8}`` rad s⁻¹ ``m = 2`` differs from no rotation by less than 0.06 %.
- The inner core adds up to 0.7 %, with a maximum at ``2.2\times10^{-6}`` rad s⁻¹. This is its viscous relaxation in the liquid around it. Its rate is set by the buoyancy of the density step at its surface, not by ``\mu/\eta = 3.5\times10^{-4}`` rad s⁻¹ (see below).
- From ``10^{-10}`` to ``10^{-4}`` rad s⁻¹ the mush changes ``-\mathrm{Im}\,k_2`` by only ``-0.01`` to ``-0.30`` %. Its softer rheology adds 0.7 to 1.0 % (variant `mush_rheology`, everything but the density replaced). Its lower density, 3124 against 3489 kg m⁻³ below it, takes 0.85 % away (variant `mush_density`).
- Below ``10^{-13}`` rad s⁻¹ the mush, which lies under the lid, changes the relaxation of the lid: ``-\mathrm{Im}\,k_2`` changes by ``-27`` to ``+11`` % (variant `solid_mush`). At ``10^{-16}`` rad s⁻¹ the density of the mush lowers ``\mathrm{Re}\,k_2`` by 0.84 %, its rheology raises it by only 0.14 %. Near the fluid limit, density sets the response.

For a uniform viscous sphere of radius ``r_i`` with a density step ``\Delta\rho`` and gravity ``g_i`` at its surface, the degree-2 shape relaxes in

```math
\tau \approx \frac{19\,\eta}{2\,\Delta\rho\, g_i\, r_i}.
```

With ``\Delta\rho = 664`` kg m⁻³, ``g_i = 4.4`` m s⁻² and ``r_i = 1221.5`` km this is ``1.3\times10^{6}`` s, a rate of ``7.5\times10^{-7}`` rad s⁻¹. The peak lies within a factor of 3 of this estimate, which leaves out the Andrade creep and the outer core.

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="panels/veitchii_earth_heating.svg" alt="Heating per radius over the total heating against radius, at the mantle relaxation peak, 1e-9 rad/s, near the drag rate, at M2 and at 0S2.">
<img class="display-dark-only" src="panels/veitchii_earth_heating_dark.svg" alt="Heating per radius over the total heating against radius, at the mantle relaxation peak, 1e-9 rad/s, near the drag rate, at M2 and at 0S2.">
</div>
```

**How to read the plot.** The heating of each layer over its thickness and the total heating, at five forcings (`profiles`). The shading marks the regions as in the first figure.

**What the plot shows.**

- At the mantle relaxation peak, at ``10^{-9}`` rad s⁻¹ and at M₂ the mantle takes 96 to 99 % of the heating, most at its base. The mush takes 0.6 to 0.8 %.
- The outer core heats only by drag: hardly at ``10^{-9}`` rad s⁻¹ (below the panel), 3 % at M₂ and 6 % near the drag rate.
- At ``{}_0S_2`` the oscillation reaches the whole planet. The outer core takes 53 % of the heating, the mantle 38 % and the inner core 8 %.

---

### Inertial waves

Between ``-2\Omega`` and ``2\Omega`` the rotating outer core carries inertial waves. With ``\sigma_R = 10^{-5}`` s⁻¹ the drag damps them, and the ``m = 2`` response of the outer core is smooth in this band. It is also converged in the number of coupled degrees: from `n_max = 20` to 40 its heating changes by ``3\times10^{-3}`` and ``\mathrm{Im}\,k_2`` by ``5\times10^{-5}``.

With ten times weaker drag, ``\sigma_R = 10^{-6}`` s⁻¹, the heating of the outer core shows many narrow peaks, but `n_max = 20`, 30 and 40 place them at different frequencies. These peaks are therefore not resolved by this chain length. A magma ocean over a solid core, where the waves do converge with the chain length, is the next test case, [Inertial waves in a magma ocean](veitchii_magma.md). ``\mathrm{Im}\,k_2`` itself changes by less than 0.5 % between them. At ``\sigma_R = 10^{-7}`` s⁻¹, and at ``10^{-6}`` s⁻¹ with `n_max = 60`, the solve fails its check that the heating of every shell is positive. For these limits, and those of the low frequencies and the molten columns, see [Limits](../reference/veitchii/guards.md#Limits).

---

### Accuracy

The sweeps use 114 to 123 nodes. Their energy closure, the bulk heating against the work done by the tide, is within ``1.3\times10^{-5}`` above ``10^{-15}`` rad s⁻¹. In the lowest decade it degrades to ``6\times10^{-5}`` (no rotation) and ``4\times10^{-4}`` (``m = 0``), probably because one grid serves the whole band and the lowest decade lies far from the frequencies it was adapted at. The profiles close to ``5\times10^{-6}`` or better.
