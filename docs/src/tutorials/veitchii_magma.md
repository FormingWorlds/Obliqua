# Inertial waves in a magma ocean

This test case shows the tidal response of a rotating fluid shell: a global magma ocean over a solid metal core. In a rotating fluid, the Coriolis force carries inertial waves at forcing frequencies below twice the spin, ``|\sigma| < 2\Omega``. In a spherical shell they turn the smooth dissipation of a fluid into a spectrum of narrow peaks ([Ogilvie and Lin (2004)](../reference/bibliography.md#Rotating-fluid-tides)). We compute the degree-2, order ``m = 2`` Love number ``k_2`` across this band with the [Whole column - Veitchii](@ref) model, and check how many coupled degrees the peaks need.

---

### Prerequisite

- Ensure that you have the `Obliqua` package installed.
- Attempt the whole-planet test case first.
- For the figures: Python with `numpy`, `matplotlib` and `proteus_mpl`.

---

### The data file

The interior is provided in `res/interior_data/veitchii_magma.json`. It keeps the layers, radii and orbit of the PREM column in `res/interior_data/core_prem_molten.json` ([Dziewonski and Anderson (1981)](../reference/bibliography.md#Earth-structure-and-free-oscillations)):

| REGION | RADIUS [km] | DENSITY [kg m⁻³] | SHEAR MODULUS [GPa] | VISCOSITY [Pa s] | MELT FRACTION |
| :--- | :--- | :--- | :--- | :--- | :--- |
| solid metal core | 0 to 3480 | 13082 to 10019 | 176 to 158 | ``10^{24}`` | 0 |
| magma ocean | 3480 to 6371 | 4451 | none | 100 | 1 |

The core is solid throughout: the outer core takes the shear modulus of the inner core at its surface, and its viscosity keeps it elastic at tidal frequencies. The ocean is homogeneous and nearly incompressible. Its density is the mean of the PREM silicate layers, so the mass of the planet is that of PREM. Its bulk modulus is ``10^{15}`` Pa.

A compressible ocean with the PREM density profile is stratified, and its buoyancy frequency is far larger than ``2\Omega``. Its spectrum would then show gravity waves as well. With the large bulk modulus, the buoyancy frequency squared is ``-\rho g^2/K``, about 2 % of ``(2\Omega)^2``: the Coriolis force sets the waves.

---

### The configuration file

The configuration is provided in `res/config/veitchii_magma.toml`. It differs from that of the whole-planet test case in these keys:

```toml
[orbit.obliqua]
    N_sigma     = 321           # Number of forcing frequencies
    p_min       = -5.865        # Shortest period [log10 kyr]: 1.458e-4 rad/s (2Ω)
    p_max       = -4.701        # Longest period [log10 kyr]: 1e-5 rad/s

    [orbit.obliqua.fluid]
        sigma_R     = 1e-6      # Rayleigh drag rate of the magma ocean [s^-1]

    [orbit.obliqua.veitchii]
        coriolis     = "full"   # Coriolis force of the spin in every region
        n_max        = 100      # Degrees coupled by the Coriolis force
```

The ocean reaches the surface, so it is a surface fluid. The drag rate `sigma_R` damps the waves: a wave decays in a time ``1/\sigma_R``, about ``\sigma/(2\pi\sigma_R)`` of its periods. The Coriolis force couples degree 2 to every degree up to `n_max` (see [Rotation](@ref)). Inertial waves in a shell concentrate on narrow shear layers ([Rieutord and Valdettaro (1997)](../reference/bibliography.md#Rotating-fluid-tides)), which need many degrees, so `n_max` is 100.

---

### Running the test case

Copy `run_veitchii_earth.jl` of the whole-planet test case to `run_veitchii_magma.jl`, and replace `veitchii_earth` by `veitchii_magma` in its three paths:

```julia
out = "out/veitchii_magma/call"
cfg = Obliqua.open_config("res/config/veitchii_magma.toml")
d = JSON.parsefile("res/interior_data/veitchii_magma.json")
```

Run the script using

```bash
julia --project run_veitchii_magma.jl
```

---

### Expected output

The call takes about ten minutes on one thread:

```bash
[ Info: Using configuration 'Magma ocean inertial waves'
┌ Warning: bulk_visc not positive in 45 of 45 layers; using visc / phi there
[ Info: Using (n, m, k) = (2, 2, 1) for full spectrum.
[ Info: Veitchii grid: 54 nodes (tolerance 1e-03, estimated error 4.4e-05, 3 frequencies, 3 passes) in 27.22 s
[ Info: Writing results to out/veitchii_magma/call/0_obliqua.nc
[ Info: Expected bulk heating: 1.4244620134388933e9
[ Info: Obtained bulk heating: 1.4244567658311899e9
```

Veitchii places 54 nodes. The ocean is homogeneous, so the grid stays small. The obtained bulk heating agrees with the work done by the tide to ``4\times10^{-6}``.

---

### The spectrum

The script `examples/veitchii_magma.jl` makes every number on this page. It solves the band at the drag rate of the configuration, at ten times that drag, and without rotation:

```bash
julia --project examples/veitchii_magma.jl drag_1e-6
julia --project examples/veitchii_magma.jl drag_1e-5
julia --project examples/veitchii_magma.jl no_rotation
python examples/veitchii_magma_plot.py
```

With `n_max = 100` each rotating run takes about ten minutes on one thread, and 2.6 GB of memory.

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="panels/veitchii_magma_spectrum.svg" alt="Minus Im k2 and Re k2 of the magma ocean against forcing frequency over twice the spin, without rotation and at drag rates 1e-5 and 1e-6 per second.">
<img class="display-dark-only" src="panels/veitchii_magma_spectrum_dark.svg" alt="Minus Im k2 and Re k2 of the magma ocean against forcing frequency over twice the spin, without rotation and at drag rates 1e-5 and 1e-6 per second.">
</div>
```

**How to read the plot.** Top: the dissipation, ``-\mathrm{Im}\,k_2``. Bottom: the in-phase response, ``\mathrm{Re}\,k_2``. The frequency is in units of ``2\Omega = 1.458\times10^{-4}`` rad s⁻¹. Grey dotted: no rotation. Light blue: ``\sigma_R = 10^{-5}`` s⁻¹. Dark blue: ``\sigma_R = 10^{-6}`` s⁻¹.

**What the plot shows.**

- Without rotation the ocean has no waves in this band: ``-\mathrm{Im}\,k_2`` rises smoothly from ``3.2\times10^{-5}`` to ``8.0\times10^{-5}``.
- At ``\sigma_R = 10^{-6}`` s⁻¹ the spectrum has 11 peaks. The highest, at ``\sigma/2\Omega = 0.784`` and 0.538, reach ``-\mathrm{Im}\,k_2 = 6.4\times10^{-4}``, about ten times the value without rotation. Between the peaks the dissipation falls to ``5.6\times10^{-5}``, 1.3 times that without rotation.
- At ``\sigma_R = 10^{-5}`` s⁻¹ a wave lasts only one or two periods. The peaks merge into a smooth curve that rises from ``1.1\times10^{-4}`` to ``6.9\times10^{-4}``.
- ``\mathrm{Re}\,k_2`` changes by at most 1.4 %: the waves change the phase of the response, hardly its size.

---

### How many degrees the waves need

The Coriolis force couples each degree ``n`` to ``n \pm 1``, and the inertial waves concentrate on narrow beams that need high degrees. The script solves the band at 161 frequencies with shorter chains, and on a finer grid:

```bash
julia --project examples/veitchii_magma.jl check_n40
julia --project examples/veitchii_magma.jl check_n60
julia --project examples/veitchii_magma.jl check_n80
julia --project examples/veitchii_magma.jl check_grid      # n_max = 60, grid_tol = 1e-4
```

```@raw html
<div class="vx-fig">
<img class="display-light-only" src="panels/veitchii_magma_chain.svg" alt="Minus Im k2 at drag 1e-6 per second for chain lengths 40, 60, 80 and 100, and the relative change from the chain of 100 degrees.">
<img class="display-dark-only" src="panels/veitchii_magma_chain_dark.svg" alt="Minus Im k2 at drag 1e-6 per second for chain lengths 40, 60, 80 and 100, and the relative change from the chain of 100 degrees.">
</div>
```

**How to read the plot.** Top: ``-\mathrm{Im}\,k_2`` at ``\sigma_R = 10^{-6}`` s⁻¹ for each chain length. Bottom: its relative change from `n_max = 100`.

**What the plot shows.**

- The chain converges slowly. Against `n_max = 100`, ``\mathrm{Im}\,k_2`` changes by up to 23 % (median 5 %) at `n_max = 40`, 17 % (2.4 %) at 60 and 11 % (0.9 %) at 80.
- The peaks stay at the same frequencies from `n_max = 60` on. Their heights converge last.
- The grid is not the limit: with `grid_tol = 1e-4` (66 nodes instead of 54), ``\mathrm{Im}\,k_2`` changes by at most ``2\times10^{-4}``.

The time per run grows with the chain: 74 s at `n_max = 40`, 214 s at 80 and 314 s at 100 (161 frequencies), while the memory stays near 2.5 GB. At `n_max = 120` and 160 the solve fails in the boundary condition at the seed sphere, so the chain cannot be extended further here. Weaker drag gives narrower peaks, which probably need longer chains still.

---

### Accuracy

Every run closes its energy budget, the bulk heating against the work done by the tide, within ``3\times10^{-5}``.
