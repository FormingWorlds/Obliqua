
# Running and output

This page covers how to work with the main `Obliqua.run_tides` function within Obliqua, and where the output files are stored.

---

### Loading dummy interior data

Run the code on this page from the root of the Obliqua repository with `julia --project=.`.
The example uses the mantle profile `test_mantle_mush_full_test.json` from `res/interior_data`.
The file supplies the orbital parameters and material properties.
Load it with the `Obliqua.load` module:

```julia
using Obliqua
omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, _ =
        Obliqua.load.load_interior_mush_full("res/interior_data/test_mantle_mush_full_test.json", false)
```

The loader also returns the `ncalc` value of the file, which `run_tides` does not use.
The number of sub-layers comes from `ncalc` in `[orbit.obliqua.solid]` of the configuration, and only the shooting models `solid1d` and `solid1d-mush` read it.

!!! tip 
    First let's test if the provided data is compatible.

    ```julia
    using Obliqua

    # test data validity using included data file
    ok = Obliqua.load.load_interior_mush_full("res/interior_data/test_mantle_mush_full_test.json", true)

    if ok
        print("Pass")
    else
        print("Fail")
    end

    ```

---

### Input parameters

Supply the positional arguments in the order of the call below.
For a mantle with ``N`` layers, supply ``N+1`` boundary radii in metres from the core to the surface.
Each material array contains ``N`` layer values.

| Argument | Quantity | Unit |
|:--|:--|:--|
| `omega`, `axial` | Orbital and spin angular frequency | rad/s |
| `ecc` | Eccentricity | 1 |
| `sma` | Semi-major axis | m |
| `S_mass` | Mass of the central body | kg |
| `rho` | Bulk density, both phases | kg/m³ |
| `rho_liq` | Intrinsic melt density | kg/m³ |
| `radius` | Layer boundaries | m |
| `visc`, `bulk_visc` | Shear and bulk viscosity | Pa s |
| `shear`, `bulk` | Shear and grain bulk moduli | Pa |
| `bulkd`, `bulk_liq` | Drained and melt bulk moduli | Pa |
| `phi` | Porosity: melt volume fraction | 1 |
| `perm` | Darcy permeability | m² |
| `cfg` | Configuration from `Obliqua.open_config` | |

`run_tides` needs `omega`, `axial`, `ecc`, `sma`, `S_mass` and `cfg` for every model.
The table below shows which profiles each model reads when it is the only model configured, with a viscoelastic rheology (`material_mu` and `material_k` not elastic).
A model ignores the profiles without a mark, so they may hold zeros.
If `solid1d-mush`, `solid1d-mush-relax` or `fluid1d-relax` is configured for any phase, every layer, also of another model, must follow the [input rules](../reference/rheology.md#Input-rules) of the two-phase models, for example a positive `rho_liq` and `bulk_liq`.

```@eval
using Markdown, Obliqua
profiles = ("rho", "rho_liq", "radius", "visc", "bulk_visc", "shear", "bulk", "bulkd", "bulk_liq", "phi", "perm")
models = filter(m -> haskey(Obliqua.MODEL_INPUTS, m),
                unique((Obliqua.SOLID_MODULES..., Obliqua.MUSH_MODULES..., Obliqua.FLUID_MODULES...)))
rows = ["| Model | " * join(("`$x`" for x in profiles), " | ") * " |",
        "|:--|" * repeat(":-:|", length(profiles))]
for m in models
    marks = (Symbol(x) in Obliqua.MODEL_INPUTS[m] ? "✔️" : "–" for x in profiles)
    push!(rows, "| `$m` | " * join(marks, " | ") * " |")
end
Markdown.parse(join(rows, "\n"))
```

- Where `bulk_visc` is not finite and positive, Obliqua uses `visc / (phi + 1e-15)` instead, with `phi` set to zero below `porosity_thresh`, so a model that reads `bulk_visc` then reads `phi` too.
- An interface in `[[orbit.obliqua.interfaces]]` on viscosity, porosity or permeability reads that profile to sort the layers into phases, whatever the model.
- `solid1d-equil-relax` gives the fully relaxed (equilibrium) tide, so it reads no modulus or viscosity.
- `fluid0d` and `fluid1d` take their dissipation from the configuration: the Rayleigh drag rate `sigma_R`. The marks of `fluid1d` hold for every `sigma_R_prf` but `"dynamic_interp"`: with it, `fluid1d` also compares `visc` with the melt viscosity `visc_l`, to place the drag heating.
- `interp` reads no viscosity, modulus or melt profile: it spreads the heating at the boundaries of its neighbouring segments over its own layers.

The table comes from `Obliqua.MODEL_INPUTS`, and `test/test_model_inputs.jl` checks it: a 10 % change in a marked profile changes the output, and NaN in all the others leaves it bit-identical.
For `interp` the test puts `solid0d` below and `fluid0d` above, and changes only the layers of `interp`.

### Running Obliqua

The code below calculates the permeability and the drained bulk modulus from the arrays above and calls `run_tides`.

```julia
cfg = Obliqua.open_config("res/config/all_options.toml")
cfg["params"]["out"]["path"] = abspath("out")
mkpath(cfg["params"]["out"]["path"])
perm = Obliqua.interior.get_permeability(phi, cfg)
perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
bulkd = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)
bulk_visc = zeros(length(rho))
rho_liq = zeros(length(rho))
bulk_liq = zeros(length(rho))
power_prf, power_blk, nmk, σ_range, LNk = Obliqua.run_tides(
    omega, axial, ecc, sma, S_mass, rho, rho_liq, radius, visc, bulk_visc, shear, bulk,
    bulkd, bulk_liq, phi, perm, cfg
)
```

A zero `bulk_visc` selects the default bulk viscosity.
Julia then warns that `bulk_visc` is not positive, which is expected here.
The file `all_options.toml` selects `solid1d-relax`, `interp` and `fluid1d`, which have no melt flow and ignore `rho_liq` and `bulk_liq`.
For a [model with melt flow](../reference/rheology.md#Two-phase-layers), supply the melt density in kg/m³ and the melt modulus in Pa.

The example writes `out/<timestamp>_obliqua.nc` under the current directory.
The value of `params.out.time` sets the timestamp.
Use a separate output directory for each run at the same time.
The literal path `"out"` in the configuration selects the package output directory.
An absolute path selects the directory you specify.

---

### Output and results

In addition to the NETCDF datafile, the immidiate output of the function includes the specific power profile (W/kg), the total power (W), the tidal modes (n,m,k), the forcing frequencies per mode (rad/s), and the complex tidal k-Love number per mode. This is all the information needed within the PROTEUS framework, and as such omits additional file reading overhead. The heating profiles in the NETCDF file (`P_T_s_prf`, one per mode) are in W/m³. The tree below outlines the purpose of the main files and subfolders:

```bash
Obliqua/
├── 📂 out/
|   └── 📄 <timestamp>_obliqua.nc
│   └── 🖼️ other plots
├── 📂 res/
│   └── 📂 config/
|       └── 📄 all_options.toml
├── 📂 examples/
│   └── 📄 visualize_output.ipynb
```

!!! warning
    `run_tides` checks the heating before it writes the output. It stops with the `DomainError` "Negative net tidal heating in a shell (W/m³)" when the heating of a shell, summed over all modes, is below ``-10^{-10}`` times the mean heating of the mantle. This can happen when the interior contains a mush layer, mostly with a one-dimensional solid model (`solid1d`, `solid1d-relax` or `solid1d-mush-relax`).

!!! tip
    Use the included `examples/visualize_output.ipynb` Jupyter notebook to visualize the output of the model. The notebook reads the NETCDF file and generates plots of the tidal response, power distribution, and other relevant quantities! All output is saved to the `out` folder.
