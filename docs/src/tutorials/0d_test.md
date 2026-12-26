
# Zero-dimensional test case: The Moon

This is a simple test case to demonstrate the use of Obliqua for a zero-dimensional model of the Moon. We will create a basic data lookup table for the Moon's tidal ``k``-Love number response. 

---

### Prerequisite

- Ensure that you have the `Obliqua` package installed.

---

### Creating the data file

Use your favourite file editor IDE to create a new file called `0d_test_moon.json` in the `res/interior_data` directory of the Obliqua package. The data file should be a JSON file with the following structure:

```json
{
    "omega": 1e-06,
    "axial": 1e-06,
    "ecc": 0.1,
    "sma": 18200000.0,
    "S_mass": 6e+24,
    "density": [3500.0, 3500.0],
    "radius": [480000.0, 995613.0, 1650000.0],
    "visc": [1e+22, 100.0],
    "shear": [65857968278.256905, 10.0],
    "bulk": [147739735943.7933, 1000000000.0],
    "phi": [0.0, 1.0],
    "ncalc": 100
}
```

| Key | Meaning | Unit |
|:--|:--|:--|
| `omega`, `axial` | Orbital and axial rotation frequency | rad/s |
| `ecc` | Orbital eccentricity | 1 |
| `sma` | Semi-major axis | m |
| `S_mass` | Mass of the central body | kg |
| `density` | Density of the solid mantle, then of the molten crust | kg/m³ |
| `radius` | Outer radius of the iron core, the solid mantle and the molten crust | m |
| `visc` | Viscosity of the 2 layers | Pa s |
| `shear`, `bulk` | Shear and bulk modulus of the 2 layers | Pa |
| `phi` | Porosity (melt volume fraction) of the 2 layers | 1 |
| `ncalc` | Number of calculation points, not used by the script below | 1 |

The values provided here reflect a partially molten Moon, with a fluid iron core, a solid mantle, and a molten crust. The data file also needs the orbital parameters. The full spectrum sets its own forcing frequencies, so `omega` and `axial` have no effect here. The values of `ecc`, `sma` and `S_mass` set the strength of the forcing and therefore the heating, but not the Love numbers.

---

### The configuration file

The configuration file should be a TOML file with the following structure:

```toml
title = "Moon"                      # Given title for the configuration file
version = "1.0"

[params]
    [params.out]
        path        = "out"         # Set the outpath for the output files
        time        = 0.0
        logging     = "INFO"
        plot_fmt    = "png"

# Orbital system
[orbit]
    [orbit.obliqua]
        store_3D    = false
        enforce_ec  = false
        optimize_scales = false
        solid_shell = false

        min_frac    = 0.05
        visc_l      = 1e2
        n           = [2]
        m           = [0, 2]
        spectrum    = "full"        # Specify the use of the full spectrum 
        N_sigma     = 100           # Set the number of probe forcing frequencies
        p_min       = -8            # Set the shortest probe forcing period (in log10(kyr))
        p_max       = 4             # Set the longest probe forcing period (in log10(kyr))
        s_min       = "none"
        s_max       = "none"
        
        material_mu = "andrade"     # Set the rheological model to use for the shear modulus
        material_k  = "andrade"     # Set the rheological model to use for the bulk modulus
        alpha       = 0.3           # Set the Andrade power-law exponent.

        module_solid = "solid0d"    # Set the tidal model to use for the solid layer
        module_mushy = "none"       
        module_fluid = "fluid0d"    # Set the tidal model to use for the fluid layer

        [[orbit.obliqua.interfaces]]        # layers more viscous than 1e21 Pa s are solid
            lower    = "solid"
            upper    = "mush"
            variable = "viscosity"
            value    = 1e21

        [[orbit.obliqua.interfaces]]        # layers less viscous than 1e3 Pa s are fluid
            lower    = "mush"
            upper    = "fluid"
            variable = "viscosity"
            value    = 1e3

        [orbit.obliqua.solid]
            ncalc       = 100
            dr_min      = 300
            dr_max      = 3000
            core        = "liquid"
            core_props  = "core"
            inertial_terms = true
            dbulk_power = 0.5
            porosity_thresh = 3e-2

        [orbit.obliqua.fluid]
            sigma_R     = 2e-3      # Specifiy the Rayleigh drag coefficient for the fluid layer
            sigma_R_inf = 1e-3
            sigma_R_prf = "dynamic_interp"
            H_R         = 1e5
            efficiency  = 1e0

        [orbit.obliqua.mushy]
            b_width     = 5e-1
            t_width     = 3e-2

[struct]
    core_density = 7822.0
    core_shear   = 0.0
    core_bulk    = 5e11

[interior_energetics]
    grain_size   = 0.1
```

Create it in the `res/config` directory of the Obliqua package and name it `moon_config.toml`. Key parameters to note are the `module_solid`, `module_mushy`, and `module_fluid` parameters, which specify the tidal model to use for the solid, mushy, and fluid layers, respectively. In this case, we are using the `solid0d` model for the solid layer and the `fluid0d` model for the fluid layer. The mushy layer is not used in this test case. We are also using the `andrade` rheological model for both the shear and bulk moduli. For the full spectrum, we are using 100 probe forcing periods, which are logarithmically spaced between 10⁻⁸ and 10⁴ kyr. 

Note that many of the parameters in the configuration file are not used in this test case, but are required for the `Obliqua.run_tides` function to work. They are left as the default values found in the `all_options.toml` configuration file.

### Running the test case

With these files in place, we can now run the test case. Create a new Julia script called `run_moon.jl` in the root directory of the Obliqua package with the following content:

```julia
using Obliqua

# Load configuration
cfg = Obliqua.open_config("res/config/moon_config.toml")
cfg["params"]["out"]["path"] = abspath("out")
mkpath(cfg["params"]["out"]["path"])

# Load interior model
omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
    Obliqua.load.load_interior_mush_full("res/interior_data/0d_test_moon.json", false)

# Extract mush zone properties
perm      = Obliqua.interior.get_permeability(phi, cfg)
perm, phi = Obliqua.interior.limit_porosity(perm, phi, cfg)
bulkd     = Obliqua.interior.get_drained_bulk(bulk, phi, cfg)

# Run tidal calculation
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
Neither `solid0d` nor `fluid0d` has melt flow, so they ignore `rho_liq` and `bulk_liq`.
For a [model with melt flow](../reference/rheology.md#Two-phase-layers), supply the melt density in kg/m³ and the melt modulus in Pa.

!!! check 
    The filetree should look like this: 

    ```bash
    Obliqua/
    ├── 📂 res/
    │   ├── 📂 config
    |   │   └── 📄 moon_config.toml
    │   └── 📂 interior_data
    │       └── 📄 0d_test_moon.json
    ├── 📄 run_moon.jl
    ```

Run the script using 

```bash
julia --project run_moon.jl
```

---

### Expected output

At this point, the function will return several outputs in the terminal:

```bash
[ Info: Loading interior from JSON file: /path/to/Obliqua/res/interior_data/0d_test_moon.json
[ Info: Using configuration 'Moon'
[ Info: Using (n, m, k) = (2, 0, 1) for full spectrum.
[ Info: Writing results to /path/to/Obliqua/out/0_obliqua.nc
[ Info: Expected bulk heating: 4.329648825324525e22
[ Info: Obtained bulk heating: 4.329648825324524e22
```

First, Obliqua will load the interior data and the configuration file. Next it will decide on which modes to include in the calculation. In this case, we are using the full spectrum, which restricts to the same mode for all forcing frequencies. Finally, the results are written to a NetCDF file in the `out` directory. The expected bulk heating is also printed to the terminal, which is the total tidal dissipation rate in Watts. However, this is not relevant for the full spectrum. The obtained bulk heating is also printed, which is the total radially integrated tidal dissipation rate from the heating profile in Watts. It should match the expected value: a zero-dimensional model does not resolve where in a layer the energy is dissipated, so the tidal work of the solid layer is spread evenly over its volume, and likewise for the fluid layer.

Let us now run the `examples/visualize_output.ipynb` notebook to visualize the results. The output should look like this:

![Imaginary part of the Love number k2 of the solid mantle and of the melt against the forcing frequency, for the Moon.](panels/0d.png)

Here we see the imaginary part of the tidal ``k``-Love number as a function of the forcing frequency. We see both the solid and fluid contributions to the tidal response. The solid contribution is dominant at low frequencies, while the fluid contribution is dominant at high frequencies. This is the expected behaviour for a partially molten Moon.

The melt also [presses on the mantle](../explanation/melt_on_solid.md).
Here it has the density of the mantle, so its weight almost cancels the pull of the tide on the mantle.
The solid contribution is then small, except at the lowest frequencies.

For the tidal response of a planet with a magma ocean, see [Farhat et al. (2025)](../reference/bibliography.md#Fluid-tides).
