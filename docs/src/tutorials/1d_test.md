

# One-dimensional test case: The Earth

This is an advanced test case to demonstrate the use of Obliqua for a one-dimensional model of the Earth. We will create a basic data lookup table for the Earth's tidal ``k``-Love number response, and map out the radial distribution of the tidal dissipation. 

---

### Prerequisite

- Ensure that you have the `Obliqua` package installed.
- Attempt the zero-dimensional test case first.

---

### Creating the data file

This time the interior data will be provided, so it can simply be loaded using the `Obliqua.load` module. The file we will use is `res/interior_data/1d_test_earth.json`. 

---

### The configuration file

The configuration file should be a TOML file with the following structure:

```toml
title = "Earth"                     # Given title for the configuration file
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
        enforce_ec  = true          # Enable enforce energy conservation to clean up the tidal response at low frequencies
        optimize_scales = false
        solid_shell = false

        min_frac    = 0.05          # Set 5% of the radius as the minimum fraction of the radius to consider for the tidal response
        visc_l      = 1e2           # Set the liquid viscosity to 100 Pa s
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


        module_solid = "solid1d-relax"    # Set the tidal model to use for the solid layer
        module_mushy = "interp"     # Use interpolation for the mushy layer
        module_fluid = "fluid1d"    # Set the tidal model to use for the fluid layer

        [[orbit.obliqua.interfaces]]        # layers more viscous than 5e6 Pa s are solid
            lower    = "solid"
            upper    = "mush"
            variable = "viscosity"
            value    = 5e6

        [[orbit.obliqua.interfaces]]        # layers less viscous than 5e4 Pa s are fluid
            lower    = "mush"
            upper    = "fluid"
            variable = "viscosity"
            value    = 5e4

        [orbit.obliqua.solid]
            ncalc       = 100
            dr_min      = 10        # For relaxation models, set the minimum radial step size to 10 m
            dr_max      = 3000      # For relaxation models, set the maximum radial step size to 3000 m
            core        = "liquid"  # Set the core solution vector to be liquid
            core_props  = "core"    # Use core properties specified below for the core solution vector
            inertial_terms = true   # Include inertial terms in the tidal calculation
            dbulk_power = 0.5
            porosity_thresh = 3e-2

        [orbit.obliqua.fluid]
            sigma_R     = 2e-3      # Rayleigh drag at the interface
            sigma_R_inf = 1e-3      # Rayleigh drag in the bulk fluid
            sigma_R_prf = "dynamic_interp"      # Use the detailed radial dissipation profile
            H_R         = 1e5       # The scale height associated with dissipation in the fluid layer
            efficiency  = 1e0

        [orbit.obliqua.mushy]
            b_width     = 5e-1      # Arbitrary smoothing width for the mushy layer from the solid
            t_width     = 3e-2      # Arbitrary smoothing width for the mushy layer from the fluid

[struct]
    core_density = 10738.33         # Core density used for the core solution vector. This is close to the mean density of the Earth's core.
    core_shear   = 0.0
    core_bulk    = 5e11

[interior_energetics]
    grain_size   = 0.1
```

Create it in the `res/config` directory of the Obliqua package and name it `earth_config.toml`. Key parameters to note are the `module_solid`, `module_mushy`, and `module_fluid` parameters, which specify the tidal model to use for the solid, mushy, and fluid layers, respectively. In this case, we are using the `solid1d-relax` model for the solid layer and the `fluid1d` model for the fluid layer. We are also using the `andrade` rheological model for both the shear and bulk moduli. For the full spectrum, we are using 100 probe forcing periods, which are logarithmically spaced between 10⁻⁸ and 10⁴ kyr. 


### Running the test case

With these files in place, we can now run the test case. Save the code below as `run_earth.jl` in the root directory of the Obliqua package.

```julia
using Obliqua

# Load configuration
cfg = Obliqua.open_config("res/config/earth_config.toml")
cfg["params"]["out"]["path"] = abspath("out")
mkpath(cfg["params"]["out"]["path"])

# Load interior model
omega, axial, ecc, sma, S_mass, rho, radius, visc, shear, bulk, phi, ncalc =
    Obliqua.load.load_interior_mush_full("res/interior_data/1d_test_earth.json", false)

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
None of `solid1d-relax`, `interp` and `fluid1d` has melt flow, so they ignore `rho_liq` and `bulk_liq`.
For a [model with melt flow](../reference/rheology.md#Two-phase-layers), supply the melt density in kg/m³ and the melt modulus in Pa.

!!! check 
    The filetree should look like this: 

    ```bash
    Obliqua/
    ├── 📂 res/
    │   ├── 📂 config
    |   │   └── 📄 earth_config.toml
    │   └── 📂 interior_data
    │       └── 📄 1d_test_earth.json
    ├── 📄 run_earth.jl
    ```

We can now run the script using 

```bash
julia --project run_earth.jl
```

---

### Expected output

At this point, the function will return several outputs in the terminal:

```bash
[ Info: Loading interior from JSON file: /path/to/Obliqua/res/interior_data/1d_test_earth.json
[ Info: Using configuration 'Earth'
[ Info: Using (n, m, k) = (2, 0, 1) for full spectrum.
[ Info: Writing results to /path/to/Obliqua/out/0_obliqua.nc
[ Info: Expected bulk heating: 1.5060924518165388e14
[ Info: Obtained bulk heating: 1.5060924518165394e14
```

First, Obliqua will load the interior data and the configuration file. Next it will decide on which modes to include in the calculation. In this case, we are using the full spectrum, which restricts to the same mode for all forcing frequencies. Finally, the results are written to a NetCDF file in the `out` directory. The expected bulk heating is also printed to the terminal, which is the total tidal dissipation rate in Watts. However, this is not relevant for the full spectrum. The obtained bulk heating is also printed, which is the total radially integrated tidal dissipation rate from the heating profile in Watts, and should match the expected value for zero-dimensional and one-dimensional models, because `enforce_ec = true` scales the heating profile to the tidal work.

Let us now run the `examples/visualize_output.ipynb` notebook to visualize the results. The output should look like this:

![Imaginary part of the Love number k2 of the solid mantle, the mush and the melt against the forcing frequency, for the Earth.](panels/1d.png)

Here we see the imaginary part of the tidal ``k``-Love number as a function of the forcing frequency, with one line each for the solid, the mush and the melt (`fluid` in the plot). The solid contribution is the largest below about 2 × 10⁻⁷ rad/s and above about 2 × 10⁻³ rad/s, and the melt contribution is the largest in between. In addition, we observe high frequency resonances in the tidal response.

The melt and the solid are solved [together](../explanation/melt_on_solid.md), and the mush between them moves with the solid. Obliqua warns that this mush has no tidal model: `interp` is a [rough rule](../explanation/melt_on_solid.md#A-mush-between-the-melt-and-the-solid) for its heat.




