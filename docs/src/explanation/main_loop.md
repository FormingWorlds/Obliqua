
### Main loop

Now that the user is able to interface with Obliqua, we will shift our
focus to the inner workings of the main function. Before starting the
main iteration, Obliqua checks if all required configuration parameters
are specified. Subsequently, it loads the configuration into the
variables used by the code. Some configuration parameters may be set to
"none", the function `nothing_if_none` converts these strings to nothing
type elements in Julia. The interior arrays are then converted to the
working precision `prec` (`Float64`; `constants.jl` can switch it to a
higher precision for difficult discontinuities).

### Segments

The interior is subdivided into so-called "segments". These segments are
identified based on their local viscosity, any segment below the
liquidus viscosity is liquid, and above the solidus is solid. In between
these the formalism employed is mush. Notably, the advised choice it
setting the solidus viscosity to $\sim 10^{5}$ Pa s, allowing for
solid-like viscous dissipation and compaction to characterize the
dissipation in the mush. Only at very low viscosities does one expect
fluid waves, as such the liquidus may be set to as low as $\sim 10^2$ Pa
s. To bridge the region between these models one can either further
extend the solid formalism, or use the "interp" model in the mush,
allowing for a more smooth transition in the heating profile.

### Core

The code assumes a uniform core. The effects on the local gravity are
calculated and the density for the fluid density contrast are set.

### $k$-range

The tidal potential can be expanded in an infinite sum of spherical
harmonic terms with some degree $n$, order $m$, and harmonic $k$
(integer values). The user has the option the provide these quantities
in the configuration. However, specifically the $k$-range may also be
determined by the code. The desired range increases with eccentricity.
The Hansen coefficients $X_k = X^{-(n+1), m}_k(e)$ are computed by FFT
over the mean anomaly, for any eccentricity below 1 (see
[Forcing Frequency](@ref)). In the adaptive spectrum, unless `s_min` and
`s_max` are set, the range $K = [k_\mathrm{lo}, k_\mathrm{hi}]$ is chosen
by trimming modes from both ends of that spectrum.

Each mode $k$ gets the weight

```math
w_k = (1 + |k|)\, X_k^2 .
```

The two terms measure what a mode adds to the tide:

- $X_k^2$ is proportional to $|U_{n,m,k}|^2$, the square of the tidal
  potential of mode $k$ (see [Tidal potentials](@ref)).
- $|k| X_k^2$ tracks the heating of mode $k$. The heating is
  $H_k \propto \sigma_k\,(-\mathrm{Im}[k_n(\sigma_k)])\,X_k^2$ with
  $\sigma_k = m\Omega - k\,n_\mathrm{orb}$. The Love number is not known
  before the solve, so the weight assumes a frequency-independent phase
  lag (constant $\mathrm{Im}[k_n]$). Then $H_k \propto |\sigma_k| X_k^2$,
  and in the tails of the spectrum ($|k|\,n_\mathrm{orb} \gg m\Omega$)
  $|\sigma_k| \propto |k|$. The spin rate is left out, so the range
  depends only on $e$, $n$ and $m$.

With $W = \sum_k w_k$ the total weight and $\varepsilon$ the config value
`hansen_tail_tol` (default $10^{-6}$), $K$ is the smallest range for which
the weight left out on each side is below $\varepsilon W$:

```math
\sum_{k < k_\mathrm{lo}} w_k < \varepsilon\, W ,
\qquad
\sum_{k > k_\mathrm{hi}} w_k < \varepsilon\, W .
```

In practice modes are removed one at a time from the low end, then from
the high end, for as long as the removed weight on that side stays below
$\varepsilon W$. At most $2\varepsilon$ of the weight is dropped in
total. For $m = 0$ the spectrum is symmetric in $k$; only $k \geq 0$ is
kept, up to the larger of $|k_\mathrm{lo}|$ and $k_\mathrm{hi}$, and the
mirrored modes are counted twice. A circular orbit gives the single mode
$k = m$.

The cut-off bounds the weight, not the heating itself: if
$\mathrm{Im}[k_n]$ peaks at a frequency in the tail (a resonance), the
heating left out can exceed $\varepsilon$ of the total. A smaller
`hansen_tail_tol` widens $K$.

For a synchronous planet the default tolerance has two effects:

- **Below $e \approx 2.5 \times 10^{-4}$.** All heating modes fall below the tolerance and the computed tidal heat is zero. The true heat there is less than about $10^{-5}$ of the heat at $e = 0.1$.
- **Between $2.5 \times 10^{-4}$ and $2.5 \times 10^{-3}$.** At least 87 % of the heat is kept.

For testing convenience Obliqua includes three modes: "full",
"adaptive" and "legacy" (LovePy-compatible). In principle, one should use "full" to test the tidal
calculation over a large range of forcing frequencies, and use
"adaptive" when using Obliqua with a PROTEUS-like framework. The former
will determine the planet response to all relevant forcing frequencies
and assumes $k = 1$ for every forcing frequency, while the latter only
calculates the response at the exact forcing frequencies excited by the
specific orbital configuration using $K$.

### Forcing frequency

The forcing frequencies $\sigma$ are simply obtained for every order $m$
and harmonic $k$ as 

```math
\sigma = m \Omega - k \omega.
```

### Complex shear modulus

The rheology of every layer enters through its complex moduli
$\tilde\mu(\sigma)$ and $\tilde\kappa(\sigma)$, computed per forcing
frequency from the unrelaxed modulus and the viscosity. Obliqua offers
Maxwell, Andrade, Burgers and Sundberg-Cooper (elements in series, whose
compliances add), Voigt and Newton (parallel and purely viscous limits),
and a purely elastic option, chosen separately for shear (`material_mu`)
and bulk (`material_k`). Andrade adds transient creep with exponent
$\alpha$ to the Maxwell body; Burgers adds a Kelvin-Voigt element with
compliance $\Delta/\mu$ and viscosity $\eta_K$, which gives a relaxed
plateau $\mu/(1+\Delta)$ and an attenuation peak at
$\sigma = \mu/(\Delta\eta_K)$; Sundberg-Cooper has both. For example,
the Andrade modulus is

```math
\tilde{\mu}(\sigma) =
\frac{\mu}{
1 + (\mathrm{i}\sigma\eta/\mu)^{-\alpha}\Gamma(1+\alpha)
  + (\mathrm{i}\sigma\eta/\mu)^{-1}},
```

with $\Gamma$ the Gamma function; without the $\alpha$ term this is the
Maxwell modulus. All formulas are on the [Rheology](@ref) page.

### Stages, models per phase and threads

`run_tides` (`src/Obliqua.jl`) runs as a sequence of stages:

1. **Configuration** (`read_config`, `src/config.jl`): values and defaults of the keys registered in `CONFIG_KEYS`;
   unknown keys under `[orbit.obliqua]` are reported, and experimental options (`EXPERIMENTAL`) raise an error.
2. **Interior** (`interior.prepare_profiles`, `interior.planet_structure`, `interior.classify_layers`,
   `src/interior.jl`): interior arrays in solver precision, core mass, shell volumes, gravity, and the phase of every
   layer (solid, mush or fluid) from the phase interfaces.
3. **Spectrum** (`build_spectrum`, `src/spectrum.jl`; `complex_moduli`, `src/rheology.jl`): modes (n, m, s), forcing
   frequencies, Hansen coefficients, and the complex moduli of every layer at those frequencies.
4. **Segments** (`src/segments.jl`): neighbouring layers of one phase form a segment, thin segments are smoothed away
   (`get_layers`), and each segment gets the model of its phase (`assign_segments`). Neighbouring segments whose
   model can solve several phases in one call (`spans` in `MODEL_INFO`: `solid1d-mush`, `solid1d-mush-relax`,
   `fluid1d-relax`, `veitchii`) are merged into one segment, labelled by its phases (e.g. `"solid+mush"`). Each segment is then solved for the Love numbers and heating of
   every mode (`solve_segments`). Most models are solved per frequency; a mode that occurs twice is solved once, and the
   frequencies run on the Julia threads (`julia -t N`, `src/driver.jl`), with BLAS on one thread meanwhile, so the
   result does not depend on the number of threads or CPUs. Veitchii, and fluid1d-relax with `tables = true`, solve
   the whole spectrum of their segment in one call ([Frequency tables](@ref)).
   A melt and the solid below it are solved together ([Melt above a solid](melt_on_solid.md)).
5. **Stacking** (`stack_segments`, `check_lovenumbers`, `passivity_clamp!`, `src/segments.jl`): the total Love number
   is the sum of the parts of the segments. A total that is NaN or infinite stops the run with an error that
   names the row, the mode and the frequency. The total is then checked for passivity.
6. **Output** (`src/output.jl`): forcing amplitudes, tidal power per mode, heating profile, netCDF file. Angular
   heating maps are kept only when a model returns them or `store_3D` is set.

#### Phase interfaces

The phases follow from a list of interfaces, each naming the phase below and above it and a criterion on one layer
quantity:

```toml
[[orbit.obliqua.interfaces]]
    lower    = "solid"
    upper    = "mush"
    variable = "porosity"     # viscosity, porosity, permeability or radius (layer centre)
    value    = 1e-5

[[orbit.obliqua.interfaces]]
    lower    = "mush"
    upper    = "fluid"
    variable = "viscosity"
    value    = 1e8
```

A layer strictly on the upper side of an interface (smaller viscosity; larger porosity, permeability or radius)
belongs to its upper phase, strictly on the other side to its lower phase; a layer is solid if it lies below an
interface whose lower phase is solid, else fluid if it lies above one whose upper phase is fluid, else mush. The list
is required; the example configurations set solid | mush and mush | fluid at two viscosities. The labels are per layer
and need not be contiguous; the whole-column models (`fluid1d-relax`, Veitchii) classify the column themselves on the
continuous profile.
