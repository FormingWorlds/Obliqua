### Frequency tables

An eccentric orbit forces the body at many frequencies σ = mΩ - s n: the Hansen tail tolerance keeps 6, 11, 23, 50,
127 and 747 modes in all at e = 0.01, 0.1, 0.3, 0.5, 0.7 and 0.9 (degree 2, orders 0 and 2). Each mode asks for the
response of the interior, the Love number k(σ) and the radial distribution of the heating. With tables on, a model
solves the spectrum of a segment at a subset of the forcing frequencies and interpolates the rest
(`response.build_table`, called from `solve_spectrum!` in `src/driver.jl`). The key `tables` of `[orbit.obliqua]`
switches them: `"auto"` (default) for Veitchii only (see [Whole column - Veitchii](@ref)), `true` for every model with
a table response (Veitchii and fluid1d-relax so far), `false` for none. A model with tables on returns radial channel
profiles, not angular maps.
Every sample is one of the requested frequencies, so the modes that were solved are exact.

#### One table per degree

Without rotation the response depends on |σ| only, through k(-σ) = conj k(σ): one table per degree over the distinct
|σ| covers every order and sign. A zero frequency (the m = 0, s = 0 mode, and m Ω = s n at synchronous rotation) is
solved on its own, at the relaxed limit, and gives Re k only.

With the Coriolis force of Veitchii (`veitchii.coriolis`) the response also depends on the order m and on the sign of σ:
one table per (n, m, sign of σ), a mode at σ < 0 solved at |σ| with the spin reversed, k(σ; Ω) = conj k(-σ; -Ω), and
one table for both signs at m = 0, where the response is even in Ω.
With `veitchii.n_max = "auto"` each of these groups is split further by frequency class (slow, inertial band, fast),
one table per class at its own chain length (see [Veitchii: chain length](@ref "Chain length")).

#### Sampling

The starting samples are the targets nearest to a grid of spacing `table_dx0` in ln σ. In every interval between
samples the target nearest the midpoint is solved and compared with the prediction made before that solve; an interval
whose test passes is accepted, one whose test fails is split and tested again. Every test solve is kept as a sample.

The prediction is a rational function of σ through all samples of a segment (AAA algorithm, `src/rational.jl`). A
damped resonance is a pole of k(σ) above the real axis (time factor exp(+iσt)), which a rational function represents
exactly, so a resonance is followed from samples on its flanks.

#### Tolerance on the sums

PROTEUS uses Im k in five sums over the modes: the heating, the spin torque, the da and de sums of the orbit model, and
the plain mean. With one weight per mode and sum (`sum_coefficients` in `src/spectrum.jl`), the error of each target is
measured against a floor equal to its share of each sum, B_j / (N |c_ij|) with B_j = sum_i |c_ij| |Im k_i|. That bounds
the error of every sum by about 2 `table_rtol_k` B_j, while a target with a small share is predicted more loosely. The
heating profile test (`table_rtol_h`) is loosened the same way. Re k is not tested.

#### Guards

- A pole of the fit below the real axis cannot belong to a passive response. When its term exceeds a tenth of a nearby
  target's tolerance, that target is tested.
- Before a table is accepted, predictions with Im k of the opposite sign to both neighbouring samples, or |k| above
  three times every sample, are tested.

#### Prior from the previous call

With `table_prior = true` (default `false`), a table starts from the support points of the rational fit to the previous call's table of the same
output folder and degree (where that response needed information: the flanks of its resonances). An interval of the
first level is accepted without a test when the table through these samples agrees with the prior at every target in it,
in k and in the heating profile; where they disagree, the interval is tested as without a prior.

The result then depends, within the table tolerances, on the earlier calls in that folder: a resumed run does not exactly
reproduce an uninterrupted one. It is therefore off by default.

#### Limits

- A feature narrower than the spacing of the starting grid that lies between samples agreeing with the fit is not
  detected; the prior carries a resonance found in one call forward to the next.
- The plotting spectrum (`spectrum = "full"`) has no Hansen weights for the sums and is solved without tables.
