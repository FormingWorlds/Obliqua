
### Post-processing

This page explains how Obliqua turns the results of the interior models into
the Love number and the tidal heat of the planet. The models give normalized
quantities, so the last step scales them with the tidal potential of the
orbit. The interior is cut into segments, runs of neighbouring layers of one
phase.

The Love number of the planet is the sum of the parts of its segments.
A melt and the solid below it are solved together, because the melt
presses on the solid and the solid moves the floor of the melt. Each of
the two then has its own part with its own heat. The page
[Melt above a solid](melt_on_solid.md) explains this. A solid lid above
a melt is not coupled to it. For a deep melt layer below a thick solid,
use a whole-column model (`fluid1d-relax`).

Next we shall construct the global heating profile and bulk heating. For
the latter we require the imaginary part of the global tidal Lovenumber

```math
-\Im[k_n(\sigma)]
```

If earlier we had define the spectrum "full" then at this point we shall
assume that $k=1$ and determine the corresponding Hansen coefficient
(note that we have to make this assumption here since there is no
meaningful choice for $k$ since we picked an arbitrary forcing frequency
range.) 

$$X_1^{-(n+1),m}(e)$$ 

and normalization

```math
A_{n,m,1} = (2 - \delta_{m,0}\delta_{1,0}) (1 - \delta_{m,0}\delta_{1<0}) \sqrt{\frac{2 {\times 2\pi}}{2n+1}\frac{(n-m)!}{(n+m)!}} P_n^m(0) X_1^{-(n+1),m}(e).
```

The tidal potential is

$$U_{n,m,1} = \frac{GM}{a} \left(\frac{R}{a}\right)^n A_{n,m,1}(e)$$ 

The prefactor is $$\text{prefactor} \, = \frac{(2n + 1)R}{8πG} \sigma$$. The
normalized heating profile is then simply

$$H(r, \sigma) = \tilde{H}(r, \sigma) \times |U_{n,m,1}|^2$$ 

where $\tilde{H}(r, \sigma)$ is the unormalized heating profile returned by
the black box tides models. The global heating follows from

$$H(\sigma) = \text{prefactor} \times (-\Im[k_n(\sigma)]) \times |U_{n,m,1}|^2$$

If instead we had defined the spectrum "adaptive" then at this point we
will loop over the $(n,m,k)$-pairs and determine all heating based on
the most general expressions without making any assumptions (actually,
we still assume co-planarity, hence no obliquity tides :o). For every
pair we have 

$$X_k^{-(n+1),m}(e)$$ 

and normalization

$$A_{n,m,k} = (2 - \delta_{m,0}\delta_{k,0}) (1 - \delta_{m,0}\delta_{k<0}) \sqrt{\frac{2 {\times 2\pi}}{2n+1}\frac{(n-m)!}{(n+m)!}} P_n^m(0) X_k^{-(n+1),m}(e).$$

The tidal potential is

$$U_{n,m,k} = \frac{GM}{a} \left(\frac{R}{a}\right)^n A_{n,m,k}(e)$$ 

The prefactor is 

$$\text{prefactor} \, = \frac{(2n + 1)R}{8πG} \sigma$$ 

The normalized heating profile is then simply

$$H(r, \sigma) = \tilde{H}(r, \sigma) \times |U_{n,m,k}|^2$$ 

where $\tilde{H}(r, \sigma)$ is the unormalized heating profile returned by
the black box tides models. The global heating follows from

$$H(\sigma) = \text{prefactor} \times (-\Im[k_n(\sigma)]) \times |U_{n,m,k}|^2$$

The 1D models obtain $\tilde{H}$ from a sum over colatitude in steps of
20 degrees that gives the poles no weight. With `enforce_ec = true` the
total heat does not depend on this sum. The heat of a single layer
differs by at most 0.7 % from that of an exact integral, for a solid
mantle at $e = 0.05$.

Finally, in both spectrum cases, the heating rates can be integrated
across the forcing frequency domain 

$$H(r) = \int H(r, \sigma) d\sigma$$

and 

$$H = \int H(\sigma) d\sigma$$ 

(note the integral is actually just a
sum, given the discrete finite set of forcing frequencies.) The
resulting heating profile and global heating rates can be (and should
be!) compared through integration of the radial heating profile. The two
should match. The heating of each segment, integrated over its volume,
is the tidal work of that segment's part of the Love number. With `enforce_ec = true`, `run_tides` stops if the two rates
differ by more than a fraction of $10^{-10}$. With `enforce_ec = false`,
a difference from the numerical error of the tidal models can remain.
For coupling to orbital dynamics we also return
the tidal Lovenumbers $k_n(\sigma)$ and corresponding forcing
frequencies $\sigma$.
