# Troubleshooting
This page lists common problems with Obliqua and how to fix each one. Find the heading that matches what you see.

### Julia version is incompatible / Errors about OpenSSL library
Julia 1.12 shipped an OpenSSL library that was incompatible with Python, which previously required pinning Obliqua to Julia 1.11. Obliqua now targets Julia 1.13 by default; whether the same OpenSSL/Python conflict resurfaces under 1.13 has not been separately verified here, since it depends on how your Python environment is set up. If you see OpenSSL-related errors when running Obliqua alongside Python on 1.13, fall back to Julia 1.11 using the `juliaup` command:
```bash
juliaup status        # Show the versions you have installed
juliaup add 1.11      # Install Julia 1.11
juliaup default 1.11  # Make 1.11 your default version of Julia
julia --version       # This should say 1.11.*
```

After following these steps, try installing Obliqua again.

### Julia errors on start, potentially referencing the CURL library
It is important that the shell environment variable `LD_LIBRARY_PATH` is
not set when running Obliqua. This will cause Julia to use the wrong libraries, which will causes problems. You can unset this variable or reset using either of the following commands
```bash
unset LD_LIBRARY_PATH
export LD_LIBRARY_PATH=""
```
If this does not help, it's possible that you are using a Julia distribution provided by your system package manager. It's important that you only use Julia distributed from the official website.

### A run with a melt above a solid stops at the solid
The error names "the Love numbers (k, h, k', h') of the solid below the melt".
It then says that they are not finite, break k' = k - h, or give energy to the tide.
A melt above a solid needs the load Love numbers of the solid, and these obey ``k'_n = k_n - h_n``.
The shooting solvers `solid1d` and `solid1d-mush` can break this rule in soft or porous layers, and can give a solid that feeds the tide.
1. Set `module_solid` to `solid1d-relax`, or to `solid1d-mush-relax` for a porous solid.
2. If `module_mushy` is `solid1d-mush`, set it to `solid1d-mush-relax` too.
3. If the relaxation solver itself stops, use smaller cells (`dr_min` and `dr_max`).
4. If a number is not finite, look for a zero, a negative number or NaN in the density, the viscosity and the moduli of the solid.
See [Melt above a solid](../explanation/melt_on_solid.md).

### The heat of the solid and of the melt is not the tidal work
The error says that the heat of the solid and of the melt "is not the tidal work -Im k".
The friction integral of the melt is too coarse for its lowest layer, or the round-off of ``k_n`` is too large.
This can happen for a degree above 5, a solid smaller than 10 % of the planet radius, a ``k_n`` of the solid above 300, or a frequency below 10⁻¹² rad/s.
With a frozen mush (`module_mushy = "none"`) the limits are 30 % of the radius, a ``k_n`` of 10 and 10⁻⁹ rad/s.
Use thinner layers at the bottom of the melt. If the error stays, leave out the highest degrees of `n`.
