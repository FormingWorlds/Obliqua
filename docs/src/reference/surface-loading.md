
### Reference (6)

# Surface Loading

A Love number is the response of a planet to one forcing at its surface. This page gives the boundary conditions at the surface ($r = R$) for an external gravity potential, a mass load, a tangential traction and a surface pressure, and the Love numbers that follow. The last part gives the equations for a melt above a solid. They set how the two share the tidal heat.

### General Boundary Conditions
For a given degree $n$, the boundary conditions for the state vector components $y_i$ are summarized in the following table:

| State Function | External Potential ($U$) | Mass Load ($\zeta_n$) | Traction ($\tau$) | Pressure ($P$) |
| :--- | :--- | :--- | :--- | :--- |
| **$y_3(R)$** (Normal Stress) | $0$ | $-g_e \zeta_n$ | $0$ | $-P_n$ |
| **$y_4(R)$** (Tangential Stress) | $0$ | $0$ | $\tau_n$ | $0$ |
| **$y_6(R)$** (Potential Stress) | $\frac{2n+1}{R} U_n$ | $4\pi G \zeta_n$ | $0$ | $0$ |

No $y_5$ term appears in the third row: in Obliqua's convention $y_6$ is already the combined "potential stress" variable of [Takeuchi and Saito (1972)](bibliography.md#Viscoelastic-tides), whose own radial equation has no coupling back to $y_5$, so the surface condition is a direct statement about $y_6(R)$ alone (see [Solid-Phase](@ref) for the underlying motion matrix).

By expressing a surface mass load $\zeta_n$ as an equivalent external potential $U'$, where $\zeta_n = \frac{2n + 1}{4 \pi G R} U'_n$, the system simplifies to:

$$\begin{aligned}
y_{3}(R)   &= - \frac{(2n + 1)g_e}{4 \pi G R}\, U'_n - P_n \\
y_{4}(R)   &= \tau_n \\
y_{6}(R)   &= \frac{2n+1}{R} \left(U_n + U'_n \right)
\end{aligned}$$ 

### Calculation of Love Numbers
In `Obliqua`, Love numbers are non-dimensionalized by setting the forcing terms to either $1$ (present) or $0$ (absent).
*   **Tidal Love Number (TLN):** Calculated by setting $(U, U', \tau, P) = (1, 0, 0, 0)$.
*   **Load Love Number (LLN):** Calculated by setting $(U, U', \tau, P) = (0, 1, 0, 0)$.

Setting $U=1$ allows us to determine the intrinsic response of the planet; the final physical solution is obtained by scaling these non-dimensional Love numbers by the actual tidal potential $U_{n,m,k}$ of the system.

---

### Melt above a solid
The page [Melt above a solid](../explanation/melt_on_solid.md) explains the physics; this section gives the equations.

A solid of radius ``a`` has a melt above it with its surface at ``b`` (``b = R`` without a lid).
With ``g_a`` the gravity at ``a``, the numbers ``k, h, k', h'`` of the solid are its tidal and load Love numbers of degree ``n`` at its own surface.
``h`` is ``g_a`` times the radial displacement for a unit potential.
The solid feels the potential ``E`` from outside and the load ``L`` of the melt.
The potential ``P`` at its surface (not the pressure of the table above) and ``g_a`` times its relief, ``S``, are

```math
P = (1 + k)\,E + (1 + k')\,L, \qquad S = h\,E + h'\,L .
```

In the melt, let ``\chi = \Phi - p/\rho``, with ``\Phi`` the potential, ``p`` the pressure change and ``\rho`` the density of the layer.
Friction with the rate ``\sigma_R`` acts on the horizontal flow.
At the frequency ``\sigma``, with ``\xi_r`` the radial displacement of the melt,

```math
r\,\frac{d\chi}{dr} = -H, \qquad r\,\frac{dH}{dr} = -n(n+1)\,\nu\,\chi - H, \qquad H = \sigma^2 r\,\xi_r, \qquad \nu = \frac{\sigma}{\sigma - i\sigma_R},
```

and ``\Phi`` is harmonic in a layer.
The pressure of the melt on the solid gives the load, with ``\rho_1`` the density at the floor:

```math
L = \frac{4\pi G a \rho_1}{(2n+1)\,g_a}\,\bigl(P - \chi_a - S\bigr), \qquad H_a = \frac{\sigma^2 a}{g_a}\,S .
```

A density step in the melt follows a surface of constant pressure, with the relief ``(\Phi - \chi)/g``, where ``g`` is the gravity at the step.
There ``\chi`` and ``\rho\,[\xi_r - (\Phi - \chi)/g]`` are continuous.
At the surface ``b`` the pressure is zero and ``\xi_r = (\Phi - \chi)/g``.
The unit tide outside the planet closes the system for ``E``, ``L`` and ``\chi_a``, and ``k_n = \Phi(b) - 1``.
At zero frequency ``\chi = 0``.

#### Density at the floor of the melt
Each layer of the code has its mean density, and the melt is denser at its floor than in the middle of its lowest layer.
Obliqua adds a very thin first layer with the density at the floor.
It follows the slope between the two lowest layers, or the slope above it if that is smaller, so that a step of the composition does not reach the floor.
In a melt of two layers a step of the composition counts as a slope: give such a melt at least three layers.
A melt of one layer, or with a density that does not fall with height, stays as it is.

#### A mush without a tidal model
A mush without a tidal model of its own (`interp`, `none`) consists of layers with ``\nu = 0`` below the melt.
Its upper boundary moves with the matter.
Density steps inside it follow surfaces of constant pressure like those in the melt, because the density of a mush falls with height mainly by compression.
At zero frequency the mush is part of the melt.

#### Heat of the two parts
In units of ``-\mathrm{Im}\,k_n`` the heat of the solid and of the melt is

```math
-\frac{a}{b}\,\mathrm{Im}\bigl[(E + L)^{*}(k E + k' L) - L^{*} S\bigr]
\qquad \text{and} \qquad
\frac{4\pi G\,n(n+1)}{(2n+1)\,b\,\sigma^2} \int_a^b \rho\,\mathrm{Im}(\nu)\,|\chi|^2\,dr .
```

Every solid has ``k' = k - h``, so the work on the solid is

```math
-\frac{a}{b}\,\Bigl[\,|E + L|^2\,\mathrm{Im}\,k - \bigl(|E + L|^2 - |E|^2\bigr)\,\mathrm{Im}\,h - |L|^2\,\mathrm{Im}\,h'\Bigr] .
```

Obliqua uses this form and never the ``k'`` of the solver.
The numerical error in the real part of ``k'`` can be far larger than the heat of a stiff solid, and this form holds no real part of a Love number.

The sum of the two heats is ``-\mathrm{Im}\,k_n``.
The imaginary part of each segment's part of ``k_n`` (`knms_T` in the output file) is minus its value above.
The real part of ``k_n`` belongs to the two together, and the file holds it in the part of the melt.
Below a lid, the parts and heats have the factor ``(b/R)^{2n+1}``, since the tide at ``b`` is weaker than at ``R``.

#### Checks
Four checks of the solid and of the result can stop the run:

- A number of the solid is not finite.
- The ``k'`` of the solver is too far from ``k - h``. The difference would change the potential at the floor by more than 10⁻³ of ``|E| + |L|``, or the heat by more than 10⁻² of the sum of the two heats. An error of ``k'`` is an error of the load solution, from which ``h'`` comes too.
- The solid gives energy to the tide.
- The two heats do not add up to ``-\mathrm{Im}\,k_n`` within 10⁻⁶ of it.

A share of 10⁻⁶ of the work of the forces counts as round-off in the second and the third check.
A tidal heat of about 10⁻⁶ or less in ``-\mathrm{Im}\,k_n`` can thus be wrong without an error.
The friction integral has 16 points per layer.
It is exact to 10⁻⁶ for degrees up to 5 above a solid of at least ``0.01\,R``.
The round-off of ``k_n`` is larger for a smaller solid, a higher degree and a larger ``k_n`` of the solid.
Above a solid of ``0.1\,R`` it stays below the limit of the last check for degrees up to 5, a ``k_n`` of the solid up to 300 and frequencies of 10⁻¹² rad/s or more.
With a frozen mush this holds above ``0.3\,R``, for a ``k_n`` of the solid up to 10 and frequencies of 10⁻⁹ rad/s or more.
Outside of these ranges the round-off can stop the run.

#### Segments outside the pair
Every other segment adds its Love number, for example a solid lid above a melt.
With `module_mushy = "interp"` the heat of the mush also comes on top of the pair, although the mush moves with the solid.
A load by the pressure of an atmosphere is not part of the model.

---

### Function Documentation

```@docs
Obliqua.solid1d.common.get_surface_bc!
Obliqua.melt_above.couple
Obliqua.melt_above.melt_equations
Obliqua.melt_above.layer_solution
Obliqua.melt_above.with_floor
Obliqua.melt_pairs
Obliqua.pair_links
```