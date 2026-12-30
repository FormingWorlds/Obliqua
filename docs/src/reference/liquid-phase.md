
### Reference (5)

# Liquid-Phase

When the melt fraction of a magma layer exceeds a critical value ``F_m \gtrsim F_{m,c}``, its response to tidal forcing becomes fluid-like rather than solid-like. In this regime, tidal deformation is governed by the linearized Laplace tidal equations (LTEs), which describe the dynamics of a thin, global fluid shell of uniform thickness ``H`` on a planet of radius ``R_p``.

Neglecting nonlinear advection and mean flows, momentum and mass conservation for the magma ocean read
```math
\partial_t \vec{u} + \sigma_R \vec{u} + \vec{f} \times \vec{u} + g \nabla \zeta = g \nabla \zeta_{\mathrm{eq}}, \qquad
\partial_t \zeta + \nabla \cdot (H \vec{u}) = 0,
```
where ``\vec{u}`` is the horizontal velocity, ``\zeta`` the tidally induced surface displacement, ``\zeta_{\mathrm{eq}} = U_T/g`` the equilibrium tide associated with the tidal potential ``U_T``, ``g`` the surface gravity, and ``\sigma_R`` a Rayleigh drag frequency parameterizing dissipation in the magma ocean.

We focus on the strongly damped, highly viscous limit (``\sigma_R \gg 2\Omega``), appropriate for magma oceans, in which dissipative processes dominate over rotational effects. In this high-Ekman-number regime, the Coriolis term is negligible and the tidal response becomes overdamped. Dissipation is encapsulated by ``\sigma_R``, which should be interpreted as an effective damping rate accounting for viscous resistance, boundary-layer friction, form drag, and porous-flow dissipation near the rheological transition.

Transforming the governing equations to the frequency domain and expanding tidal quantities in spherical harmonics yields a closed-form expression for the complex, frequency-dependent tidal Love number ``k_\ell(\sigma)``. 

```math
k_{\ell}(\sigma)
= -\frac{\varrho_\ell \bar{\sigma}_\ell^2}{\sigma\tilde{\sigma} - (1-\varrho_\ell)\bar{\sigma}_\ell^2},
```

where ``\varrho_\ell = 3/(2n+1)(\rho_f/\rho_b)`` is the degree-``\ell`` density ratio between the fluid and the bulk part of the planet. The factor ``1-\varrho_\ell`` is the self-attraction of the displaced fluid, which adds ``\varrho_\ell\zeta`` to ``\zeta_{\mathrm{eq}}`` in the equation above. The characteristic frequency is given by

```math
\bar{\sigma}_\ell = \sqrt{\frac{\mu_\ell g H_\mathrm{magma}}{R^2}},
```

where ``H_\mathrm{magma}`` the ocean depth, ``R`` the radius of the planet, and with 

```math
\mu_\ell = \ell(\ell+1),
```

the eigenvalue of the nth degree spherical harmonic, and 

```math
\tilde{\sigma} = \sigma - i \sigma_R.
```

### Radially resolved dissipation

Given that there is no consensus on where in a fluid layer most tidal energy is dissipated, we provide several parameterized radial dissipation profiles. These profiles represent different physical assumptions about how turbulent mixing, wave breaking, or viscous damping distribute tidal energy with depth. The available profiles should be interpreted as idealized parameterizations of where energy is dissipated within the fluid layer. The five shapes from uniform to dynamic weight only the dissipation above that of the bulk fluid with the drag rate `sigma_R_inf`, which is spread evenly over the volume. The sum of both parts is then scaled to the total, unless it is zero at every layer centre.

### Uniform dissipation

The uniform profile assumes dissipation is constant throughout the layer.

This corresponds to the simplest assumption that turbulence or small-scale mixing distributes energy evenly with depth. It is useful as a baseline case when no information about the dissipation structure is available.

### Exponential dissipation

The exponential profile concentrates dissipation near the lower boundary and decreases with height:

```math
D(z) \propto e^{-z/H_R}
```

This can approximate scenarios where dissipation is strongest near the interface with the underlying solid layer, for example when tidal flows interact with boundary roughness or generate shear-driven turbulence.

### Linear dissipation

The linear profile decreases linearly with height and reaches zero at a characteristic scale (H_R).

This provides a simple way to model dissipation that is concentrated toward the bottom of the fluid layer but not as strongly localized as an exponential profile.

### Quadratic dissipation

The quadratic profile falls off more steeply with height:

```math
D(z) \propto (1 - z/H_R)^2 \quad (z < H_R), \qquad D(z) = 0 \quad (z \ge H_R)
```

This concentrates dissipation even more strongly toward the base of the layer. It can approximate cases where turbulence is primarily generated near the boundary and decays rapidly away from it.

### Dynamic dissipation

The dynamic profile introduces a depth-dependent mixing length

```math
\ell_{\text{mix}} = \min(z, H_R)
```

so that the dissipation scale adjusts with distance from the boundary.

This mimics mixing-length arguments commonly used in geophysical and astrophysical fluid dynamics, where turbulence intensity depends on the available eddy size.

### Dynamic-interpolated dissipation (`dynamic_interp`)

The `dynamic_interp` profile replaces the single depth-dependent shape function above with a composite of three physically distinct contributions, each assigned its own share of the total dissipated power. The height ``z`` is measured from the lower boundary of the fluid layer. The three shares sum exactly back to the total when ``E_{\mathrm{total}} \geq E_{\infty}`` and the friction pulse covers a layer centre:

$$P(z) = P_{\mathrm{sbd}}(z) + P_{\mathrm{drag}}(z) + P_{\mathrm{fric}}(z), \qquad
\int P\,dV = E_{\mathrm{sbd}} + E_{\mathrm{drag}} + E_{\mathrm{fric}} = E_{\mathrm{total}}.$$

* **Shear/bulk/Darcy component** ($E_{\mathrm{sbd}}$): the shear-, bulk-, and Darcy-heating already computed at the interface (e.g. from a neighbouring mush segment) is carried into the fluid layer with a Gaussian-shoulder radial decay from that interface, $\propto \exp[-(z/H_{\mathrm{decay}})^{1.5}]$. The decay length starts at the configured scale height $H_R$, but is reduced (found by bisection) if needed so that this component never exceeds 25% of the baseline energy $E_{\infty}$ (the energy dissipated in the ``\sigma_R \to \sigma_{R,\infty}`` bulk-fluid limit).
* **Drag component** ($E_{\mathrm{drag}} = \max(E_{\infty} - E_{\mathrm{sbd}}, 0)$): the remaining bulk Rayleigh-drag dissipation, distributed with a smooth (``\tanh``) sigmoid centred at $z_{\mathrm{visc}}/2$, where $z_{\mathrm{visc}}$ is the height at which the viscosity profile first drops to the pure-liquid viscosity `visc_l` (the lowest layer centre when it is at or below `visc_l` there, the highest when it is above `visc_l` everywhere).
* **Friction component** ($E_{\mathrm{fric}} = \max(E_{\mathrm{total}} - E_{\infty}, 0)$): the excess dissipation associated with the interfacial drag term, represented as a Gaussian pulse centred at the height $z = 2H_R$ (width $H_R/4$) and forced to vanish at $z=0$. For ``E_{\mathrm{total}} < E_{\infty}`` the profile holds ``E_{\infty}``, more than the tidal work, and only `enforce_ec = true` scales it to the tidal work.

This construction is designed to interpolate smoothly between the mush-transition heating handed off from the solid side and the bulk fluid response, without requiring the user to hand-pick a single idealized shape.

### Choosing a dissipation profile

Since the physical location of tidal energy dissipation is uncertain in many systems, these profiles should be viewed as parameterized hypotheses. Comparing results across multiple profiles is often more informative than adopting a single choice.

In practice:

| Profile          | Physical assumption                                              |
| ---------------- | ----------------------------------------------------------------- |
| Uniform          | Energy dissipated evenly throughout the layer                    |
| Exponential      | Strong boundary-layer dissipation                                 |
| Linear           | Mild bottom-enhanced dissipation                                  |
| Quadratic        | Strongly localized bottom dissipation                              |
| Dynamic          | Mixing-length controlled turbulence                                |
| Dynamic-interpolated (`dynamic_interp`) | Split between mush hand-off, bulk drag, and interfacial friction |

---

### Function Documentation

```@docs
Obliqua.run_fluid1d
Obliqua.fluid0d.compute_fluid_lovenumbers
```