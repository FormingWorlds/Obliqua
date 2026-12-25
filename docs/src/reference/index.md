### Reference

# Model overview

Every tidal model in `Obliqua` is a limit of one general problem: the linear response of a self-gravitating, layered,
rotating body to a tidal potential. The tree starts from the most general problem at the top, and each line down states
one physical assumption. The tooltips name the physics a model keeps: *drag* for fluid layers with Rayleigh drag,
*poro* for a two-phase mush with Darcy flow of the melt, *viscoelastic* for the solid. Hover over (or tab to) a box
or a line label for a short description, the settings that select it, the literature on that branch and the tests
that check it. Click a box to open its page.

```@raw html
<div class="tt-legend">
  <span><i class="tt-solver"></i>model with its own page</span>
  <span><i class="tt-limit"></i>limit checked against an analytic or published result</span>
  <span><i class="tt-param"></i>parametrised model, not a limit of the column</span>
  <span><i class="tt-gap"></i>no dedicated solver</span>
</div>
<div class="tt-tree" id="tt-models"></div>
<script type="application/json" class="tt-data" data-for="tt-models">
{
  "label": "Tidal models of Obliqua, from the general rotating column to its limits",
  "nodes": [
    {"id": "column", "title": "Rotating column", "tag": "rotating drag-poro-viscoelastic", "sub": "veitchii", "page": "reference/veitchii", "anchor": "Rotation",
     "text": "The whole column with the full Coriolis force: viscoelastic solid, two-phase mush with Darcy flow of the melt, fluid with Rayleigh drag, self-gravity, inertia and a liquid or solid core. At fixed order m the forcing degree couples to the spheroidal degrees of its parity and the toroidal degrees of the other parity, up to n_max.",
     "keys": ["module_solid = module_mushy = module_fluid = \"veitchii\"", "[veitchii] coriolis = \"full\", n_max", "[veitchii] coriolis_off (regions without the force)", "spin rate: axial (run_tides argument)"],
     "refs": ["Takeuchi & Saito (1972)", "Dahlen & Tromp (1998)", "Hay et al. (2025)", "Ogilvie (2013)"],
     "tests": ["test_veitchii.jl: rotating chains (Coriolis coupling, energy closure, mirror symmetry)", "test_veitchii_run.jl: rotation through run_tides"]},

    {"id": "trad", "parent": "column", "title": "Traditional", "tag": "rotating drag-poro-viscoelastic", "sub": "veitchii", "page": "reference/veitchii", "anchor": "Rotation",
     "via": "tangential Coriolis force only",
     "why": "The radial momentum row and the radial velocity drop out of the Coriolis coupling, as in thin, stably layered shells.",
     "viaKeys": ["[veitchii] coriolis = \"traditional\""],
     "text": "The rotating column with the traditional approximation of the Coriolis force.",
     "keys": ["[veitchii] coriolis = \"traditional\""],
     "refs": ["Auclair-Desrotour et al. (2018)"],
     "tests": ["test_veitchii.jl: rotating chains (traditional against full)", "test_veitchii_run.jl: rotation through run_tides"]},

    {"id": "lte", "parent": "trad", "kind": "limit", "title": "Laplace tidal eqs.", "sub": "rotating thin ocean",
     "via": "thin ocean on a rigid floor",
     "why": "A shallow uniform ocean on a rigid mantle, hydrostatic (no radial acceleration) and without self-attraction.",
     "viaKeys": ["a thin ocean (small radial acceleration)", "a large shear modulus below the ocean"],
     "text": "The Laplace tidal equations of a thin ocean on a rotating sphere.",
     "refs": ["Hough (1898)", "Longuet-Higgins (1968)", "Auclair-Desrotour et al. (2018)"],
     "tests": ["Auclair-Desrotour et al. (2018), Fig. 5: comparison script, not in the test suite"]},

    {"id": "waves", "parent": "column", "kind": "limit", "title": "Inertial waves", "sub": "fluid shell",
     "via": "uniform fluid shell, rigid core",
     "why": "A homogeneous, nearly incompressible fluid shell with friction over a rigid core.",
     "viaKeys": ["σ_Rr = σ_R (solver keywords of face_spec)"],
     "text": "The response is the non-wavelike tide plus inertial waves for tidal frequencies |σ| < 2Ω.",
     "refs": ["Ogilvie (2013)", "Rovira-Navarro et al. (2019)"],
     "tests": ["Ogilvie (2013), Figs. 1 and 2 and eq. 113: comparison scripts, not in the test suite"]},

    {"id": "inviscid", "parent": "column", "title": "Inviscid fluid", "tag": "rotating drag-poro-viscoelastic", "sub": "veitchii", "page": "reference/veitchii", "anchor": "Inviscid-fluid",
     "via": "μ → 0 in the fluid",
     "why": "Without shear stress the tangential momentum rows are algebraic: V and W follow from U, Φ, X and Ψ through inertia, drag and the Coriolis force, and the viscous shear layers are absent.",
     "viaKeys": ["[veitchii] fluid_class = \"inviscid\"", "[veitchii] buried_class = \"inviscid\" (liquid core, basal ocean)"],
     "text": "Four states per spheroidal degree in the fluid: U, Φ, Ψ and the dynamic pressure D = ρgU − X − ρΦ, which the drag-limited tangential flow keeps small at low frequency. Its cells use Ψ + 4πGρU, an exact change of variables whose fast pair is the drag-limited buoyancy wave of the profile; the heating is the energy flux through the cell faces.",
     "keys": ["[veitchii] fluid_class, buried_class", "[fluid] sigma_R or [solid] inertial_terms (one is needed)"],
     "tests": ["test_veitchii.jl: inviscid fluid (Kelvin modes, drag shell, rotating shell)", "test_veitchii.jl: inviscid fluid, dynamic pressure state", "test_veitchii.jl: inviscid fluid, buried liquid region", "test_veitchii.jl: resolved core (liquid core classes, static Love number against Clairaut-Radau, closure and grid convergence, rotating chains)"]},

    {"id": "nonrot", "parent": "column", "title": "Non-rotating column", "tag": "drag-poro-viscoelastic", "sub": "fluid1d-relax, veitchii", "page": "reference/solid/fluid1d_relax",
     "via": "no rotation",
     "why": "With Ω = 0 the degrees decouple: only the forcing degree n is solved and toroidal motion is not excited.",
     "viaKeys": ["[veitchii] coriolis = \"none\" (default), or axial = 0", "fluid1d-relax is always non-rotating"],
     "text": "The whole column, solid, mush and fluid layers in any order, in one radial solve per forcing frequency.",
     "keys": ["module_solid = module_mushy = module_fluid = \"fluid1d-relax\" or \"veitchii\""],
     "refs": ["Takeuchi & Saito (1972)", "Hay et al. (2025)"],
     "tests": ["test_fluid1d_relax.jl", "test_veitchii.jl: solid | mush | fluid stack (energy theorem, passivity)", "test_veitchii.jl: face nodes against the centre-node solver"]},

    {"id": "shell", "parent": "nonrot", "kind": "limit", "title": "Damped fluid shell", "sub": "Ogilvie (2009)",
     "via": "uniform fluid shell, rigid core",
     "why": "A homogeneous incompressible fluid shell over a rigid core of the same density, with a frictional force on the whole velocity.",
     "viaKeys": ["σ_Rr = σ_R (solver keywords of face_spec)"],
     "text": "Closed-form dissipation of the non-wavelike tide.",
     "refs": ["Ogilvie (2009)"],
     "tests": ["test_veitchii.jl: isotropic drag, frictional dissipation of a fluid shell (eqs. 35 to 39)"]},

    {"id": "stack", "parent": "nonrot", "title": "Stacked segments", "sub": "one model per layer", "page": "reference/surface-loading",
     "via": "layers coupled by loading only",
     "why": "Each segment is solved on its own; the segment above acts on the one below only through its load.",
     "viaKeys": ["module_solid, module_mushy and module_fluid set to separate models"],
     "text": "The Love numbers combine as k = k_T + (1 + k_L) k_above, with k_L the load Love number of the body below.",
     "refs": ["Beuthe (2016)", "Farhat et al. (2025)"],
     "tests": ["test_stacking.jl"]},

    {"id": "dragvisco", "parent": "stack", "kind": "gap", "title": "Solid and fluid layers", "tag": "drag-viscoelastic", "sub": "no dedicated solver",
     "via": "no porous flow",
     "why": "Every layer is solid or fluid: there is no mush in which the melt percolates.",
     "viaKeys": ["[solid] porosity_thresh above the porosity of every layer"],
     "text": "A viscoelastic solid under a fluid with Rayleigh drag. No solver isolates this case: the column models give it when no layer is a mush, and the stacked models approximate it by a solid model loaded by fluid0d.",
     "tests": ["test_veitchii.jl: layered stack without mush (solid and fluid), fourth order"]},

    {"id": "porovisco", "parent": "stack", "title": "Poro-viscoelastic", "tag": "poro-viscoelastic", "sub": "solid1d-mush(-relax)", "page": "reference/solid/solid1d_mush_relax",
     "via": "no fluid layer",
     "why": "No layer is fluid, so there is no Rayleigh drag: solid and mush layers only.",
     "text": "Solid and mush layers with pore pressure, melt flux and the drained frame modulus.",
     "keys": ["module_solid = module_mushy = \"solid1d-mush\" or \"solid1d-mush-relax\""],
     "refs": ["Biot (1941)", "Hay et al. (2025)", "Liao et al. (2020)", "Rovira-Navarro et al. (2022)"],
     "tests": ["test_solid1d_mush_relax.jl: vanishing melt fraction recovers the elastic solution", "test_gassmann.jl"]},

    {"id": "fluid0d", "parent": "dragvisco", "title": "Damped shallow ocean", "tag": "drag", "sub": "fluid0d", "page": "reference/liquid-phase",
     "via": "thin uniform ocean, rigid floor",
     "why": "A thin, uniform, hydrostatic fluid layer on a rigid floor.",
     "also": [{"from": "lte", "via": "drag dominates rotation",
               "why": "The Laplace tidal equations without the Coriolis term, valid in the strongly damped limit σ_R ≫ 2Ω."}],
     "text": "A closed-form Love number, with self-attraction through the density ratio of the ocean and the bulk.",
     "keys": ["module_fluid = \"fluid0d\"", "[fluid] sigma_R"],
     "refs": ["Farhat et al. (2025)"],
     "tests": ["test_fluid0d.jl: compute_fluid_lovenumbers", "test_fluid0d.jl: self-attraction, static limits and resonance"]},

    {"id": "visco", "parent": "porovisco", "title": "Viscoelastic", "tag": "viscoelastic", "sub": "solid1d(-relax)", "page": "reference/solid/solid1d_relax",
     "via": "porosity below threshold",
     "why": "Below the percolation threshold the melt does not flow and the layer is a one-phase solid (in the column models with Gassmann's undrained bulk modulus).",
     "viaKeys": ["[solid] porosity_thresh"],
     "also": [{"from": "dragvisco", "via": "no fluid layer",
               "why": "Without its fluid layer the body is a viscoelastic solid."}],
     "text": "The classical six-component y-system of a layered viscoelastic body.",
     "keys": ["module_solid = \"solid1d\" or \"solid1d-relax\"", "[solid] inertial_terms = false: quasi-static"],
     "refs": ["Alterman et al. (1959)", "Takeuchi & Saito (1972)", "Peltier (1974)", "Gassmann (1951)", "Sabadini & Vermeersen (2004)"],
     "tests": ["test_solid1d_relax.jl", "test_common.jl: core basis against the motion matrix"]},

    {"id": "interp", "parent": "porovisco", "kind": "param", "title": "Interpolated mush", "sub": "interp", "page": "reference/mush-layer",
     "via": "thin mush, prescribed profile",
     "why": "The heating of a thin mush layer is prescribed by exponential profiles at its faces.",
     "viaKeys": ["module_mushy = \"interp\"", "[mushy] b_width, t_width"],
     "text": "Gives Im k only; no structure is solved in the layer."},

    {"id": "fluid1d", "parent": "fluid0d", "kind": "param", "title": "Heating profile", "sub": "fluid1d", "page": "reference/liquid-phase",
     "via": "prescribed heating profile",
     "why": "Same Love numbers as fluid0d; the heating is spread with depth by a prescribed drag profile.",
     "viaKeys": ["module_fluid = \"fluid1d\"", "[fluid] sigma_R_prf, H_R, sigma_R_inf"],
     "text": "fluid0d with a radial distribution of its dissipation."},

    {"id": "equil", "parent": "visco", "title": "Equilibrium tide", "tag": "fluid limit, hydrostatic", "sub": "solid1d-equil-relax", "page": "reference/solid/solid1d_equil_relax",
     "via": "σ → 0, fluid interior",
     "why": "Below the inverse Hubble time the interior relaxes fully.",
     "viaKeys": ["chosen automatically by the solid1d models below the inverse Hubble time"],
     "text": "Hydrostatic tide: a reduced two-component system that depends on the density only.",
     "refs": ["Saito (1974)", "Love (1911)"],
     "tests": ["test_solid1d_equil_relax.jl: load Love number k_L = -1", "test_solid1d_equil_relax.jl: tidal Love number against Love (1911), fluid limit"]},

    {"id": "solid0d", "parent": "visco", "title": "Homogeneous sphere", "tag": "viscoelastic", "sub": "solid0d", "page": "reference/solid/solid0d",
     "via": "uniform, incompressible",
     "why": "One homogeneous incompressible layer, its shear modulus the Hill average of the layers.",
     "viaKeys": ["module_solid = \"solid0d\""],
     "text": "Love's closed form, k_n = 3 / (2(n - 1)) / (1 + μ̃_n).",
     "refs": ["Love (1911)", "Hill (1952)"],
     "tests": ["test_solid0d.jl", "test_common.jl: core basis, surface rows and solid0d", "test_fluid1d_relax.jl: incompressible static limit, Love's k2", "test_veitchii.jl: homogeneous sphere, second and fourth order"]}
  ]
}
</script>
<noscript><p>The tree needs JavaScript. The models are listed in the navigation on the left.</p></noscript>
```

#### Core solutions

Every radially resolved model starts at the core-mantle boundary from one of four core solutions, set by
`[orbit.obliqua.solid].core` (see [Solid-Phase](@ref), "The four `core` options"). They are limits of one general
oscillating, compressible, elastic core. The column models (`fluid1d-relax`, `veitchii`) solve a liquid core as
`"inertial-liquid"` wherever that solution is finite, and as `"liquid"` below.

```@raw html
<div class="tt-tree" id="tt-cores"></div>
<script type="application/json" class="tt-data" data-for="tt-cores">
{
  "label": "Core solutions, from the oscillating elastic core to its static limits",
  "nodes": [
    {"id": "inertial", "kind": "core", "title": "Oscillating solid", "sub": "core = \"inertial\"", "page": "reference/solid-phase", "anchor": "The-four-core-options",
     "text": "Compressible core with finite shear and bulk moduli, oscillating at ω ≠ 0: spherical Bessel-function solutions, regular at the centre.",
     "refs": ["Takeuchi & Saito (1972)", "Kervazo et al. (2021)"],
     "tests": ["test_common.jl: core basis against the motion matrix (inertial)", "test_solid1d_mush_relax.jl: get_core_bc! (inertial), Bessel and low-frequency branches"]},
    {"id": "iliquid", "parent": "inertial", "kind": "core", "title": "Oscillating fluid", "sub": "core = \"inertial-liquid\"", "page": "reference/solid-phase", "anchor": "The-four-core-options",
     "via": "μ → 0",
     "why": "An oscillating solid without shear rigidity is an oscillating fluid.",
     "text": "Compressible fluid core at ω ≠ 0.",
     "refs": ["Takeuchi & Saito (1972)", "Korenaga (2025)"],
     "tests": ["test_common.jl: core basis against the motion matrix (inertial-liquid)", "test_veitchii.jl: inertial liquid core, scaled Bessel functions", "test_fluid1d_relax.jl: liquid core, inertial where finite"]},
    {"id": "liquid", "parent": "iliquid", "kind": "core", "title": "Static fluid", "sub": "core = \"liquid\"", "page": "reference/solid-phase", "anchor": "The-four-core-options",
     "via": "ω → 0",
     "why": "A slowly oscillating fluid approaches hydrostatic equilibrium.",
     "text": "Hydrostatic fluid core; one column of the core matrix is the free tangential slip at the boundary.",
     "refs": ["Takeuchi & Saito (1972)"],
     "tests": ["test_common.jl: get_Ic", "test_fluid1d_relax.jl: liquid core, static below"]},
    {"id": "csolid", "parent": "inertial", "kind": "core", "title": "Static solid", "sub": "core = \"solid\"", "page": "reference/solid-phase", "anchor": "The-four-core-options",
     "via": "ω → 0, K → ∞",
     "why": "The static, incompressible limit of the oscillating solid.",
     "text": "Incompressible elastic core; the bulk modulus does not enter.",
     "refs": ["Love (1911)"],
     "tests": ["test_common.jl: get_Ic"]}
  ]
}
</script>
```

#### Common to every branch

- [Configuration](@ref): the configuration keys named in the tooltips.
- [Forcing Frequency](@ref): which harmonics and Fourier modes force the body.
- [Tidal potentials](@ref): the normalisation of the forcing, and heating from a Love-number spectrum.
- [Rheology](@ref): the frequency-dependent shear and bulk moduli used by every solid and mush model.
- [Surface Loading](@ref): tidal and load Love numbers from the surface conditions.

#### References

* Alterman, Z., Jarosch, H., & Pekeris, C. L. (1959). Oscillations of the earth. *Proceedings of the Royal Society A*, 252(1268), 80-95. [doi:10.1098/rspa.1959.0138](https://doi.org/10.1098/rspa.1959.0138)
* Auclair-Desrotour, P., Mathis, S., Laskar, J., & Leconte, J. (2018). Oceanic tides from Earth-like to ocean planets. *Astronomy & Astrophysics*, 615, A23. [doi:10.1051/0004-6361/201732249](https://doi.org/10.1051/0004-6361/201732249)
* Beuthe, M. (2016). Crustal control of dissipative ocean tides in Enceladus and other icy moons. *Icarus*, 280, 278-299. [doi:10.1016/j.icarus.2016.08.009](https://doi.org/10.1016/j.icarus.2016.08.009)
* Biot, M. A. (1941). General theory of three-dimensional consolidation. *Journal of Applied Physics*, 12(2), 155-164. [doi:10.1063/1.1712886](https://doi.org/10.1063/1.1712886)
* Dahlen, F. A., & Tromp, J. (1998). *Theoretical Global Seismology*. Princeton University Press.
* Farhat, M., Auclair-Desrotour, P., Boué, G., Lichtenberg, T., & Laskar, J. (2025). Tides on lava worlds: application to close-in exoplanets and the early Earth-Moon system. *The Astrophysical Journal*, 979(2), 133. [doi:10.3847/1538-4357/ad9b93](https://doi.org/10.3847/1538-4357/ad9b93)
* Gassmann, F. (1951). Über die Elastizität poröser Medien. *Vierteljahrsschrift der Naturforschenden Gesellschaft in Zürich*, 96, 1-23.
* Hay, H. C. F. C., Hewitt, I., Rovira-Navarro, M., & Katz, R. F. (2025). Poro-viscoelastic tidal heating of Io. *Proceedings of the Royal Society A*, 481(2324), 20250607. [doi:10.1098/rspa.2025.0607](https://doi.org/10.1098/rspa.2025.0607)
* Hill, R. (1952). The elastic behaviour of a crystalline aggregate. *Proceedings of the Physical Society A*, 65(5), 349-354. [doi:10.1088/0370-1298/65/5/307](https://doi.org/10.1088/0370-1298/65/5/307)
* Hough, S. S. (1898). On the application of harmonic analysis to the dynamical theory of the tides. Part II. On the general integration of Laplace's dynamical equations. *Philosophical Transactions of the Royal Society A*, 191, 139-185. [doi:10.1098/rsta.1898.0005](https://doi.org/10.1098/rsta.1898.0005)
* Kervazo, M., Tobie, G., Choblet, G., Dumoulin, C., & Běhounková, M. (2021). Solid tides in Io's partially molten interior: contribution of bulk dissipation. *Astronomy & Astrophysics*, 650, A72. [doi:10.1051/0004-6361/202039433](https://doi.org/10.1051/0004-6361/202039433)
* Korenaga, J. (2025). Tidal dissipation within Earth's solidifying magma ocean: I. Effects of inertia and lunar orbital eccentricity. *Icarus*, 442, 116756. [doi:10.1016/j.icarus.2025.116756](https://doi.org/10.1016/j.icarus.2025.116756)
* Liao, Y., Nimmo, F., & Neufeld, J. A. (2020). Heat production and tidally driven fluid flow in the permeable core of Enceladus. *Journal of Geophysical Research: Planets*, 125(9), e2019JE006209. [doi:10.1029/2019JE006209](https://doi.org/10.1029/2019JE006209)
* Longuet-Higgins, M. S. (1968). The eigenfunctions of Laplace's tidal equations over a sphere. *Philosophical Transactions of the Royal Society A*, 262(1132), 511-607. [doi:10.1098/rsta.1968.0003](https://doi.org/10.1098/rsta.1968.0003)
* Love, A. E. H. (1911). *Some Problems of Geodynamics*. Cambridge University Press.
* Ogilvie, G. I. (2009). Tidal dissipation in rotating fluid bodies: a simplified model. *Monthly Notices of the Royal Astronomical Society*, 396(2), 794-806. [doi:10.1111/j.1365-2966.2009.14814.x](https://doi.org/10.1111/j.1365-2966.2009.14814.x)
* Ogilvie, G. I. (2013). Tides in rotating barotropic fluid bodies: the contribution of inertial waves and the role of internal structure. *Monthly Notices of the Royal Astronomical Society*, 429(1), 613-632. [doi:10.1093/mnras/sts362](https://doi.org/10.1093/mnras/sts362)
* Peltier, W. R. (1974). The impulse response of a Maxwell Earth. *Reviews of Geophysics and Space Physics*, 12(4), 649-669. [doi:10.1029/RG012i004p00649](https://doi.org/10.1029/RG012i004p00649)
* Rovira-Navarro, M., Rieutord, M., Gerkema, T., Maas, L. R. M., van der Wal, W., & Vermeersen, B. (2019). Do tidally-generated inertial waves heat the subsurface oceans of Europa and Enceladus? *Icarus*, 321, 126-140. [doi:10.1016/j.icarus.2018.11.010](https://doi.org/10.1016/j.icarus.2018.11.010)
* Rovira-Navarro, M., Katz, R. F., Liao, Y., van der Wal, W., & Nimmo, F. (2022). The tides of Enceladus' porous core. *Journal of Geophysical Research: Planets*, 127(5), e2021JE007117. [doi:10.1029/2021JE007117](https://doi.org/10.1029/2021JE007117)
* Sabadini, R., & Vermeersen, B. (2004). *Global Dynamics of the Earth*. Kluwer Academic Publishers. [doi:10.1007/978-94-017-1709-0](https://doi.org/10.1007/978-94-017-1709-0)
* Saito, M. (1974). Some problems of static deformation of the earth. *Journal of Physics of the Earth*, 22(1), 123-140. [doi:10.4294/jpe1952.22.123](https://doi.org/10.4294/jpe1952.22.123)
* Takeuchi, H., & Saito, M. (1972). Seismic surface waves. In B. A. Bolt (Ed.), *Methods in Computational Physics*, Vol. 11, 217-295. Academic Press. [doi:10.1016/B978-0-12-460811-5.50010-6](https://doi.org/10.1016/B978-0-12-460811-5.50010-6)
