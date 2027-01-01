```@meta
CollapsedDocStrings = true
```

# Veitchii L4: elimination

Each frequency gives one block-bidiagonal system: the core rows, two block rows per gap on the states of its two
nodes, and the surface rows with the forcing. Veitchii solves it with one pivoted sweep from the core to the surface
(`henyey_pivot!`), so no solution is carried across a layer as in shooting.

```@raw html
<div class="vx-matrix"><div><div class="vx-grid"><div class="b" style="--vx-c: var(--vx-l0)">B₁</div><div></div><div></div><div></div><div></div><div></div><div class="b" style="--vx-c: var(--vx-l3)">Cᵤ</div><div class="b" style="--vx-c: var(--vx-l3)">Dᵤ</div><div></div><div></div><div></div><div></div><div class="b" style="--vx-c: var(--vx-l3)">Cₗ</div><div class="b" style="--vx-c: var(--vx-l3)">Dₗ</div><div></div><div></div><div></div><div></div><div></div><div class="b" style="--vx-c: var(--vx-l3)">Cᵤ</div><div class="b" style="--vx-c: var(--vx-l3)">Dᵤ</div><div></div><div></div><div></div><div></div><div class="b" style="--vx-c: var(--vx-l3)">Cₗ</div><div class="b" style="--vx-c: var(--vx-l3)">Dₗ</div><div></div><div></div><div></div><div></div><div></div><div class="b" style="--vx-c: var(--vx-l3)">Cᵤ</div><div class="b" style="--vx-c: var(--vx-l3)">Dᵤ</div><div></div><div></div><div></div><div></div><div class="b" style="--vx-c: var(--vx-l3)">Cₗ</div><div class="b" style="--vx-c: var(--vx-l3)">Dₗ</div><div></div><div></div><div></div><div></div><div></div><div class="b" style="--vx-c: var(--vx-l3)">Cᵤ</div><div class="b" style="--vx-c: var(--vx-l3)">Dᵤ</div><div></div><div></div><div></div><div></div><div class="b" style="--vx-c: var(--vx-l3)">Cₗ</div><div class="b" style="--vx-c: var(--vx-l3)">Dₗ</div><div></div><div></div><div></div><div></div><div></div><div class="b" style="--vx-c: var(--vx-l3)">Cᵤ</div><div class="b" style="--vx-c: var(--vx-l3)">Dᵤ</div><div></div><div></div><div></div><div></div><div class="b" style="--vx-c: var(--vx-l3)">Cₗ</div><div class="b" style="--vx-c: var(--vx-l3)">Dₗ</div><div></div><div></div><div></div><div></div><div></div><div class="b" style="--vx-c: var(--vx-l0)">Bₜ</div></div><div class="vx-cap">nodes z₁ … z₆, core (left) to surface (right)</div></div>
<ol><li>Rows: B₁ at the core, two block rows per gap on (zᵢ, zᵢ₊₁), Bₜ at the surface with the forcing.</li><li>At node i, stack the rows carried from node i − 1 with both block rows of gap i, and factorise them in the columns of zᵢ with partial pivoting.</li><li>Keep Uᵢ zᵢ = −Yᵢ zᵢ₊₁ and carry the remaining rows to node i + 1.</li><li>At the surface, solve for the last node. Back-substitute with the stored Uᵢ, never with Rᵢ = −Uᵢ⁻¹ Yᵢ.</li><li>Rebuild the full state y = (x, H x) of slaved nodes, then V of inviscid nodes, k and the heating.</li></ol></div>
```

## The sweep

- **Pivoting over all rows of a node.** At node i the rows carried from node i − 1 and both block rows of gap i are
  stacked and factorised in the columns of zᵢ (LAPACK `getrf`). These are the candidate pivot rows of a band LU with
  partial pivoting of the whole system, so the sweep is as stable as that.
- **Back substitution with the stored factors.** The sweep keeps Uᵢ zᵢ = −Yᵢ zᵢ₊₁ and solves with Uᵢ. It never forms
  Rᵢ = −Uᵢ⁻¹ Yᵢ, whose entries grow towards low frequency.
- **A zero pivot** raises `SingularPivot` with the node and its radius, instead of returning a wrong answer.
- **Storage** grows linearly with the number of nodes: the factors Uᵢ and Yᵢ of every node, packed in one vector,
  and one workspace for the node being eliminated.

After the sweep, a slaved node gets its full state y = (x, H x), an inviscid node its tangential motion from D, and
the Love number of each degree is Φ at the surface minus its unit forcing.

!!! details "Example: why the sweep pivots across the whole node"
    **Scenario.** Rotating chains at low frequency, and a viscous fluid buried under a solid.

    **Difficulty.** Two simpler sweeps failed. Forming Rᵢ = −Uᵢ⁻¹ Yᵢ loses digits as Rᵢ grows (entries up to about
    5e18 at 1e-9 rad/s). It broke the energy closure of rotating chains in the [van Dijk et al. (2026)](../bibliography.md#Porous-tides) states from
    1e-7 rad/s down for m = 1, and below about 3e-9 rad/s for m = 2. Pivoting within each block row only is not stable
    in a stiff piece: in a buried viscous fluid at 1e-10 rad/s (η = 0.01 Pa s, drag 1e-5 s⁻¹) the node states grew
    past 1e300 towards the centre and overflowed.

    **Resolution.** Pivoting over every row that involves the node, and back substitution with the stored Uᵢ.

## Row scaling in a column with gas

Partial pivoting compares the candidate rows of a node by the size of their entries. The rows of a gas piece hold
entries of order 1/(σσ\_R) next to entries of order one, so at low frequency that comparison is made on scales that
differ by many decades. In a column with a gas piece every row of the sweep is therefore scaled by a power of 2 first
(`equilibrate_rows`), so that its largest entry lies in [1, 2). The scaling is exact and leaves the sweep unchanged.

!!! details "Evidence: the thermal tide at 10⁻¹³ rad/s"
    In the heated isothermal test atmosphere at 10⁻¹³ rad/s, the sweep of the unscaled rows put Im k\_J up to 2e-7 of
    |k\_J| off a 256-bit solve of the same rows. With the scaling the two agree within 4e-14 from 10⁻⁹ to 10⁻¹⁴ rad/s.

## Why not a general band solver

The same rows can be written as one band matrix and solved with LAPACK (`gbtrf`, `gbtrs`). On the molten column the
Henyey sweep is faster and smaller:

| Chain | Nodes | Henyey sweep | Band matrix and LAPACK | Storage, Henyey / LAPACK |
| :--- | ---: | ---: | ---: | ---: |
| degree 2 | 140 to 2105 | 0.1 to 1.5 ms | 1.3 to 2.6 times longer | 0.37 to 0.5 |
| rotating, m = 2 to degree 12 | 140 and 533 | 3.4 and 15 ms | 3.1 to 4.8 times longer | 0.37 |

The band matrix pads every block row to the widest band, which grows with the size of the node blocks, while the sweep
works on the blocks themselves. The two solutions agree to about 1e-9 relative. Times are single-threaded at 10⁻⁹ and
10⁻¹² rad/s on one machine, on adapted grids and on those grids cut in 4 and 16, and include the assembly of the
band matrix. So the
sweep solves every response.

## The adjoint solve of the error estimate

The band solver of LAPACK is used in one place: the error estimate of [L3](@ref "Veitchii L3: discretisation and error control"). It
needs the solution on the halved grid G2 and the adjoint of k there, a solve with the transposed matrix. One band
factorisation (`banded_system`, then `gbtrf`) gives both, with `gbtrs` in its plain and its transposed form. The sweep
has no transposed solve.

## Devices at this level

| Device | Level | Cause | Code | Decided by |
| :--- | :--- | :--- | :--- | :--- |
| Pivoted block elimination | L4 | magnitude | `henyey_pivot!` | a zero pivot raises `SingularPivot` |
| Core columns in BigFloat, normalised before the cast | L4 | magnitude | `get_Ic` | exact |
| Balancing before the Schur form of an end layer | L4 | magnitude | `end_layer` | exact |
| Row scaling by powers of 2 in a column with gas | L4 | magnitude | `equilibrate_rows` | a gas piece in the column |

## Functions

The functions of this level (rows, sweep and work storage), from `solve.jl`, `sweep.jl`, `work.jl` in `src/veitchii/`.

```@autodocs
Modules = [Obliqua.Veitchii]
Pages = ["veitchii/solve.jl", "veitchii/sweep.jl", "veitchii/work.jl"]
```
