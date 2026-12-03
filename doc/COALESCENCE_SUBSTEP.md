# Substeps of the coalescence of the super-droplets

The stochastic coalescence of the super-droplets (SDs) follows Shima et al. (2009).
Within a cell, every SD is paired with one other, and the expected events of a pair are scaled up so that the pair stands for all pairs of the cell.
When the expected events of a pair exceed what the multiplicities can realize, the excess is dropped (the collision deficit; Ware et al., 2026).
The option below removes this bias with substeps in the cells that need them, in the CPU and the GPU versions:

| `SDM_coalescence_substep` (`PARAM_ATMOS_PHY_MP_SDM`) | Method |
|---|---|
| `"none"` (default) | One step per microphysics step; the events beyond the multiplicities are dropped (Shima et al., 2009; Matsushima et al., 2023) |
| `"adaptive"` | A cell takes substeps so that the expected events of every pair fit the multiplicities (this document) |

## 1. Collision deficit

A cell of volume ΔV holds n SDs, which are paired by a random permutation.
A pair (j, k) with multiplicities ξ_j ≥ ξ_k has the expected number of events

  p = K(j,k) ξ_j P Δt / ΔV,  P = n − 1 + mod(n, 2),

with Hall's kernel K and the premium P (the pairs of the cell per pair tested).
The number of events is γ = ⌊p⌋, plus one with the probability p − ⌊p⌋.
In each event, every droplet of k coalesces with one droplet of j, so that at most ⌊ξ_j/ξ_k⌋ events are possible:

  γ̃ = min(γ, ⌊ξ_j/ξ_k⌋).

The events beyond this limit, ξ_k (γ − γ̃) collisions, are lost.
For an integer limit c, the expectation of (γ − c)⁺ is (p − c)⁺: the loss is a bias, not noise.

The limit is reached when p > ⌊ξ_j/ξ_k⌋, that is, when the droplets of k would collect, in one step, more droplets of j than j holds.
Since p/⌊ξ_j/ξ_k⌋ ≤ 2 K P Δt ξ_k/ΔV, this happens for collectors with a large multiplicity and a large kernel, typically raindrops collecting cloud droplets.
It does not depend on the size of the cell (ξ scales with ΔV/n), and it grows with Δt.

## 2. Substeps

A cell advances its step Δt in substeps.
Before each substep, with τ the time of the step left, the SDs of the cell as they are then give

  M = the least integer with p_τ / ⌊ξ_max/ξ_min⌋ ≤ M for every pair of SDs of the cell,

p_τ the expected events of the pair in τ, and the substep takes τ/M.
No pair of any permutation then exceeds the limit (γ = γ̃).
M = 1 ends the step of the cell: the first substep of a cell without such pairs is the whole step.

Each substep pairs the SDs of the cell that are still present by a new random permutation; an SD merged in an earlier substep (multiplicity 0) is left out.
M is recomputed before every substep because the SDs change in the substeps: the collectors grow (larger kernel), and the multiplicities change, which can lower ⌊ξ_max/ξ_min⌋.

The length of a substep depends on the SDs of the cell, not on the pairs drawn:
whichever permutation is drawn, the substep has the same length, as the premium assumes.
(A length chosen from the drawn pairs would shorten exactly the substeps that contain the limiting pairs.)

- M is taken as ⌈1.0001 p_max⌉, a margin for the rounding of p/M.
- A cell takes at most 256 substeps in a step; the 256th takes the time left. The limit is kept for this case and its dropped events are counted (section 3).

### Pairs evaluated

All pairs of a cell would cost n²/2 evaluations of the kernel.
An SD i bounds every pair (i, j) in which it has the larger radius (r_j ≤ r_i):

- p/⌊ξ_max/ξ_min⌋ ≤ 2 p ξ_min/ξ_max, since ⌊x⌋ ≥ x/2 for x ≥ 1;
- K(i,j) = (r_i + r_j)² E |v_i − v_j| ≤ 4 r_i² E_i v_i, with v the terminal velocity and E_i the largest collection efficiency of the two columns of Hall's table used for r_i;
- ξ_min ≤ ξ_i.

Hence

  p_τ / ⌊ξ_max/ξ_min⌋ ≤ B_i = 8 r_i² E_i v_i ξ_i P τ / ΔV.

The pairs (i, j) with r_j ≤ r_i are evaluated only for the SDs with B_i > 1; a cell without such an SD takes one step.

## 3. LOG

At the end of the run, the LOG shows the totals over the run and all processes:

| Line | Meaning |
|---|---|
| `pairs capped by the multiplicities` | Pairs with γ > ⌊ξ_j/ξ_k⌋ |
| `collisions lost by the cap` | Their ξ_k (γ − γ̃) |
| `steps of a cell with substeps` | Number of times a cell took more than one substep (`"adaptive"`) |
| `substeps beyond the first` | Sum over the cells and steps of the substeps minus one (`"adaptive"`) |
| `largest substeps of a cell` | Largest number of substeps of a cell in a step (`"adaptive"`) |

With `"none"`, the first two lines give the collision deficit of the run.

## 4. Implementation

### GPU (`contrib/SDM/gpu/sdm_gpu.cu`)

`k_coalescence` handles one cell per warp, as with `"none"`.
With `"adaptive"`:

- `cell_substeps`: the lanes read r and ξ of the SDs of the cell and compute B_i for the time left (E_i from `erow`, the largest efficiency of each column of the table, set by `sdm_gpu_coalescence_setup`). For every SD with B_i > 1, the lanes evaluate its pairs.
- Before each substep, the warp takes M from `cell_substeps`, then permutes the SDs and processes the pairs for 1/M of the time left, until M = 1.
  - From the second substep on, the SDs with multiplicity > 0 are first gathered in the permutation array.
  - The random numbers of substep s use the Philox purposes 2s and 2s + 1; the first substep uses 0 and 1, as with `"none"`.
- `hall_rate` holds the kernel of a pair, used by both.

The cells are independent: a warp that takes substeps does more work on its cell, and the other warps go on with the next cells.

With `"none"`, and with `"adaptive"` in the cells with M = 1, the operations are those of the original code.
The counters of section 3 are kept on the device (`coal_stats`, `coal_maxsub`) and read by `sdm_gpu_coalescence_stats`.

### CPU (`contrib/SDM/sdm_coalescence.f90`)

- `sdm_coales_preparation` also lists the SD without a pair of a cell with an odd number of SDs, so that `icp` lists all SDs of every cell.
- `sdm_coales_substeps` computes M per cell from this list, as on the GPU, with the largest terminal velocity of the cell in place of v_i: the terminal velocities of the CPU version are those of the radii at the start of the step, which need not keep the order of the radii in the later substeps.
- `sdm_coales_substep_next` gives every cell with time left its M and the inverse cell volume scaled to 1/M of the time left (`sdm_coales_main` takes the inverse cell volume times Δt).
- `sdm_coales_rp` and `sdm_coales_ipos` repeat `sdm_coales_preparation` (the SDs still present in the cells with time left; the merged ones have `idx = 0`), `sdm_coales_substep_next` and `sdm_coales_main` until no cell has time left.
- `hall_area` holds the kernel of a pair (without the velocity difference), used by `sdm_coales_main` and `sdm_coales_substeps`.

## 5. Results

Warm bubble with 128 SDs per cell (3×80×50 cells of 100 m, 1800 s, one process).

- With `"none"`, the CPU and the GPU versions give the same results as the code without the option, bit for bit, over the whole run.
- With `"adaptive"`, the results depend on the option from the first step with substeps (1150 s at a microphysics step of 1 s).

GPU, eight runs with different random numbers per setting (ranges over the runs):

| Microphysics step | Option | Pairs capped | Collisions lost by the cap | Steps of a cell with substeps | Most substeps of a cell | Main loop |
|---|---|---|---|---|---|---|
| 1 s | `"none"` | 171 (one run) | 1.7×10¹³ | – | – | 2.38–2.44 s |
| 1 s | `"adaptive"` | 0 | 0 | 7200–8100 | 4–5 | 2.46–2.53 s |
| 5 s | `"none"` | 10 600–12 200 | 2.0–2.2×10¹⁵ | – | – | 2.02–2.04 s |
| 5 s | `"adaptive"` | 0 | 0 | 60 500–63 900 | 14–21 | 2.17–2.22 s |

- At a step of 5 s, the rain water of the domain is higher with `"adaptive"` at 1000–1200 s (by 5–11 %, outside the range of the runs without the option at 1200 s) and lower afterwards: the rain forms and falls out earlier.
- The cells with substeps are those with raindrops. On the GPU, the main loop takes 2.49 s on average with `"adaptive"` against 2.38–2.44 s without (step of 1 s), and 2.20 s against 2.03 s (step of 5 s), where M is computed before each of about 100 000 substeps.
- On the CPU (36 threads, one run each), the pairs capped fall from 116 to 0 at a step of 1 s and from 10 776 to 0 at 5 s. At 1 s, the coalescence takes 9.8 s instead of 4.3 s, and the main loop 149 s instead of 140 s.

In the SCMS case of Matsushima et al. (2023) (50 m, step of 0.2 s, 10 800 s), the expected events exceeded the limit for 2 of 1.2×10¹¹ pairs tested, so that the option has no effect there.
