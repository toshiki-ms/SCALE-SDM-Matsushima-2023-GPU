# Ventilation factor in the condensation of the super-droplets

A falling droplet exchanges vapour and heat faster than one at rest.

| `SDM_condensation_ventilation` (`PARAM_ATMOS_PHY_MP_SDM`) | Condensation / evaporation |
|---|---|
| `.false.` (default) | Without the ventilation factor, as in Matsushima et al. (2023) |
| `.true.` | The growth coefficient of each super-droplet times its ventilation factor |

It runs in the CPU and the GPU versions.

## 1. Ventilation factor

With the option, the growth coefficient G of a super-droplet (r dr/dt = G (s − a/r + b/r³)) is multiplied by

  f(R) = 1 + 1 / (1 / (c₁ R^1.963) + 1 / (c₂ R^0.702)),  c₁ = 6.954×10⁷, c₂ = 1.069×10³ (R in m),

at most 20 (R ≈ 3.3 mm), a fit to the measurements of Kinzer and Gunn (1951) and Pruppacher and Rasmussen (1979) (Bayley et al., 2026).
f is about 1.01 at 10 µm, 1.6 at 0.1 mm and 8.7 at 1 mm.

- f is that of the radius at the start of the step and is fixed in the step (as in Bayley et al., 2026), so that the implicit Euler scheme of Matsushima et al. (2023) keeps its form: the coefficient of the scheme and of its substeps is multiplied by f.
- The same factor applies to the vapour and the heat transfer (it multiplies G = 1/(F_k + F_d)).

## 2. Implementation

- CPU: `sdm_ventilation_factor` (`sdm_condensation_water.f90`), in `sdm_condevp_calc_evolution`.
- GPU: `ventilation_factor` (`gpu/sdm_gpu.cu`) evaluates f from one logarithm and two exponentials; the condensation kernel (`k_condensation`) takes the option as a template parameter, so that the kernel without it is that of the code without the option.

## 3. Warm bubble

128 SDs per cell, 1800 s, one GPU, four runs with different random numbers per setting:

- Without the option, the results are those of the code without it, bit for bit (also on the CPU).
- With it, the rain evaporates more below the cloud: at 1800 s the rain water of the domain is 34 % lower (2.7×10⁻⁵ against 4.1×10⁻⁵ kg/kg on average, with no overlap of the runs) and the vapour 1.7×10⁻⁵ kg/kg higher; the accumulated surface precipitation falls from 0.027 to 0.017 mm.
