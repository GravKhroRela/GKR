# Report V — Study 845, part A: baryon budget of haloes tolerated by growth

Checker V, 2 Dec. 2026. I applied part A of `PROTOCOL_845.md` as written, with the conventions of protocols 841 and 842. Part B (literature) belongs to E and is not treated here. **I read no E/ file.**

**Code**
- `v845.py` imports my `842_baryons_small_halos/V/v842.py` (functions eps, ebar, grow, Mc_of, fgas, Mdeg). That module itself rests on V/839 (vbase, v837cos, v838.M_loi, v839.Rsp_of) and on the functions of V/841.
- Only the M_b function is replaced, by overriding `V.Mb_of`, as in `v842_ceiling.py`.

**Files** (in `computations/845_baryon_budget/V/`)
- `v845.py` → `run_principal.out` (and `log.txt`, same content);
- `info_floor.out`: stellar floor 1.3 M_*/(f_b M200).

**Execution**: Python 3 -I -B, numpy and scipy only, no network.

## Model applied

- M_b = max(1.3 M_*, f_ret f_b M200) if M200 ≥ M_c(z), and M_b = 1.3 M_* otherwise. This is a sharp step at M_c, read literally.
- M_c(z) = 6.5e9 h⁻¹ M☉ × e^{−0.63 z} for z ≤ 6, i.e. 9.64e9 M☉ at z = 0 and 2.2e8 M☉ at z = 6; M_c = 1e6 M☉ for z > 6 (842).
- M_*: Moster 2013 at z = 0. f_b = 0.15556; h = 0.674.
- Conventions of 841 and 842:
  - Γ = 1.5; z = 0 halo defined on ρ_c(0);
  - ε = M_ph(R_sp)/[M_b + M_NFW(R_sp)] − 1;
  - ε̄(z) weighted by Sheth–Tormen from 1e8 M☉ to M_deg(z), on z = 0; 0.5; 1; 2; 3; 5; 6; 8; 10;
  - μ = 1 + ε̄, linearly interpolated, μ = 1 beyond z = 10; integrated growth.
- Mass-dependent variant: f_ret(M) = f_ret,12 (M200/1e12 M☉)^0.3, capped at 1. The max with 1.3 M_* and the step at M_c are kept.

**Checks**
- f_ret = 0 reproduces exactly model (a) of V/842: 0.9258 / 0.8759 / 0.8770, and ε(1e10) = −0.561.
- f_ret = 1 gives σ8 = 1.194. This is less than model (c) of 842 (1.540), because the haloes from 1e8 to M_c (≈ 1e10) keep 1.3 M_* here. In (c), they had f_b M200 and ε ≈ +8 to +13.
- The three quantities increase monotonically with f_ret, in all readings. The window bounds are therefore obtained by brentq (xtol 2e-4) on q = 0.9 and q = 1.1.

## 1. Constant f_ret (main)

| f_ret | σ8/σ8,ΛCDM | fσ8 (0.3) | fσ8 (0.5) | C1 | C2 | ε̄(0) | ε̄(0.5) |
|---|---|---|---|---|---|---|---|
| 0.05 | 0.9556 (−4.4 %) | 0.9254 (−7.5 %) | 0.9236 (−7.6 %) | H | H | +0.041 | −0.046 |
| 0.10 | 0.9766 (−2.3 %) | 0.9638 (−3.6 %) | 0.9588 (−4.1 %) | H | H | +0.086 | −0.005 |
| 0.15 | 0.9951 (−0.5 %) | 0.9994 (−0.1 %) | 0.9906 (−0.9 %) | H | H | +0.133 | +0.036 |
| 0.20 | 1.0123 (+1.2 %) | 1.0332 (+3.3 %) | 1.0205 (+2.1 %) | H | H | +0.181 | +0.077 |
| 0.25 | 1.0285 (+2.9 %) | 1.0659 (+6.6 %) | 1.0491 (+4.9 %) | H | H | +0.230 | +0.117 |
| 0.30 | 1.0442 (+4.4 %) | 1.0981 (+9.8 %) | 1.0771 (+7.7 %) | H | H | +0.280 | +0.157 |
| 0.40 | 1.0747 (+7.5 %) | 1.1622 (+16.2 %) | 1.1320 (+13.2 %) | H | **V** | +0.383 | +0.238 |
| 0.50 | 1.1010 (+10.1 %) | 1.2178 (+21.8 %) | 1.1794 (+17.9 %) | **V** | **V** | +0.472 | +0.308 |
| 0.60 | 1.1238 | 1.2668 | 1.2210 | V | V | +0.550 | +0.368 |
| 0.70 | 1.1441 | 1.3106 | 1.2578 | V | V | +0.619 | +0.422 |
| 0.80 | 1.1622 | 1.3501 | 1.2910 | V | V | +0.682 | +0.471 |
| 0.90 | 1.1786 | 1.3859 | 1.3209 | V | V | +0.739 | +0.515 |
| 1.00 | 1.1935 (+19.4 %) | 1.4187 (+41.9 %) | 1.3482 (+34.8 %) | V | V | +0.792 | +0.555 |

H = holds, V = violated. For reference, f_ret → 0 (stars only) gives 0.926 / 0.876 / 0.877: C2 is violated.

**Bounds** (roots in f_ret)
- σ8 = 0.9: never reached; σ8 = 1.1: 0.496.
- fσ8(0.3) = 0.9: 0.0224; fσ8(0.3) = 1.1: **0.3029**.
- fσ8(0.5) = 0.9: **0.0222**; fσ8(0.5) = 1.1: 0.340.

**Admissible window (C1 and C2): 0.022 ≤ f_ret ≤ 0.303.**
- On the grid, f_ret = 0.05 to 0.30 is admitted.
- The upper edge is set by fσ8 at z = 0.3, the lower edge by fσ8 at z = 0.5 (within 0.0002 of z = 0.3). C1 is never the active constraint.
- The neutral point (zero deviation) is around f_ret ≈ 0.15.

## 2. Variant f_ret(M) = f_ret,12 (M/1e12)^0.3, capped at 1

| f_ret,12 | σ8/σ8,ΛCDM | fσ8 (0.3) | fσ8 (0.5) | C1 | C2 | ε̄(0) | ε̄(0.5) |
|---|---|---|---|---|---|---|---|
| 0.05 | 0.9342 (−6.6 %) | 0.8895 (−11.1 %) | 0.8901 (−11.0 %) | H | **V** | +0.006 | −0.079 |
| 0.10 | 0.9450 (−5.5 %) | 0.9104 (−9.0 %) | 0.9089 (−9.1 %) | H | H | +0.033 | −0.053 |
| 0.15 | 0.9558 | 0.9323 | 0.9281 | H | H | +0.067 | −0.024 |
| 0.20 | 0.9663 | 0.9540 | 0.9470 | H | H | +0.104 | +0.006 |
| 0.25 | 0.9765 | 0.9754 | 0.9655 | H | H | +0.141 | +0.036 |
| 0.30 | 0.9865 (−1.4 %) | 0.9966 (−0.3 %) | 0.9836 (−1.6 %) | H | H | +0.178 | +0.065 |
| 0.40 | 1.0065 (+0.6 %) | 1.0394 (+3.9 %) | 1.0201 (+2.0 %) | H | H | +0.254 | +0.125 |
| 0.50 | 1.0258 (+2.6 %) | 1.0814 (+8.1 %) | 1.0556 (+5.6 %) | H | H | +0.331 | +0.184 |
| 0.60 | 1.0423 (+4.2 %) | 1.1170 (+11.7 %) | 1.0857 (+8.6 %) | H | **V** | +0.396 | +0.233 |
| 0.70 | 1.0565 | 1.1473 | 1.1114 | H | V | +0.449 | +0.273 |
| 0.80 | 1.0688 | 1.1736 | 1.1336 | H | V | +0.494 | +0.307 |
| 0.90 | 1.0796 | 1.1965 | 1.1531 | H | V | +0.531 | +0.335 |
| 1.00 | 1.0893 (+8.9 %) | 1.2167 (+21.7 %) | 1.1704 (+17.0 %) | H | V | +0.562 | +0.360 |

**Bounds in f_ret,12**: fσ8(0.3) = 0.9 → 0.0758; fσ8(0.5) = 0.9 → **0.0768**; fσ8(0.3) = 1.1 → **0.5502**; fσ8(0.5) = 1.1 → 0.654. σ8 never leaves ±10 % on [0; 1].

**Admissible window: 0.077 ≤ f_ret,12 ≤ 0.550.** On the grid, f_ret,12 = 0.10 to 0.50 is admitted.

What this window gives at each mass:

| M200 | 1e10 | 1e11 | 1e12 | 1e13 |
|---|---|---|---|---|
| Lower edge | 0.019 | 0.038 | 0.077 | 0.15 |
| Upper edge | 0.14 | 0.28 | 0.55 | 1 (cap) |

Beyond M_deg(0) ≈ 8.7e12 M☉, haloes are not degenerate, hence frozen: 1e13 is outside the active domain at z = 0.

## 3. Readings outside the protocol (sensitivity; they do not replace the main case)

| Reading | Window in f_ret (constant) | Window in f_ret,12 (mass variant) |
|---|---|---|
| **Main (step at M_c)** | **[0.022; 0.303]** | **[0.077; 0.550]** |
| M_c(0) × 0.5 | [0.013; 0.223] | [0.058; 0.471] |
| M_c(0) × 2 | [0.039; 0.406] | [0.102; 0.666] |
| Gnedin soft cut, f_ret f_b M200 × [1 + (2^{1/3} − 1) M_c/M]^{−3} instead of the step | [0.015; 0.215] | [0.067; 0.489] |

In all readings, the upper edge is set by fσ8(0.3) and the lower edge by fσ8(0.5) or fσ8(0.3).

## 4. ε(M, z = 0), constant f_ret (information)

| f_ret | 1e8 | 1e9 | 1e10 | 1e10.5 | 1e11 | 1e12 | 1e12.5 |
|---|---|---|---|---|---|---|---|
| 0.05 | −0.96 | −0.87 | +0.59 | +0.30 | +0.38 | +0.66 | +0.03 |
| 0.10 | −0.96 | −0.87 | +1.23 | +0.83 | +0.49 | +0.66 | +0.03 |
| 0.20 | −0.96 | −0.87 | +2.12 | +1.56 | +1.09 | +0.66 | +0.15 |
| 0.50 | −0.96 | −0.87 | +3.78 | +2.92 | +2.21 | +1.16 | +0.77 |
| 1.00 | −0.96 | −0.87 | +5.42 | +4.27 | +3.33 | +1.91 | +1.39 |

Reading: below M_c ≈ 1e10, ε stays at −0.9 (stars only) and pulls ε̄ down. Above M_c, ε grows fast with f_ret. The result is a balance between the light dwarfs and the gas-rich haloes from 1e10 to 1e11.

## 5. Ambiguities and readings

1. **The stellar floor masks f_ret around 1e12.** The max(1.3 M_*, ·) is not neutral. The ratio 1.3 M_*/(f_b M200) (Moster z = 0) is:

   | M200 | 1e10 | 1e10.5 | 1e11 | 1e11.5 | 1e12 | 1e12.5 | 1e13 |
   |---|---|---|---|---|---|---|---|
   | 1.3 M_*/(f_b M200) | 0.004 | 0.018 | 0.085 | 0.265 | **0.286** | 0.162 | 0.081 |

   - The upper edge of the constant window (0.303) is therefore barely above the stellar floor at 1e12. For any admissible f_ret, haloes from 1e11.5 to 1e12 have M_b = 1.3 M_*, and ε(1e12) = +0.66 does not depend on f_ret.
   - For the comparison with part B, the **effective retained fraction** of the model is max(f_ret, 1.3 M_*/(f_b M200)), not f_ret alone. At 1e12, it is at least 0.29 throughout the model.
   - An observed value at 1e12 close to 0.3 (stars + cold gas only) is therefore already at the upper edge of the constant window. Any additional hot CGM mass would push it out, if it is counted in M_b.
2. **Which baryons count in M_b.** The protocol writes “baryonic mass that sources the law”. In 839–842, M_b is a point mass inside R_sp. I therefore read f_ret as the fraction of **all** baryons inside the halo: stars, cold gas and hot CGM up to R_sp. If the hot CGM does not source the law (diffuse, uncondensed gas), only stars and cold gas are to be compared. To be settled for the BUDGET verdict. The factor 1.3 on M_*, taken from 841, reads as stars + cold gas.
3. **R_sp versus R200.** The observed fractions are often given within R200 or R500, whereas the model sums up to R_sp (≈ 1.0 to 1.5 R200m). I made no correction: the comparison of part B is done at nominal radius.
4. **Step at M_c.** “M_b = 1.3 M_* below M_c” was read as a sharp cut. The Gnedin soft cut, outside the protocol, tightens the window: [0.015; 0.215].
5. **M_c(z > 6) = 1e6 M☉** (taken from 842). Beyond z = 6, almost all haloes are above M_c and take f_ret f_b M200. Their weight is small (≤ 3 %).
6. **Mass variant**: the cap applies to f_ret(M), not to M_b. The max with 1.3 M_* and the step at M_c are kept. The cap 1 is reached only beyond 1e12/f_ret,12^{3.33}, i.e. around 7e12 for f_ret,12 = 0.55. This is already close to M_deg(0) ≈ 8.7e12 and outside the active domain for small f_ret,12.
7. **f_ret grid**: 0.05 to 0.30 in steps of 0.05, then 0.4 to 1 in steps of 0.1, as instructed, for both cases. The bounds are refined by brentq on [1e-3; 1], beyond the grid.
8. **Halo and M_* at z = 0** at all epochs (841/842 convention). In 842, the “halo defined at z” reading moved σ8 by only a few points. It is not redone here.
9. **Status**: this is a study; the action is not modified. The BUDGET verdict depends on part B (E), which I neither did nor read.

## Summary (10 lines)

1. Part A redone with my V/842 code (itself built on V/839 and V/841), without reading E/. f_ret = 0 reproduces exactly model (a) of 842 (0.926 / 0.876 / 0.877).
2. The three quantities increase monotonically with f_ret. C1 is never limiting: the window is set by fσ8.
3. Constant f_ret: σ8 = 0.956 → 1.194 and fσ8(0.3) = 0.925 → 1.419 as f_ret goes from 0.05 to 1. Zero deviation around f_ret ≈ 0.15.
4. **Window, constant f_ret: 0.022 ≤ f_ret ≤ 0.303.** Upper edge set by fσ8(0.3) = 1.1; C1 gives way only at 0.496.
5. Mass variant: σ8 = 0.934 → 1.089 and fσ8(0.3) = 0.890 → 1.217 as f_ret,12 goes from 0.05 to 1.
6. **Window, variant: 0.077 ≤ f_ret,12 ≤ 0.550**, i.e. f_ret(1e11) between 0.038 and 0.28, and f_ret(1e10) between 0.019 and 0.14.
7. Sensitivity (outside the protocol): M_c × 0.5 → [0.013; 0.22]; M_c × 2 → [0.039; 0.41]; Gnedin cut → [0.015; 0.22].
8. Key point: the floor 1.3 M_*/(f_b M200) is 0.29 at 1e12 and 0.27 at 1e11.5. The effective fraction of the model never drops below ≈ 0.29 there, already at the upper edge of the constant window.
9. Reading to settle for B: does the hot CGM count in M_b? If so, any total observed fraction > 0.3 at 1e11–1e12 falls outside the constant window (and > 0.28 at 1e11 falls outside the variant).
10. The BUDGET verdict (YES, BORDERLINE or NO) depends on the comparison with the censuses of part B, which I did not do; part A provides the window above.
