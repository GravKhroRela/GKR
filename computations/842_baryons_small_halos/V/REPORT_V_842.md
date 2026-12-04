# Report V — Study 842: baryonic content of small haloes and growth

Checker V, 2 Dec. 2026. I applied `PROTOCOL_842.md` as written, with the conventions of protocols 839 and 841. **I read no E/ file.**

**Code**
- Taken over from my earlier V studies: `vbase.py`, `v837cos.py` (BBKS, Sheth–Tormen, growth), `v838.py` (M_law) and `v839.py` (Rsp_of), all in `839_splashback/V/`.
- The functions of `841_layer_crossing/V/v841.py` (M_deg, ε̄, growth) are copied identically into `v842.py`, because v841.py runs on import.
- The R200m override introduced in 841 is kept, with a search interval [1e-5; 10] R200, needed up to z = 10.

**Files** (in `computations/842_baryons_small_halos/V/`)
- `v842.py` → `run_principal.out`, `res842.npz`;
- `v842_ceiling.py` → `ceiling.out` (reading outside the protocol).

**Execution**: Python 3 -I -B, numpy and scipy only. Constants: f_b = 0.049/0.315 = 0.15556; h = 0.674; m = 3.4 eV (s* = 1.908e-40 SI).

**Continuity check with V/841**
- ε(a, 1e8, z = 0) = −0.959 and ε(a, 10^11.5) = +0.960 (V/841: −0.96 and +0.96);
- ε̄(a, z = 0.5) = −0.0894 (V/841: −0.089).

Model (a) therefore reproduces exactly the main case of 841.

## Conventions adopted (readings)

- **Halo** (main, 839/841 convention): M200c defined on ρ_c(0), Dutton–Macciò z = 0 concentration, Moster 2013 M_* at z = 0. R_sp from More+15 with Ω_m(z) and R200m(z), Γ = 1.5.
- **M_ph(R_sp)** = M_law(R_sp; M_b) (GKR law, point mass M_b). M_ΛCDM = M_b + M_NFW(<R_sp).
- **ε̄(z)** = ∫_{1e8}^{M_deg(z)} (dn_ST/dlnM) M F ε dlnM / ρ̄_m, with F = M_NFW(<R_sp)/M200. M_deg(z) is taken in the main sense of 841 (ρ̄ = 200 ρ_c(z), σ = v_c(R200)/√2): log M_deg = 12.94; 13.06; 13.19; 13.42; 13.60; 13.86; 13.96; 14.12; 14.25 at the z of the protocol.
- **Growth**: μ = 1 + ε̄(z), linearly interpolated in z on the grid 0; 0.5; 1; 2; 3; 5; 6; 8; 10, and μ = 1 beyond z = 10.
- **Filtering mass**: M_c(z) = 6.5e9/h × e^{−0.63 z} M☉ = 9.64e9 e^{−0.63 z} M☉ for z ≤ 6, i.e. 2.20e8 M☉ at z = 6; M_c = 1e6 M☉ for z > 6.
- **(b), M_* without the 1.3 factor**: literal reading of the protocol. The variant with 1.3 M_* is given below.

## ε(M) at z = 0

| log M200 | (a) 1.3 M_* | **(b)** | (b) M_c × 0.5 | (b) M_c × 2 | (c) f_b M200 |
|---|---|---|---|---|---|
| 9 | −0.866 | **+0.618** | +2.114 | −0.271 | +8.53 |
| 10 | −0.561 | **+3.842** | +4.558 | +2.774 | +5.42 |
| 11 | +0.377 | **+3.315** | +3.376 | +3.198 | +3.33 |
| 12 | +0.663 | **+2.148** | +2.151 | +2.140 | +1.91 |
| (8, information) | −0.959 | −0.876 | −0.680 | −0.944 | +13.13 |

**Baryonic content of model (b) at z = 0**

| log M200 | M_* | M_gas | Gas fraction of M_b | M_b/(f_b M200) |
|---|---|---|---|---|
| 9 | 1.9e4 | 3.6e6 | **0.995** | 0.023 |
| 10 | 4.6e6 | 8.0e8 | **0.994** | 0.51 |
| 11 | 1.0e9 | 1.44e10 | **0.934** | 0.99 |
| 12 | 3.4e10 | 1.54e11 | **0.818** | 1.21 |
| (8) | 81 | 878 | 0.916 | 0.0006 |

- Variants at 1e9 / 1e10 / 1e11 / 1e12: gas fraction 0.999 / 0.996 / 0.937 / 0.819 for M_c × 0.5, and 0.974 / 0.990 / 0.930 / 0.817 for M_c × 2.
- Model (a): the “gas” fraction is 0.3/1.3 = 23 %, if the 1.3 factor is read as cold gas. Model (c): the composition is not specified.

**ε(M, z), model (b)**: above 1e9, ε stays positive and large at all epochs.

| z | 1e8 | 1e9 | 1e10 | 1e11 | 1e12 |
|---|---|---|---|---|---|
| 0.5 | −0.85 | +0.81 | +3.23 | +2.54 | +1.59 |
| 1 | −0.80 | +1.06 | +2.82 | +2.06 | +1.25 |
| 2 | −0.63 | +1.57 | +2.25 | +1.48 | +0.85 |
| 3 | −0.30 | +1.94 | +1.87 | +1.16 | +0.63 |
| 5 | +0.96 | +2.06 | +1.41 | +0.82 | +0.42 |
| 6 | +1.67 | +1.96 | +1.26 | +0.72 | +0.36 |
| 8 | +2.70 | +1.72 | +1.04 | +0.58 | +0.27 |
| 10 | +2.32 | +1.47 | +0.87 | +0.46 | +0.19 |

## ε̄(z)

The weight ∫ n M F dlnM / ρ̄_m is 0.467; 0.434; 0.383; 0.249; 0.149; 0.053; 0.031; 0.010; 0.003 at the z of the grid.

| Model | z = 0 | 0.5 | 1 | 2 | 3 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|---|---|
| (a) stars only | −0.003 | −0.089 | −0.128 | −0.127 | −0.096 | −0.044 | −0.027 | −0.009 | −0.003 |
| **(b) main** | **+1.021** | **+0.741** | **+0.557** | **+0.320** | **+0.197** | **+0.084** | **+0.053** | **+0.018** | **+0.005** |
| (b) M_c(0) × 0.5 | +1.175 | +0.864 | +0.659 | +0.389 | +0.241 | +0.096 | +0.058 | +0.018 | +0.005 |
| (b) M_c(0) × 2 | +0.871 | +0.623 | +0.458 | +0.251 | +0.150 | +0.066 | +0.045 | +0.018 | +0.005 |
| (c) f_b M200 | +1.865 | +1.357 | +1.026 | +0.586 | +0.338 | +0.112 | +0.063 | +0.018 | +0.005 |

At z = 8 and 10, the variants of (b) and model (c) coincide: before reionisation, M_c = 1e6 M☉ and all the gas is retained.

## Growth relative to ΛCDM (C1: σ8(0); C2: fσ8 at z = 0.3 and 0.5; tolerance ±10 %)

| Reading | σ8/σ8,ΛCDM | fσ8 (0.3) | fσ8 (0.5) | C1 | C2 |
|---|---|---|---|---|---|
| (a) stars only | 0.926 (−7.4 %) | 0.876 | 0.877 | holds | **violated** |
| **(b) main** | **1.286 (+28.6 %)** | **1.609** | **1.512** | **violated** | **violated** |
| (b) M_c(0) × 0.5 | 1.344 | 1.733 | 1.617 | violated | violated |
| (b) M_c(0) × 2 | 1.228 | 1.489 | 1.410 | violated | violated |
| (c) f_b M200 | 1.540 | 2.186 | 1.979 | violated | violated |
| *Readings outside the protocol, all on (b)* | | | | | |
| (b) with 1.3 M_* | 1.289 | 1.616 | 1.517 | violated | violated |
| (b) Γ = 0.5 / Γ = 3 | 1.363 / 1.215 | 1.777 / 1.455 | 1.651 / 1.383 | violated | violated |
| (b) M_min = 1e9 | 1.262 | 1.580 | 1.482 | violated | violated |
| (b) degeneracy at the edge | 1.271 | 1.569 | 1.485 | violated | violated |
| (b) halo defined at z (Moster13(z), DM14(z), ρ_c(z)) | 1.254 | 1.561 | 1.465 | violated | violated |
| (b) step at z = 6 (ε̄(6⁺) = +0.063 before reionisation) | 1.287 | 1.610 | 1.513 | violated | violated |
| (b) μ = 1 beyond z = 6 | 1.277 | 1.598 | 1.501 | violated | violated |
| (b) M_b capped at f_b M200 | 1.277 | 1.586 | 1.494 | violated | violated |
| (a) halo defined at z | 0.795 | 0.685 | 0.684 | violated | violated |
| (c) halo defined at z | 1.568 | 2.245 | 2.033 | violated | violated |

Control: with ε̄ = 0, we recover 1.000000 for all three quantities.

## Verdict: **G-NO**

Model (b) main violates C1 (σ8 at +28.6 %) and C2 (fσ8 at +61 % and +51 %). Its two variants M_c × 0.5 and × 2 violate as well, as do all readings of (b) outside the protocol.

The direction of the deviation is **opposite to the S8 tension**: σ8/σ8,ΛCDM > 1.

**Why.** After reionisation, haloes from 1e9.5 to 1e11 M☉ keep almost all their gas (M_c ≈ 1e10 M☉ at z = 0 and 2e8 M☉ at z = 6). Their M_b is no longer a few 1e6 M☉ of stars but ≈ f_b M200. Yet the GKR law applied to a point mass M_b ≈ f_b M200 gives M_ph(R_sp) ≫ M_ΛCDM(R_sp), with ε ≈ +2 to +4 between 1e10 and 1e11. The deep regime amplifies the phantom mass all the more strongly as the mass is small.

The negative ε̄ of (a) (841: the “light” dwarfs) thus becomes strongly positive. The growth result flips from −12 % (a) to +61 % (b) in fσ8. This is the quantitative confirmation of the warning of 841: C depends entirely on M_b in the small haloes. With a realistic baryonic content (gas retained above M_c), the “rank 3 + degeneracy” rule does not respect growth.

None of the three readings of the protocol ((a), (b), (c)) satisfies both C1 and C2. (a) satisfies C1, but violates C2 at −12 %.

## Ambiguities and readings

1. **M_* in (b)**: the protocol writes M_* and not 1.3 M_*. I took M_* as main. With 1.3 M_*, the difference stays below 1 point.
2. **Moster M_* at which z in (b)**: I kept the z = 0 relation of 841, since (a) specifies it. The “halo at z” reading is given; it does not change the verdict.
3. **(b) can exceed f_b M200**: at 1e12, M_b/(f_b M200) = 1.21, because M_* is added to the gas retained by the Gnedin form. Capped reading outside the protocol: σ8 = 1.277, verdict unchanged.
4. **Discontinuity of M_c at z = 6**: it goes from 2.2e8 to 1e6 M☉. I evaluated z = 6 with the Okamoto form (“z ≤ 6”) and interpolated linearly between 6 and 8. A step at 6⁺ or μ = 1 beyond z = 6 changes less than 1 point.
5. **Units of M_c**: 6.5e9 h⁻¹ M☉ converted to 9.64e9 M☉ (M200 in M☉).
6. **Halo convention at high z**: the z = 0 halo on ρ_c(0) of 839/841 was kept up to z = 10. This then requires R200m < R200c, hence the widened search interval. The “halo defined at z” reading is given; it does not change the verdict.
7. **M_deg**: main case of 841 (mean density 200 ρ_c(z)). The “edge” variant is given.
8. **Filtering formulas**: Gnedin 2000 and Okamoto 2008 are taken in the exact form fixed by the protocol (exponent 3, factor 2^{1/3} − 1, slope 0.63), without checking against the papers, for lack of network.
9. **Status**: this is a study; the action is not modified. M_ph is computed, as in 839 and 841, with the GKR law applied to a point M_b at R_sp.

## Summary (10 lines)

1. V code of 839 and 841 reused. Model (a) reproduces 841 exactly: ε(1e8) = −0.96, ε̄(0.5) = −0.089.
2. ε(M) at z = 0 for 1e9 / 1e10 / 1e11 / 1e12: (a) −0.87 / −0.56 / +0.38 / +0.66; (b) +0.62 / +3.84 / +3.32 / +2.15; (c) +8.5 / +5.4 / +3.3 / +1.9.
3. Gas in M_b(b) at z = 0: 99.5 % / 99.4 % / 93.4 % / 81.8 % at the four masses. M_b(b) is 2 %, 51 %, 99 % and 121 % of f_b M200.
4. ε̄(z), model (b), z = 0 → 10: +1.02; +0.74; +0.56; +0.32; +0.20; +0.084; +0.053; +0.018; +0.005.
5. ε̄(z), model (a): −0.003 → −0.128 (z = 1) → −0.003 (z = 10); model (c): +1.87 at z = 0.
6. Growth (a): σ8 0.926, fσ8 0.876 and 0.877 (C1 holds, C2 violated).
7. Growth (b): σ8 **1.286**, fσ8 **1.609** and **1.512**. Variants M_c × 0.5: 1.344 / 1.733 / 1.617; M_c × 2: 1.228 / 1.489 / 1.410.
8. Growth (c): σ8 1.540, fσ8 2.19 and 1.98. All readings of (b) outside the protocol (1.3 M_*, Γ, M_min, edge, halo at z, z = 6, cap) violate.
9. Cause: with the retained gas, M_b ≈ f_b M200 above M_c ~ 1e10 M☉, and the GKR law gives ε ≈ +2 to +4 over 1e10–1e11. The effect is opposite to the S8 direction.
10. **V verdict: G-NO.** (b) main violates C1 and C2, and its two variants violate as well. Growth is not respected with a realistic baryonic content.
