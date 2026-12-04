# Report V — study 839: soft phase bounded by the splashback radius

V, 2 Dec. 2026. Independent computation from `PROTOCOL_839.md` and `PROTOCOL_838.md`. I read no E/ file.

**Code**
- `V/v839.py`: R200m, R_sp, model S, f_sat, parts A, B and C.
- `V/v839_run.py`: full run.
- `V/v839_extra.py`: part B as a function of z and mass ranges.

**Modules taken over from my earlier V work, with no change of substance**
- `v838.py`: copy of V/838, only the `HERE` path changes. It contains the ΔΣ projection, the BBKS two-halo term and the Sheth–Tormen bias.
- `vbase.py`: law, NFW, Moster, Dutton–Macciò.
- `v837cos.py`: BBKS, growth, Sheth–Tormen mass function of 837.

**Outputs**: `run_principal.out`, `run_extra.out`.

**Execution**: `python3 -I -B`, numpy/scipy only.

**Continuity check**: χ²(L, f_sat = 1) gives back exactly the values of V/838:
- D1: 20.70 (b ST) and 18.61 (b = 0);
- D2: 105.78 and 128.76;
- D3: 249.30 and 258.82.

## 1. Splashback radius (mean KiDS galaxy, log M_gal = 10.69, z = 0.22)

**Halo of 838.** We take M_* = M_gal/1.3, then Moster z = 0 gives log M200c = 12.066 with c(Dutton–Macciò) = 8.235. Hence R200c = 222.5 kpc on ρ_c(0).

**Conversion to R200m.** R200m is the radius where the mean density of the NFW equals 200 ρ̄_m(0.22), physical: R200m = 280.1 kpc, i.e. R200m/R200c = 1.2587. We have Ω_m(0.22) = 0.4550.

| Γ | R_sp/R200m | R_sp [kpc] | **R_sp/R200c** |
|---|---|---|---|
| 0.5 | 1.4435 | 404.3 | **1.817** |
| 1.5 (main) | 1.2267 | 343.6 | **1.544** |
| 3 | 1.0100 | 282.9 | **1.271** |

**Reading variant**: halo defined on ρ_c(0.22) and c from Dutton–Macciò 2014 at z = 0.22. We get R200c = 206.2 kpc and R_sp/R200c = 1.999 / 1.699 / 1.398. I keep the halo of 838 (ρ_c(0)) to stay consistent with part A.

**D3 bins, Γ = 1.5.** R_sp = 173 / 298 / 413 / 596 kpc. The ratio R_sp/R200c ranges from 1.538 to 1.550.

## 2. Part A — lensing

**Model S.** It is H1 of 838 with R_w = R_sp: M = M_law(r) for r ≤ R_sp, then M_ph(R_sp) + M_NFW(r) − M_NFW(R_sp). The projection, the truncation at 20 Mpc and the two-halo term are those of V/838.

**f_sat (main reading).** The total model (1 halo + 2 halos) is multiplied by f_sat for R > 0.3 Mpc. For D1/D2, this concerns 8 bins out of 15 (R from 360 to 2223 kpc).
- Variant: f_sat on the one-halo term only (§4).

Notation: S(f) and L(f) are the χ² with f_sat = f. N = 15, 15 and 60 for D1, D2 and D3.

### Γ = 1.5 (main)
| set | b | S(1) | L(1) | S(1.3) | L(1.3) | S1−L1 | **S1.3−L1** | **S1.3−L1.3** |
|---|---|---|---|---|---|---|---|---|
| D1 | ST | 17.90 | 20.70 | 16.95 | 27.92 | **−2.80** | −3.75 | −10.97 |
| D1 | 0 | 20.87 | 18.61 | 18.31 | 20.73 | +2.26 | −0.29 | −2.41 |
| D2 | ST | 182.62 | 105.78 | 96.21 | 91.27 | +76.85 | **−9.57** | **+4.94** |
| D2 | 0 | 272.51 | 128.76 | 179.64 | 61.62 | +143.75 | +50.88 | +118.03 |
| D3 | ST | 277.75 | 249.30 | 218.51 | 251.97 | +28.45 | **−30.79** | **−33.46** |
| D3 | 0 | 349.92 | 258.82 | 266.20 | 193.76 | +91.10 | +7.37 | +72.44 |

### Γ = 0.5
| set | b | S(1) | L(1) | S(1.3) | L(1.3) | S1−L1 | S1.3−L1 | S1.3−L1.3 |
|---|---|---|---|---|---|---|---|---|
| D1 | ST | 17.83 | 20.70 | 18.10 | 27.92 | −2.87 | −2.60 | −9.82 |
| D1 | 0 | 20.39 | 18.61 | 18.78 | 20.73 | +1.79 | +0.17 | −1.95 |
| D2 | ST | 158.49 | 105.78 | 83.31 | 91.27 | +52.71 | −22.47 | −7.97 |
| D2 | 0 | 242.97 | 128.76 | 157.60 | 61.62 | +114.21 | +28.84 | +95.99 |
| D3 | ST | 265.50 | 249.30 | 208.92 | 251.97 | +16.20 | −40.38 | −43.05 |
| D3 | 0 | 333.84 | 258.82 | 250.15 | 193.76 | +75.02 | −8.68 | +56.39 |

### Γ = 3
| set | b | S(1) | L(1) | S(1.3) | L(1.3) | S1−L1 | S1.3−L1 | S1.3−L1.3 |
|---|---|---|---|---|---|---|---|---|
| D1 | ST | 18.03 | 20.70 | 16.25 | 27.92 | −2.67 | −4.45 | −11.67 |
| D1 | 0 | 21.37 | 18.61 | 18.23 | 20.73 | +2.76 | −0.38 | −2.50 |
| D2 | ST | 207.15 | 105.78 | 115.56 | 91.27 | +101.38 | +9.78 | **+24.29** |
| D2 | 0 | 301.87 | 128.76 | 207.19 | 61.62 | +173.11 | +78.43 | +145.58 |
| D3 | ST | 294.58 | 249.30 | 229.36 | 251.97 | +45.28 | −19.94 | −22.61 |
| D3 | 0 | 370.28 | 258.82 | 283.01 | 193.76 | +111.46 | +24.19 | +89.26 |

### Criterion A (b ST, Γ = 1.5)

**Result: A holds.**
- **D1**: S − L = −2.80 (f_sat = 1 on both sides) and −3.75 (S at 1.3 against L at 1). The criterion holds.
- **Whole D2, f_sat = 1.3**:
  - −9.57 against L(1);
  - +4.94 against L(1.3).
  - The criterion holds in both comparisons.
- **Whole D3, f_sat = 1.3**: −30.8 against L(1) and −33.5 against L(1.3). The criterion holds.
- **Without contamination (f_sat = 1)**: A is violated on D2 (+76.9) and on D3 (+28.5). A therefore holds **only with f_sat = 1.3**.

**Sensitivities**
- **Γ = 0.5**: holds everywhere (D2 −22.5 / −8.0).
- **Γ = 3**: D2 gives +9.78 against L(1), borderline, and +24.3 against L(1.3). The criterion is violated in this second comparison.
- **b = 0**: A is violated on D2 at every Γ (≥ +28.8), and on D3 from Γ = 1.5 in the comparison with L(1.3).

## 3. Part B — growth

**Computation**
- Haloes of M200c = 10^10.5 to 10^13 M☉, Dutton–Macciò NFW on ρ_c(0).
- Baryonic mass: M_b = 1.3 M_*(Moster z = 0), by the convention of 838.
- We compute R_sp(Γ, z), then:
  - ε = M_law(R_sp; M_b) / [M_b + M_NFW(<R_sp)] − 1;
  - F = M_NFW(<R_sp)/M200;
  - ε̄ = ∫ (dn_ST/dlnM) M F ε dlnM / ρ̄_m, with the mass function of V/837 (BBKS, σ8 = 0.811).

**Reading**: the main case is at z = 0 (present-day haloes, late growth of 837). The table also gives z = 0.22, the epoch of the lenses.

**ε(M), Γ = 1.5**

| log M200 | z = 0: ε | z = 0: F | z = 0.22: ε | z = 0.22: F |
|---|---|---|---|---|
| 10.5 | −0.211 | 1.326 | −0.284 | 1.230 |
| 11.0 | +0.377 | 1.344 | +0.251 | 1.242 |
| 11.5 | +0.960 | 1.364 | +0.783 | 1.255 |
| 12.0 | +0.663 | 1.385 | +0.517 | 1.269 |
| 12.5 | +0.032 | 1.408 | −0.055 | 1.284 |
| 13.0 | −0.399 | 1.433 | −0.448 | 1.300 |

- **Maximum.** ε reaches +0.98 around log M = 11.6 (z = 0).
- **Ranges where |ε| ≤ 0.07.** There are only two narrow bands around the sign changes:
  - at z = 0: [10.65; 10.76] and [12.47; 12.60];
  - at z = 0.22: [10.73; 10.85] and [12.38; 12.51].
- For the mean KiDS galaxy at z = 0.22, ε = +0.44.

**ε̄ (mass weighting, normalised to ρ̄_m)**

| | Γ = 0.5 | **Γ = 1.5** | Γ = 3 |
|---|---|---|---|
| z = 0 | +0.156 | **+0.106** | +0.059 |
| z = 0.22 | +0.105 | +0.066 | +0.030 |

- Weight ∫ n M F dM / ρ̄_m ≈ 0.32 (z = 0, Γ = 1.5). The mean over galaxy haloes alone is therefore ⟨ε⟩ = +0.33.
- Trend with z (Γ = 1.5): ε̄ = +0.033 at z = 0.5 and +0.000 at z = 1.

**Criterion B (|ε̄| ≤ 0.07)**
- **Violated in the main case** (z = 0, Γ = 1.5: +0.106).
- Holds only if one takes z = 0.22 (+0.066, borderline) or Γ = 3 (+0.059).
- Per mass, |ε| ≤ 0.07 holds only over ~0.1 dex around 10^10.7 and 10^12.5. Everywhere else, |ε| reaches 0.2 to 1.

## 4. Part C — SPARC

**Computation.** M_* = 0.5 L[3.6] (column 8). Moster halo z = 0, with c from Dutton–Macciò and R200c on ρ_c(0). R_sp at z = 0, with Ω_m = 0.315 and R200m on 200 ρ̄_m(0). We use the 175 galaxies and 3391 points (column 1 of rotmod).

**Result: 3391/3391 = 100.000 % of the points inside R_sp**, for all three values of Γ.
- The worst case is UGC00128: R_max/R_sp = 0.22 (Γ = 1.5), i.e. 0.27 with Γ = 3.
- **Criterion C holds**, with a very wide margin.

## 5. Verdict

| criterion | main | sensitivities |
|---|---|---|
| A | **holds**, but only thanks to f_sat = 1.3 (f_sat = 1: D2 +76.9, D3 +28.5) | violated with b = 0; with Γ = 3, D2 gives +24.3 against L(1.3) |
| B | **violated**: ε̄ = +0.106 > 0.07 | holds at z = 0.22 (+0.066) or with Γ = 3 (+0.059); violated at Γ = 0.5 |
| C | **holds** (100 %) | — |

**Reading of the verdict grid**
- **SB-YES** is excluded, since B is violated in the main case.
- **SB-NO** requires “A or B violated in all readings”. This is the case neither for A (holds with f_sat = 1.3) nor for B (holds in two readings).
- **SB-PARTIAL** applies: A holds only with f_sat = 1.3, and B holds neither in the main case nor for all masses.

**V verdict: SB-PARTIAL, bordering on SB-NO for part B.** The 0.07 threshold is reached only by secondary readings (epoch z = 0.22, Γ = 3). For all masses except two 0.1 dex bands, |ε(M)| is 0.2 to 1.

## 6. Ambiguities and readings

1. **Halo definition for R200m.**
   - Choice: M200c on ρ_c(0) (convention of 838), then R200m on physical 200 ρ̄_m(z), keeping the same NFW profile.
   - ρ_c(z) variant: R_sp/R200c goes from 1.544 to 1.699 (Γ = 1.5). I did not propagate it to the χ². It moves R_sp by about +10 % relative to R200c, but R200c itself drops; R_sp is 350 kpc instead of 344.
2. **Application of f_sat.**
   - Main: on the total model beyond R = 0.3 Mpc, in projected R. For D1/D2, R is computed with M_gal = 10^10.69; for D3, the published R are used.
   - Variant on the one-halo term only, with Γ = 1.5 and b ST:
     - D2: S1.3 − L1 = +3.75 (holds) and S1.3 − L1.3 = +31.05 (violated);
     - D3: −29.1 and −9.0;
     - D1: −3.9 and −9.0.
   - In this variant, A therefore holds only against L(1).
3. **Reference L in criterion A.**
   - The protocol says “with f_sat = 1.3 on D2 and D3 … Also compare with L with f_sat = 1.3”. I read the main comparison as against L(f_sat = 1), and the second against L(1.3); both are given.
   - In the main case (Γ = 1.5, b ST, f_sat on the total), both comparisons pass.
   - Remark: f_sat = 1.3 strongly improves L with b = 0 on D2 (128.8 → 61.6). With b ST, the improvement is small (105.8 → 91.3).
4. **Share of f_sat in A.** Without f_sat, S is strongly rejected by KiDS (+77 on D2, +28 on D3). Result A rests entirely on the 30 % contamination correction, applied wholesale beyond 0.3 Mpc.
5. **D1 still does not discriminate.** All |Δχ²| are ≤ 11 and S is slightly preferred. The effective judge is KiDS.
6. **Epoch of part B.**
   - The protocol does not fix z; I took z = 0 as main. ε̄ decreases with z: 0.106 / 0.066 / 0.033 / 0.000 at z = 0 / 0.22 / 0.5 / 1.
   - At z > 0, I kept Moster and Dutton–Macciò z = 0 as well as ρ_c(0) for M200. Only R200m, Ω_m(z), the mass function and R_sp evolve. This is an approximation.
7. **Normalisation of ε̄.** Normalising by ρ̄_m (and not by ∫ n M F dM) dilutes ε by the mass fraction in these haloes, about 0.32. The mean over galaxy haloes alone is +0.33 (z = 0) and +0.22 (z = 0.22). B is reached only at the cost of this dilution.
8. **M_b in part B.** I took M_b = 1.3 M_*(Moster), without hot gas or baryons outside the galaxy.
   - The sign of ε depends strongly on M_b, because M_ph ∝ √M_b in the deep regime.
   - Another convention, for example M_b = f_b M200, would change ε substantially.
9. **SPARC.** Low-L galaxies: Moster is extrapolated very low (min M_* = 10^6.78), but R_sp stays ≥ 86 kpc (Γ = 1.5) and ≥ 71 kpc (Γ = 3), well beyond the measured points. The result of C is robust.

## 7. Summary (10 lines)

1. Mean KiDS galaxy (log M200c = 12.07, R200c = 222.5 kpc, z = 0.22): R_sp/R200c = 1.817 / 1.544 / 1.271 for Γ = 0.5 / 1.5 / 3, with R200m/R200c = 1.259.
2. A, D1 (b ST, Γ = 1.5): χ² S/L = 17.90/20.70 (f_sat = 1) and 16.95/27.92 (f_sat = 1.3); S − L = −2.8. The criterion holds.
3. A, whole D2, f_sat = 1.3: S = 96.2 against L = 105.8 (f = 1) and 91.3 (f = 1.3); differences −9.6 and +4.9, holds. With f_sat = 1: +76.9, violated.
4. A, whole D3, f_sat = 1.3: S = 218.5 against L = 249.3 and 252.0; differences −30.8 and −33.5, holds. With f_sat = 1: +28.5.
5. With b = 0: D2 S − L ≥ +50 at Γ = 1.5 (f_sat = 1.3), so A is violated. With Γ = 3, D2 gives +24.3 against L(1.3).
6. A therefore holds in the main case, but only thanks to f_sat = 1.3.
7. B: ε(M) goes from −0.21 (10^10.5) to +0.96 (10^11.5), then −0.40 (10^13); ε̄ = +0.106 (z = 0, Γ = 1.5), beyond 0.07, hence violated.
8. B holds only at z = 0.22 (+0.066) or at Γ = 3 (+0.059). Per mass, |ε| ≤ 0.07 holds only over two 0.1 dex bands.
9. C: 3391/3391 SPARC points (100 %) inside R_sp; the worst case has R_max/R_sp = 0.22, so the criterion holds.
10. **V verdict: SB-PARTIAL** (A only with f_sat = 1.3; B violated in the main case, holds in two secondary readings), bordering on SB-NO for B.
