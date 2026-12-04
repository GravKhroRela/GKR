# Report V — study 838: is the lensing plateau beyond R200 required?

V, 2 Dec. 2026. Independent computation from `PROTOCOL_838.md` and the Brouwer et al. 2021 data. I read no E/ file.
Code: `V/v838.py` (models, projection, two-halo term), `V/v838_run.py` (χ²), `V/t_tests.py` (checks).
Modules taken over from my earlier V work: `vbase.py` (copy of V/834: law, NFW, Moster, Dutton–Macciò) and `v837cos.py` (copy of V/837: BBKS, growth, Sheth–Tormen).
Outputs: `run_principal.out` (full text), `run_naif2h.out`, `run_rmax10.out`, `run_rmax40.out`.
Execution: `python3 -I -B`, numpy 2.5 and scipy 1.18 only.

## 1. Implementation (declared readings)

- **Data.** ESD_t is divided by the bias column. The covariance is divided by its column 7. The covariance is placed by matching the g_bar (or R) values of columns 3 and 4, with no mismatch (assert). h70 units kept: the R of fig. 3 are taken as Mpc, and ΔΣ in M☉/pc².
  - **χ² in ΔΣ.** The factor g = 4GΔΣ is common to data and models, so the χ² are identical to those computed in g.
  - **ν.** No parameter is fitted, so ν = N.
- **Radii D1/D2.** R = √(G M_gal / g_bar) with log M_gal = 10.69, i.e. R from 42 to 2223 kpc. The cut g_bar ≥ 7.56e-14 gives 7 points, from 130 to 305 kpc; the point at g = 7.358e-14 (R = 305 kpc) is excluded.
  - For D1, I add the same cut (R ≤ 0.3 Mpc, 7 points) for information.
- **D3.** Four bins of fig. 3, 60 points. The log M_* centres are 9.4; 10.45; 10.7; 10.9, the convention of my V 834/835. M_gal = 1.3 M_*. The covariance is full, including between bins.
- **Halo.** M_* = M_gal/1.3, inversion of Moster z = 0, c from Dutton–Macciò, R200 on ρ_crit(0) with H0 = 67.4. Mean galaxy: log M200 = 12.066, c = 8.24, R200 = 222.5 kpc.
- **3D models.**
  - L: M = g_law(G M_gal/r²) r²/G.
  - H1/H2: M_ph(r) up to R_w, then M_ph(R_w) + M_NFW(r) − M_NFW(R_w).
  - Λ: M_gal + M_NFW(r), with an untruncated NFW.
- **Projection.** *Reading:* “out to 20 Mpc” = sphere truncated at r_max = 20 Mpc.
  - M_cyl(R) = M(r_max)(1 − √(1 − R²/r_max²)) + ∫₀^{arccosh(r_max/R)} M(R ch t)/ch²t dt, with no derivative of M. The central point mass is therefore included exactly.
  - Σ = (dM_cyl/dlnR)/(2πR²), by 5-point differences. ΔΣ = M_cyl/(πR²) − Σ.
  - Checks (`t_tests.py`): NFW against Wright–Brainerd, ratio 1.000000 (1.000005 at 3 Mpc, effect of the truncation); point mass, 1.000000; isothermal, ΔΣ = Σ within 2e-4.
  - Sensitivity to the truncation: r_max = 10 or 40 Mpc changes the χ² by less than 0.1.
- **Two halos.**
  - Spectrum: BBKS with Γ = Ω_m h exp(−Ω_b(1 + √(2h)/Ω_m)) (Sugiyama form, as in 837), n_s = 0.965, normalised to σ8 = 0.811. ΛCDM growth: D(0.22) = 0.8897.
  - ξ_lin(r) is computed by Fourier integral (QAWF), then w(R) = 2∫₀^{100 Mpc} ξ dπ and w̄(<R).
  - *Reading:* comoving coordinates (R_c = (1+z) R, π_max = 100 comoving Mpc, comoving ρ̄_m), then physical Σ = (1+z)² Σ_comoving.
  - Values for b = 1: ΔΣ_2h = 0.038 M☉/pc² at 42 kpc, 0.136 at 305 kpc and 0.339 at 2.2 Mpc.
- **Sheth–Tormen bias** at z = 0.22 (a = 0.707, p = 0.3, δc = 1.686), M = Moster M200, σ(M) on comoving ρ̄_m.
  - D1/D2, M_gal = 10^10.69: **ν = 0.883, b = 0.927**.
  - M_gal ± 0.2 dex: b = 0.881 (10.49) and b = 1.023 (10.89).
  - D3, bins 1 to 4: b = 0.808; 0.895; 0.978; 1.120.

## 2. Results (χ², in brackets χ²/ν)

Δ_H = χ²(H1) − χ²(L).

### D1 — isolated GAMA, log M_gal = 10.69 (N = 15) — main judge
| | L | H1 | H2 | Λ | **Δ_H** | H2 − L |
|---|---|---|---|---|---|---|
| main b = 0.927 | 20.70 (1.380) | 19.36 (1.291) | 18.13 (1.208) | 20.51 (1.367) | **−1.34** | −2.57 |
| b = 0 | 18.61 (1.240) | 23.05 (1.536) | 20.47 (1.365) | 24.58 (1.639) | **+4.44** | +1.86 |
| info R ≤ 0.3 Mpc (N = 7), main | 14.46 | 14.36 | 14.43 | 13.70 | −0.11 | −0.03 |

### D1 — mass ± 0.2 dex
| log M_gal | variant | L | H1 | H2 | Λ | **Δ_H** |
|---|---|---|---|---|---|---|
| 10.49 (b = 0.881) | main | 20.30 (1.353) | 20.11 (1.341) | 18.40 (1.227) | 25.86 (1.724) | **−0.19** |
| 10.49 | b = 0 | 18.61 (1.240) | 23.66 (1.578) | 20.66 (1.377) | 30.10 (2.007) | **+5.06** |
| 10.89 (b = 1.023) | main | 21.38 (1.425) | 17.78 (1.185) | 18.30 (1.220) | 16.48 (1.098) | **−3.61** |
| 10.89 | b = 0 | 18.61 (1.240) | 20.46 (1.364) | 19.82 (1.321) | 18.15 (1.210) | **+1.85** |

χ²(L, b = 0) does not depend on M_gal. This is expected: in the deep regime, R ∝ √M_gal and ΔΣ_L(g_bar) depends only on g_bar. The slight curvature of the law does not change the 4th decimal.

### D2 — isolated KiDS-bright (b = 0.927)
| | N | L | H1 | H2 | Λ | **Δ_H** | H2 − L |
|---|---|---|---|---|---|---|---|
| whole, main | 15 | 105.78 (7.052) | 234.08 (15.605) | 154.49 (10.299) | 291.64 (19.443) | **+128.30** | +48.71 |
| whole, b = 0 | 15 | 128.76 (8.584) | 333.46 (22.231) | 236.12 (15.741) | 396.27 (26.418) | **+204.70** | +107.35 |
| R ≤ 0.3 Mpc, main | 7 | 44.67 (6.381) | 34.10 (4.872) | 43.95 (6.279) | 49.60 (7.086) | **−10.57** | −0.72 |
| R ≤ 0.3 Mpc, b = 0 | 7 | 46.80 (6.686) | 35.88 (5.125) | 46.06 (6.580) | 51.49 (7.356) | **−10.92** | −0.74 |

### D3 — KiDS, four mass bins (N = 60; b per bin)
| | L | H1 | H2 | Λ | **Δ_H** | H2 − L |
|---|---|---|---|---|---|---|
| main | 249.30 (4.155) | 311.64 (5.194) | 256.27 (4.271) | 612.05 (10.201) | **+62.34** | +6.97 |
| b = 0 | 258.82 (4.314) | 389.81 (6.497) | 321.74 (5.362) | 671.94 (11.199) | **+130.99** | +62.92 |
| info R ≤ 0.3 Mpc (N = 28), main | 113.60 | 111.31 | 112.37 | 361.87 | −2.29 | −1.23 |

χ² per bin, main (L / H1 / H2 / Λ):
- bin 1: 82.05 / 101.29 / 94.80 / 102.57;
- bin 2: 64.40 / 91.92 / 62.83 / 120.27;
- bin 3: 47.41 / 81.34 / 57.23 / 98.73;
- bin 4: 67.42 / 60.09 / 57.14 / 300.14.

## 3. Verdict

- **D1, main: Δ_H = −1.34 ≤ +10, hence P2 — PLATEAU NOT REQUIRED.** H1 is slightly better than L (by 1.3), a difference with no significance.
- In the b = 0 variant, Δ_H = +4.44: still ≤ 10, so P1 is not reached.
- **Stability in mass.** Δ_H (main) is −0.19 at 10.49 and −3.61 at 10.89. With b = 0, it is +5.06 and +1.85. The P2 verdict does not change, so no P3 from the mass. Only the sign “H1 better than L” depends on the bias (main or b = 0), not on the mass.
- **D1 against D2 limited to R ≤ 0.3 Mpc:** Δ_H = −10.57 (−10.92 with b = 0), so H1 is better than L. The two data sets go the same way and are not opposed, so no P3.
- **V verdict: P2**, plateau not required by D1, with H1 very slightly preferred in the main case.

## 4. Ambiguities, readings and points to flag

1. **Very weak decisive power of D1.** The four models, ΛCDM included, have χ²/ν between 1.2 and 1.4 in the main case, and all differences are below 6. The “P2” of D1 reflects the absence of a requirement, not a preference for the late soft phase.
2. **The whole KiDS sets strongly require the plateau:** Δ_H = +128 on whole D2 and +62 on D3 (+205 and +131 with b = 0). H2 is intermediate: +49 on D2, +7 on D3. The whole difference comes from R > 0.3 Mpc, since limited to R ≤ 0.3 Mpc we have Δ_H = −10.6 (D2) and −2.3 (D3). The protocol leaves the judgement to D1 and compares with D2 only for R ≤ 0.3 Mpc; this strong KiDS signal beyond 0.3 Mpc therefore does not enter the verdict, but it is massive. The question of KiDS isolation beyond 0.3 Mpc (photo-z) is therefore decisive for the interpretation.
3. **Convention of the two-halo term.** Information variant: ρ̄_m(0) and physical R treated as comoving, without the (1+z)² factor, i.e. an amplitude larger by about 25 %.
   - D1 main: Δ_H = +0.84 instead of −1.34 (P2 unchanged, but H1 is then no longer better than L).
   - Whole D2: +157; D2 R ≤ 0.3: −10.7; D3: +88.
   - If E finds on D1 a positive Δ_H close to +1, this convention is the likely cause.
4. **Truncation of the projection.** I read “sphere truncated at 20 Mpc” (and not “line of sight ± 20 Mpc”). The tests at 10 and 40 Mpc change the χ² by less than 0.1, so the effect is negligible.
5. **π_max = 100 Mpc** taken as comoving; the effect is negligible.
6. **R200 on ρ_crit(0)**, also applied to the lenses at z = 0.22, as the protocol asks. For M_gal = 10^10.69, 9 points out of 15 are beyond R200 and 6 beyond 2 R200.
7. **H1 just beyond R_w.** The switch to the NFW lowers Σ(R) but keeps the enclosed mass, so ΔΣ(H1) slightly exceeds ΔΣ(L) near R ≈ R_w (7.97 against 7.06 at 229 kpc). This is a real effect of the projection, not a numerical artefact.
8. **Limited D2.** The cut g_bar ≥ 7.56e-14 gives 7 points (the point at 7.358e-14 is excluded, R = 305 kpc). For D1, the analogous cut R ≤ 0.3 Mpc gives the same 7 bins.
9. **σ8 and BBKS.** The Γ form with Sugiyama's baryonic correction is a choice of V (taken over from 837). ξ_lin(8/h Mpc, z = 0) = 0.50.

## 5. Summary (10 lines)

1. Main Sheth–Tormen bias: b = 0.927 (M200 = 10^12.07 M☉, ν = 0.88, z = 0.22); per D3 bin: 0.81 / 0.89 / 0.98 / 1.12.
2. D1 GAMA main: χ² L / H1 / H2 / Λ = 20.70 / 19.36 / 18.13 / 20.51 (N = 15); Δ_H = −1.34.
3. D1, b = 0: 18.61 / 23.05 / 20.47 / 24.58; Δ_H = +4.44 (P1 not reached).
4. D1 ± 0.2 dex: Δ_H = −0.19 / −3.61 (main) and +5.06 / +1.85 (b = 0); stable verdict.
5. Whole D2: 105.8 / 234.1 / 154.5 / 291.6; Δ_H = +128.3 (b = 0: +204.7).
6. D2 limited to R ≤ 0.3 Mpc (7 points): 44.7 / 34.1 / 44.0 / 49.6; Δ_H = −10.6 (b = 0: −10.9); no opposition with D1.
7. D3: 249.3 / 311.6 / 256.3 / 612.1 (N = 60); Δ_H = +62.3 (b = 0: +131.0); limited to R ≤ 0.3 Mpc: −2.3.
8. **V verdict: P2, plateau not required by D1**; H1 marginally better than L in the main case (−1.3), not with b = 0.
9. Reservation: D1 discriminates almost nothing (all models have χ²/ν between 1.2 and 1.4), whereas KiDS beyond 0.3 Mpc strongly requires the plateau (+128, +62).
10. Sensitivities: the 2-halo convention (without (1+z)²) moves Δ_H(D1) to +0.84; truncation at 10 or 40 Mpc is negligible.
