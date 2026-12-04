# Report V — study 809c: observed σ — does a threshold σ* separate the soft SPARC galaxies from the frozen groups and clusters?

Independent checker V. The protocol applied is `PROTOCOL_809c.md`, and everything was derived again. The E directory was not read.

Files produced:
- `V/calc_809_c.py`: full computation;
- `V/info_809_c.py`: information checks;
- `V/results_V_809_c.txt`, `V/info_809_c.txt`: outputs;
- `V/values_V_809_c.npz`: numerical values;
- `V/sigma_J_809V_c.png`: figure.

Execution: `python3 -I -B`, numpy and scipy, matplotlib for the figure only.

## 1. Data and conventions

**SPARC (175 galaxies).**
- The MRT is read by splitting on whitespace, V_flat in the field of index 15.
- Reading check: NGC2403 gives V_flat = 131.2 km/s, the expected value.
- We set σ_S = V_flat/√2.
- **40 galaxies have V_flat = 0.** For them, σ_S = max(V_obs)/√2 taken from the rotmod file (a case provided for by the protocol and declared here). List: CamB, D512-2, D564-8, ESO444-G084, F563-V1, F565-V2, F567-2, F568-1, F568-3, F574-2, F583-4, NGC2955, NGC4068, NGC4389, NGC6789, NGC7793, UGC00191, UGC00634, UGC00891, UGC02023, UGC02455, UGC04483, UGC05414, UGC05750, UGC05764, UGC05829, UGC05918, UGC05999, UGC07089, UGC07232, UGC07323, UGC07559, UGC07577, UGC07608, UGC07866, UGC08837, UGC11557, UGC11820, UGC12732, UGCA281.
- The largest σ_S of this subgroup is 195.2 km/s.

**Gastaldello 07 groups, table 4 (16 rows, unreliable data).**
- NFW with parameters c_Δ and r_Δ (r_s = r_Δ/c_Δ), normalised so that M_NFW(<r_Δ) = M_Δ. r_Δ is taken as it is (H0 = 70, no conversion).
- f_gas,Δ is read in column 7, in the order of the file.
- Internal consistency check (information): Δ·ρ_c(H0 = 70)·(4/3)π r_Δ³ / M_Δ lies between 0.925 and 0.996. The triplets (Δ, r_Δ, M_Δ) are therefore consistent with each other.

**X-COP clusters (12).** NFW with M200 = MHSE200, c200 and R200 taken from the file, as in 809b-V. The Jeans equation is evaluated on [10 kpc; R500].

**Law.**
- g_N = 2B(y − D) is inverted by root finding (brentq), then g = B(2y − D), with D = y/(√(1+9y²) + 3y), B = 6 a0 and a0 = 1.132e-10 m/s².
- Check of the regimes:
  - for g_N = 1e-12, we get g = 1.127e-11, i.e. ≈ √(a0 g_N) within 6 % (deep regime);
  - for g_N = 1e-8, we get g − g_N = 1.131e-10 ≈ a0.

**Jeans.**
- Isotropic computation, with the total NFW both as tracer and as potential.
- σ² = (1/ρ) ∫_r^{100 r_Δ} ρ G M / r'² dr'. The NFW is extended without truncation and the edge is set at 100 r_Δ, with r_Δ = R200 for the clusters.
- Moving the bound from 100 r_Δ to 10⁴ r_Δ does not change σ_J(10 kpc) of NGC2563 to within 10⁻³ km/s.

## 2. “Frozen required” check (groups)

Method:
- M_b = f_gas,Δ M_Δ + 1.0 L_K;
- g = glaw(G M_b / r_Δ²);
- M_MOND = g r_Δ² / G;
- the group requires the frozen phase if M_MOND/M_Δ < 0.8.

| group | Δ | M_Δ [1e13] | M_b [1e13] | g_N/a0 | M_MOND [1e13] | M_MOND/M_Δ | frozen required |
|---|---|---|---|---|---|---|---|
| NGC5044 | 1250 | 1.85 | 0.149 | 0.021 | 1.120 | 0.605 | yes |
| NGC1550 | 2500 | 1.42 | 0.123 | 0.033 | 0.758 | 0.534 | yes |
| NGC2563 | 2500 | 0.92 | 0.058 | 0.021 | 0.438 | 0.476 | yes |
| A262 | 2500 | 3.59 | 0.300 | 0.043 | 1.630 | 0.454 | yes |
| NGC533 | 1250 | 1.30 | 0.148 | 0.027 | 1.004 | 0.772 | yes |
| MKW4 | 1250 | 3.21 | 0.354 | 0.035 | 2.117 | 0.660 | yes |
| IC1860 | 1250 | 2.36 | 0.200 | 0.024 | 1.410 | 0.597 | yes |
| **NGC5129** | 1250 | 0.84 | 0.108 | 0.026 | 0.737 | **0.877** | **no → excluded** |
| NGC4325 | 2500 | 1.32 | 0.089 | 0.025 | 0.616 | 0.467 | yes |
| ESO5520200 | 1250 | 5.51 | 0.418 | 0.029 | 2.723 | 0.494 | yes |
| AWM4 | 1250 | 7.38 | 0.555 | 0.032 | 3.471 | 0.470 | yes |
| ESO3060170 | 2500 | 5.97 | 0.416 | 0.044 | 2.256 | 0.378 | yes |
| **RGH80** | 500 | 1.85 | 0.338 | 0.026 | 2.294 | **1.240** | **no → excluded** |
| MS0116 | 1250 | 4.92 | 0.255 | 0.019 | 2.002 | 0.407 | yes |
| A2717 | 500 | 10.68 | 1.186 | 0.029 | 7.718 | 0.723 | yes |
| RXJ1159 | 500 | 6.13 | 0.612 | 0.022 | 4.502 | 0.734 | yes |

**F_g has 14 groups; NGC5129 and RGH80 are excluded.**

RGH80 has f_gas = 0.154, an atypical value. It may come from reading the columns in order, which was flagged as unreliable.

## 3. σ_J(r) of the frozen objects (NFW only) and σ*_F

Minimum of σ_J(r) over [10 kpc; R], in km/s:

| group (R = r_Δ) | σ_J(10 kpc) | min (r_min) | σ_J(R) |
|---|---|---|---|
| NGC5044 | 293.7 | 293.7 (10) | 302.1 |
| NGC1550 | 333.9 | 305.7 (r_Δ = 215) | 305.7 |
| **NGC2563** | 255.0 | **255.0 (10)** | 282.2 |
| A262 | 351.8 | 351.8 (10) | 451.0 |
| NGC533 | 307.0 | 259.2 (r_Δ = 262) | 259.2 |
| MKW4 | 354.4 | 354.4 (10) | 360.0 |
| IC1860 | 298.7 | 298.7 (10) | 333.5 |
| NGC4325 | 291.5 | 291.5 (10) | 313.2 |
| ESO5520200 | 346.0 | 346.0 (10) | 455.0 |
| AWM4 | 392.9 | 392.9 (10) | 491.7 |
| ESO3060170 | 402.2 | 402.2 (10) | 536.7 |
| MS0116 | 317.7 | 317.7 (10) | 451.2 |
| A2717 | 341.8 | 341.8 (10) | 478.7 |
| RXJ1159 | 375.2 | 375.2 (10) | 379.1 |

For the clusters, the minimum is always reached at 10 kpc:

| cluster | A1644 | A1795 | A2029 | A2142 | A2255 | A2319 | A3158 | A3266 | A644 | A85 | RXC1825 | ZW1215 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| σ_J(10 kpc) | 320.8 | 483.9 | 541.2 | 493.0 | 349.0 | 550.5 | 402.6 | 425.7 | 550.8 | 449.0 | 420.6 | 419.0 |

- **σ*_F = 254.96 km/s**, reached by NGC2563 at r = 10 kpc.
- The lowest frozen objects are NGC2563 (255.0), NGC533 (259.2), NGC4325 (291.5), NGC5044 (293.7), IC1860 (298.7) and NGC1550 (305.7).
- The lowest cluster is A1644 (320.8).

## 4. Criterion and verdict

- Comparison threshold: σ*_F × 10^(−0.02) = 243.48 km/s.
- **N_S,ok = 175 / 175, hence ≥ 158: point 3 is met.**
- The 6 largest σ_S, those that set the margin, are:
  - UGC02487: 234.76;
  - ESO563-G021: 222.46;
  - NGC5985: 207.61;
  - UGC02885: 204.71;
  - UGC11914: 203.72;
  - NGC2841: 201.38.
- Gap between σ*_F and the largest σ_S: log10(254.96/234.76) = 0.036 dex, against 0.020 dex required.

The protocol asks for the following quantities only if point 3 fails; they are given for information.
- The 158th σ_S is that of UGC09133 (160.37 km/s), hence σ* = 167.93 km/s.
- Galaxies of ranks 156 to 161: NGC0801 (155.63), NGC3953 (156.13), UGC09133 (160.37), UGC12506 (165.46), NGC7331 (169.00), NGC3992 (170.41).
- Radii r_s (largest r in ]0; R] where σ_J < σ*):
  - groups: from 0.68 to 1.97 kpc (NGC2563: 1.97);
  - clusters: from 0.38 to 1.82 kpc (A1644: 1.82).
- Hence N_a = 0 and N_g = 0.

### **VERDICT (main convention, NFW only): PASSES**

All frozen objects stay above the threshold outside the 10 kpc core. The 175 SPARC galaxies are below σ*_F × 10^(−0.02).

**Fragility (information).** The margin is small, 0.016 dex beyond the requirement. It rests on a single group, NGC2563, evaluated at the 10 kpc bound, and on a single galaxy, UGC02487.

The excluded group NGC5129 would have min σ_J = 226.8 km/s if it were included. Since 226.8 × 10^(−0.02) = 216.6 km/s, UGC02487 and ESO563-G021 would go above the threshold. We would then have N_S,ok = 173, which is still ≥ 158: the verdict does not change.

## 5. Variant (information): central galaxy

- Model: Hernquist of mass M* = 1.0 L_K and parameter a = 5 kpc, added to the potential. The tracer remains the NFW.
- σ_J(10 kpc) rises by 30 to 100 km/s.
- σ*_F becomes 264.1 km/s (NGC533, at r = r_Δ). The minimum of NGC2563 rises to 285.1 km/s.
- N_S,ok = 175 and N_g = 0, with r_s ≤ 0.24 kpc.
- **Variant: PASSES.**
- The clusters are kept as NFW only (see departure 3 below).

## 6. Departures declared “outside the protocol” and interpretations

1. **Edge of the Jeans integral.** “Extended without truncation up to 100 r_Δ” is read as σ(100 r_Δ) = 0, with r_Δ = R200 for the clusters. The effect is nil compared with the computation to infinity.
2. **Search for r_s.** It covers ]0.01 kpc; R]. These values are given for information, since point 3 is met.
3. **Central-galaxy variant.** The X-COP file does not give L_K for the central galaxies of the clusters. The variant is therefore applied to the groups only, and its σ*_F combines groups with Hernquist and clusters with NFW only. No mass was invented.
4. **“The 6 galaxies that set the thresholds”.** The instruction is ambiguous. I gave both the 6 largest σ_S, which set the margin on σ*_F, and ranks 156 to 161, around the 158th that sets σ*.
5. **Correction during the work.** In a first run, an attribute name clash (`rs`) overwrote the NFW scale radius after the computation of r_s. σ*_F and N_S,ok were not affected, since they are computed before, but the variant and the figure were wrong. The defect is fixed and all results above come from the corrected run.
6. **Constants.** G = 6.67430e-11, M☉ = 1.98892e30 kg, kpc = 3.085677581e19 m.

## 7. Figure

`V/sigma_J_809V_c.png`:
- **left panel:** σ_J(r) of the 14 groups of F_g (blue, NFW only as solid line, variant dotted) and of the 12 clusters (orange). The dots mark the minimum on [10 kpc; R]. The shaded zone is the core < 10 kpc. σ*_F (dashes) and σ* (dots) are also drawn;
- **right panel:** histogram of the 175 σ_S, with the same axes.

## Short summary

- **“Frozen required” check:** 14 groups out of 16 require the frozen phase; NGC5129 (0.88) and RGH80 (1.24) are excluded.
- **σ*_F = 255.0 km/s**, set by NGC2563 at 10 kpc. The lowest cluster is A1644, at 320.8 km/s.
- **N_S,ok = 175 ≥ 158, verdict PASSES.** The margin is 0.036 dex against the 0.020 required, and rests on UGC02487 (σ_S = 234.8 km/s).
- **Central-galaxy variant:** σ*_F = 264.1 km/s, PASSES.
- The conclusion remains fragile: it hinges on a single group taken at the 10 kpc bound and on unreliable group data.
