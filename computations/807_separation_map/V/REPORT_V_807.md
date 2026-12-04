# Study 807 — Report of checker V (independent derivation)

1 December 2026. I worked only in `807_separation_map/V/` and read nothing in `E/`.
Files: `map807.py` (full computation), `calib.py` (choice of ΔP_pol), `results_V.txt` (raw output), `points_V.npz`, `plane_gb_pc_807V.png` (figure).

## 1. ΔP_pol derived from the law, and calibration

The law gives g_D = g − g_N = B·D(y). I tried two definitions.
- **(a)** ΔP_pol = ∫₀^{g_b} g_D dg_N, taking g_b = g_N.
- **(b)** ∫₀^{g} g_D dg_T.

Only (a) passes the calibration. (b) gives ratios between 0.84 and 0.99, which is rejected.

The closed form of (a) is:
ΔP_pol = 2B² [ ((1+9y²)^{3/2} − 1)/27 − y³ − D²/2 ], with g_N(y) = g_b.
It can also be written 2B²[G(y) − D²/2], where G = ∫D dy. The gap between this closed form and a numerical quadrature is below 1e-8. E_eff(1; g_b, g_c*) equals 0 to machine precision.

| g_b/a0 | expected | V | gap |
|---|---|---|---|
| 1e-3 | 0.177 | 0.1773 | +0.19 % |
| 0.01 | 0.284 | 0.2842 | +0.07 % |
| 0.1 | 0.430 | 0.4295 | −0.12 % |
| 1 | 0.614 | 0.6140 | +0.01 % |
| 10 | 0.854 | 0.8543 | +0.03 % |
| 100 | 0.979 | 0.9793 | +0.03 % |

Analytic check in the deep-MOND regime. We have g_D² = a0 g_N, hence ΔP = (2/3) g_D³/a0, so g_c*/g_D → √(4g_D/3a0). The ratio does converge to this limit when g_b → 0.

## 2. Data

- **Galaxies.** All 175 SPARC galaxies are used, without a cut on Q (a Q < 3 variant is given for information). The MRT has 19 fields, L = field 8 × 1e9 Lsun and M* = 0.5 L. M200 is obtained by inverting Moster 2013 numerically, and c comes from Dutton–Macciò 200c. ρ_crit is computed with H0 = 67.4.
- **Clusters.** The 12 X-COP clusters give 24 points. The masses used are the M_HSE.

### Results

- **G1.** At the R_last points, g_b/a0 ranges from 7e-3 to 1.08 and p_c/a0 from 0.046 to 1.0. y ranges from 1.05 to 10.7, with a median of 2.10.
- **Galaxies above the threshold.** All 175 galaxies have y > 1 in G1. At κ = 0 and under the enclosed-mass convention, no galaxy is below the threshold g_c*.
- **Clusters.** g_b/a0 ranges from 0.034 to 0.100 and p_c/a0 from 0.21 to 0.45. y ranges from 2.26 to 5.11; no cluster has y < 1.

## 3. Criteria

### S1 — ambiguity of definition, decisive for the verdict

The text of the protocol declares a galaxy incompatible if there is a cluster A such that g_b(G) ≥ g_b(A) and p_c(G) ≥ p_c(A).

For a rule “soft ⇔ p_c < F(g_b)” with F non-decreasing, the logical obstruction is different. It requires g_b(G) **≤** g_b(A) and p_c(G) ≥ p_c(A), since one would then have F(g_bG) ≤ F(g_bA) ≤ p_c(A) ≤ p_c(G).

With the inequality of the text (≥), no contradiction arises: F can rise between g_b(A) and g_b(G). I therefore give both computations.
- **S1-text** applies the protocol literally.
- **S1-logic** is outside the protocol and declared as such.

For S1-logic, I checked that the bound is reached simultaneously. The rule F(g) = min{p_c(A) : g_b(A) ≥ g} is non-decreasing, freezes the 24 cluster points and makes all compatible galaxies soft at the same time.

| Configuration | S1-text | S1-logic (outside the protocol) | S2 (edges at 0.2k dex) | S2 (edges shifted by 0.1 dex, info) |
|---|---|---|---|---|
| G1, main | **115** | **160** | 154 | 158 |
| G2 | 66 | 101 | 111 | 123 |
| C2-G1 | 157 | 172 | 170 | 171 |
| C2-G2 | 114 | 157 | 158 | 161 |

**Incompatible galaxies in S1-logic G1 (15):** NGC0801, NGC2841, NGC3992, NGC5033, NGC5055, NGC5907, NGC6674, UGC02487, UGC02885, UGC02953, UGC03205, UGC05253, UGC06787, UGC09133, UGCA281. These are massive spirals: at a g_b comparable to that of the clusters, their p_c exceeds that of the clusters.

**The 60 incompatible galaxies in S1-text** are almost all at g_b > g_b of the clusters, that is, to the right of the cluster cloud in the figure. In the monotone logic, they are false incompatibilities.

**Q < 3 subsample (163 galaxies, information):** 107 in S1-text and 149 in S1-logic.

### S3 — natural family p_c < k·g_c*

- k_min = 10.71 (reached by UGC02487) and k_max = 2.259 (reached by A2319 at R200).
- **Not separable**, since k_min > k_max.
- At k = k_max, 102 galaxies out of 175 are saved (58.3 %). In G2, only 24.6 % (k_min = 36.4). In C2, 92.0 % (k_min = 5.69).

### C2 — local field (information)

This convention is clearly more favourable: S1-text gives 157 in G1 and S1-logic 172. 83 galaxies have y > 1 in C2-G1.

### σ — information, no criterion

- Galaxies have σ = V_max,NFW/√2 between 29 and 508 km/s, with a median of 63 km/s. The maximum is UGC02487.
- Clusters have σ = √(G M200/2R200) between 877 and 1183 km/s.
- **σ fully separates the two populations**, with a gap of at least a factor of 1.7. No galaxy has σ above the minimum σ of the clusters.
- The “kinetic state” therefore separates where (g_b, p_c) is only partial or marginal.

## 4. Verdict (G1, main convention, thresholds unchanged)

- **According to the text of the protocol: N_sep = 115, i.e. PARTIAL** (88 < 115 < 158).
- According to the logical reading, outside the protocol: N_sep = 160, i.e. SEPARABLE, but only 2 objects above the threshold of 158. This verdict is not robust:
  - G2 gives 101 (PARTIAL);
  - S2 gives 154 (PARTIAL), or 158 if the bin edges are shifted;
  - S3 fails, with 58 % of the galaxies saved;
  - only C2 would make the result comfortable.

**In summary.** A local rule monotone in (g_b, p_c) can just barely separate the two populations at the R_last points. To do so it requires a strongly unnatural boundary F: a dip below the clusters at g_b ≈ 0.03–0.1 a0, then a rise up to p_c ≈ a0. It fails as soon as the most constraining point of the disc is taken (G2). The natural family k·g_c* does not separate. σ separates clearly.

**Recommendation: settle the inequality of S1 before concluding.** If the text (≥) is kept, the verdict is PARTIAL. If it is corrected (≤), the verdict is SEPARABLE by a narrow margin, and this point will have to be declared outside the protocol.

## 5. Declared choices and ambiguities

1. **ΔP_pol.** I kept ∫₀^{g_b} g_D dg_N, taking g_b = g_N. It is the only definition that passes the calibration.
2. **S1.** The direction of the inequality is discussed in §3. The official verdict follows the text.
3. **V_bar².** I used V_bar² = Vg|Vg| + 0.5 Vd|Vd| + 0.7 Vb|Vb|. One galaxy has g_b ≤ 0 at an inner point; this point is excluded from G2. No galaxy has g_b ≤ 0 at R_last.
4. **Masses.**
   - M200 from Moster and from Dutton–Macciò is interpreted as M200c.
   - ρ_crit is taken at z = 0.
   - The background ρ̄ is neglected, as the protocol provides.
   - G = 6.6743e-11, Msun = 1.98892e30 kg, kpc = 3.0857e19 m.
5. **Clusters.** M_HSE is used, not M_tot. f_* is 0.012 at R500 and 0.010 at R200. The σ of the clusters is computed with M_HSE200 and R200 taken from the file.
6. **σ of the galaxies.** I took the V_max of the total NFW, without the factor f_c, with x_max = 2.1626. With f_c, σ would be lower by a factor √0.84, which does not change the separation.
7. **S2 bins.** Their edges are at multiples of 0.2 in log10(g_b/a0). The 0.1 dex shift is given for information only.
8. **Figure.** It was made with matplotlib, used only for plotting; all computations are in numpy/scipy.
