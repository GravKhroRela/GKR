# Report of the independent checker (V) — study 812, super-spirals bis

Written on 1 December 2026. V read neither `812/E/` nor any other E/ folder or 810/V. Sources read: `PROTOCOL_812.md`, `data/diteodoro23_ar5iv_2nd_extraction.csv` and `807_separation_map/PROTOCOL_807.md`. The latter cites Moster 2013 without giving its parameters.

Files produced:
- `V/v812.py`: full computation;
- `V/raw_output_v812.md`: raw output, with the tables of the variants;
- `V/limits_v812.py` and `V/limits_output_v812.txt`: limiting cases and 401-radius test.

Execution: `python3 -I -B`, with numpy and scipy.

## 1. Implementation

**Baryons**
- Freeman stellar disc: V² = (2GM/R_d) y² [I0K0 − I1K1](y), with y = r/(2R_d) and M = M*(1 − B/T). The computation uses the scaled Bessel functions (i0e, k0e…).
- Gas: same formula, with mass 10^logMgas (factor 1.36 already included) and scale length 2R_d.
- Hernquist bulge: V² = G M_b r/(r + a)², with a = 0.1 R_d and M_b = (B/T) M*. It concerns only NGC1167, NGC1324, NGC2713, NGC5635 and UGC08179.
- R_d = 10^logjs / (2 V_flat), in kpc.

**Law**
- g_N = V_bar²/r. We solve g_N = 2B(y − D(y)) for y with brentq; the function y − D is strictly increasing, which was checked.
- g = B(2y − D) and V = √(g r), with B = 6a0 and a0 = 1.132e-10.

**Frozen phase**
- V² = V_bar² + 0.84 V_NFW².
- R200 is defined at 200 ρ_c, with H0 = 67.4, which gives ρ_c = 8.533e-27 kg/m³.
- c = 10^(0.905 − 0.101 log(M200 h/10¹²)).
- Family M: M200 obtained by inverting Moster 2013 (parameters of the statement).
- Family F: we look for the root of V_pred(M200) = V_flat on [log(M_b/0.157); 15]. The growth of V_pred with M200 was checked on a 60-point grid for each object.

**Window and residuals**
- V_pred is the mean of V_c over 41 evenly spaced radii in [4; 8] R_d.
- σ_L, σ_F, Δ_L and Δ_F are computed with the formulas of the protocol.

### Readings of the letter of the protocol (declared)

1. **Moster parameters.** PROTOCOL_807 does not give them. I used log M1 = 11.590, N = 0.0351, β = 1.376 and γ = 0.608. Masses are taken in M☉ without h correction, and M200 is identified with M200c.
2. **Uncertainty of M* (elogMs) in M2 and M3.** Table 3 gives no error for logMs_W1. I took 0.2 dex, the “typical error of table 1” given in the header of the data. In M1, I used elogMs_dec.
3. **Masses.** M_b = M* + M_gas, where M* includes the bulge. Family M uses the M* of the convention tested. The lower bound of family F uses the M_b of the convention tested.
4. **V_pred** is the mean of V, not of V².
5. **Classification of an H object** that is neither “passes as frozen” nor “described by the law”: it is labelled “none”. All inequalities are strict where the protocol writes “<”, and non-strict for “≤ 2σ”.
6. **Chain check.** An object whose family F is not “capable” would count as a failure. This case does not occur: the 15 objects are capable.
7. **Verdict without NGC5635 and UGC12591** (information). The condition “T2 ≥ 2/3” is read as the fraction T2/n_H ≥ 2/3, which requires 1/1. The REFUTED condition (“at least 2 H”) is applied as it is; it is therefore unreachable with a single H object.
8. **Threshold.** V_thr = 243.5√2 = 344.36 km/s. No object lies between 344.3 and 344.36, so this changes nothing.

## 2. Internal checks

| Check | Result |
|---|---|
| Freeman peak | r = 2.150 R_d, V_max = 0.62213 √(GM/R_d). Expected: about 2.15 R_d and 0.622. |
| Freeman compared with an independent Hankel integral (Σ̃(k) = Σ0 R_d²/(1 + k²R_d²)^{3/2}, integration with quad) | Relative deviations ≤ 4.4e-7 for r = 0.5 to 12 R_d |
| Freeman at 200 R_d | V²r/(GM) = 1.0001, i.e. the Keplerian limit |
| NFW, log M200 = 12 | R200 = 211.57 kpc. Mean density: 200.00 ρ_c. V200 = V(R200) = 142.60 km/s. V_max = 165.42 km/s at 2.1626 r_s, identical to the analytic value. c = 8.36. |
| Moster | Exact round trip. log M* = 11.2 → log M200 = 13.54; 10.9 → 12.78; 11.6 → 14.56. |
| Limits of the law | Weak regime: g → √(a0 g_N), with a factor 1.006 at g_N = 1e-14. Strong regime: g → g_N + a0 (exact to 1e-8). |
| Discretisation | With 401 radii instead of 41: identical verdict and classifications. z_F(UGC12811) goes from 1.9978 to 1.9982. |

## 3. Main convention: M1, R×1, B/T = 0.2, window [4; 8]

Units: velocities in km/s, R_d in kpc, masses in log M☉, residuals in dex.

| Object | V_flat | R_d | log M_b | V_law | V_F(M) | Δ_L | Δ_F | σ_L | σ_F | \|Δ_L\|/σ_L | \|Δ_F\|/σ_F | Group | Classification | Family F | log M200 required (F) | logMh table 3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NGC0338 | 234 | 5.49 | 11.251 | 271.1 | 355.3 | −0.064 | −0.181 | 0.050 | 0.112 | 1.28 | 1.62 | L | law | capable | 12.18 | 12.1 ± 0.3 |
| NGC1167 | 291 | 3.85 | 11.251 | 282.7 | 338.1 | +0.013 | −0.065 | 0.052 | 0.113 | 0.24 | 0.58 | L | law | capable | 12.88 | 12.7 ± 0.3 |
| NGC1324 | 261 | 6.06 | 11.241 | 263.6 | 359.3 | −0.004 | −0.139 | 0.046 | 0.110 | 0.09 | 1.26 | L | law | capable | 12.59 | 12.6 ± 0.4 |
| NGC2599 | 176 | 6.51 | 10.964 | 217.9 | 259.4 | −0.093 | −0.168 | 0.094 | 0.137 | 0.99 | 1.23 | L | law | capable | 11.88 | 11.7 ± 0.2 |
| NGC2713 | 276 | 9.08 | 11.521 | 307.1 | 528.7 | −0.046 | −0.282 | 0.053 | 0.113 | 0.88 | 2.49 | L | law | capable | 12.52 | 12.2 ± 0.3 |
| NGC2862 | 260 | 5.30 | 11.333 | 289.5 | 387.9 | −0.047 | −0.174 | 0.044 | 0.109 | 1.05 | 1.59 | L | law | capable | 12.36 | 12.4 ± 0.2 |
| NGC5440 | 303 | 5.22 | 11.279 | 277.9 | 354.9 | +0.038 | −0.069 | 0.046 | 0.110 | 0.81 | 0.62 | L | **no** | capable | 12.99 | 12.6 ± 0.1 |
| NGC5533 | 223 | 4.37 | 11.019 | 235.0 | 256.2 | −0.023 | −0.060 | 0.043 | 0.109 | 0.53 | 0.55 | L | law | capable | 12.33 | 12.2 ± 0.1 |
| NGC5635 | 354 | 4.79 | 11.241 | 271.5 | 345.7 | +0.115 | +0.010 | 0.039 | 0.107 | 2.95 | 0.10 | H | **passes as frozen** | capable | 13.63 | 13.4 ± 0.5 |
| NGC5790 | 292 | 7.83 | 11.527 | 316.7 | 509.2 | −0.035 | −0.242 | 0.052 | 0.113 | 0.68 | 2.14 | L | law | capable | 12.59 | 12.7 ± 0.3 |
| UGC02849 | 231 | 9.23 | 11.264 | 258.9 | 391.6 | −0.050 | −0.229 | 0.083 | 0.130 | 0.60 | 1.76 | L | law | capable | 12.34 | 12.3 ± 0.3 |
| UGC02885 | 278 | 7.33 | 11.297 | 270.1 | 376.7 | +0.013 | −0.132 | 0.051 | 0.112 | 0.25 | 1.17 | L | law | capable | 12.72 | 12.5 ± 0.2 |
| UGC08179 | 318 | 10.39 | 11.497 | 297.0 | 500.9 | +0.030 | −0.197 | 0.044 | 0.109 | 0.67 | 1.80 | L | law | capable | 12.92 | 12.6 ± 0.4 |
| UGC12591 | 450 | 7.17 | 11.611 | 341.1 | 542.6 | +0.120 | −0.081 | 0.057 | 0.115 | 2.11 | 0.71 | H | **passes as frozen** | capable | 13.87 | 14.0 ± 0.8 |
| UGC12811 | 346 | 9.77 | 11.621 | 330.1 | 593.3 | +0.020 | −0.234 | 0.061 | 0.117 | 0.33 | 2.00 (1.998) | H | **law** | capable | 13.01 | 12.8 ± 0.2 |

In the “Classification” column, “law” means “described by the law”.

Values of log M200 given by Moster (family M): 13.54 for log M* = 11.2; 12.78 for 10.9; 13.79 for 11.3; 14.05 for 11.4; 14.30 for 11.5; 14.56 for 11.6. The object-by-object values are in the raw output.

Family M always over-predicts the velocity: V_F(M) exceeds V_flat by 15 to 70 %, except for NGC5635. It is not rejected at 2σ for 13 objects out of 15, because σ_F ≈ 0.11 dex is wide. NGC5440, an L object, is not “described by the law”: the law is OK there (z_L = 0.81), but the frozen phase is slightly better (z_F = 0.62).

### Tests and main verdict

- **T1**: weighted mean of Δ_L over the 12 L objects = **−0.0149 ± 0.0147 dex**. We have |m| = 1.01 errors, and |m| < 0.05 dex. **T1 is met.**
- **T2 = 2/3.** NGC5635 and UGC12591 pass as frozen. UGC12811 is described by the law.
- **T3 = 11/12.** Only NGC5440 is an exception.
- H objects described by the law: 1. The REFUTED condition is not met.

**MAIN VERDICT: SUPPORTED.** It becomes **FRAGILE SUPPORTED** because of the robustness, see section 4.

Internal fragilities to flag:
- T2 = 2/3 rests only on the two objects whose decompositions the authors judge “extremely uncertain”.
- For UGC12591, z_L = 2.11: the law fails there only barely.
- For UGC12811, z_F = 1.998: the frozen phase is OK there to within 0.002σ. This point does not change its classification, since z_L is much lower than z_F.

## 4. Robustness (one factor at a time)

| Variant | T1 (mean ± error) | T2 | T3 | H described by the law | Verdict |
|---|---|---|---|---|---|
| Main | −0.0149 ± 0.0147 (ok) | 2/3 | 11/12 | 1 | SUPPORTED |
| M2 (Υ = 0.6) | −0.0115 ± 0.0181 (ok) | 2/3 | 11/12 | 1 | SUPPORTED |
| **M3 (Υ = 0.9)** | **−0.0615 ± 0.0187 (fails, 3.3 errors and > 0.05)** | **1/3** | 11/12 | **2** (UGC12591 and UGC12811) | **REFUTED** |
| R×1.4 | +0.0005 ± 0.0147 (ok) | 2/3 | 11/12 | 1 | SUPPORTED |
| B/T = 0 | −0.0164 ± 0.0147 (ok) | 2/3 | 11/12 | 1 | SUPPORTED |
| B/T = 0.4 | −0.0133 ± 0.0147 (ok) | 2/3 | 11/12 | 1 | SUPPORTED |
| Window [3; 6] | −0.0293 ± 0.0147 (ok) | 2/3 | 9/12 (borderline) | 1 | SUPPORTED |
| Window [6; 12] | +0.0078 ± 0.0147 (ok) | 2/3 | 10/12 | 1 | SUPPORTED |

The verdict changes in one variant, M3, where it becomes REFUTED. According to the protocol, the main verdict is therefore a **FRAGILE SUPPORTED**. For the author's rule, it counts as SUPPORTED, but it must be flagged.

In M3, M* increases by 0.176 dex. Δ_L(UGC12591) then drops to +0.030 (z_L = 0.42) and the law describes this object. NGC5635 still passes as frozen. Moreover, T1 fails in M3, because the law over-predicts the L objects by 0.06 dex.

## 5. Chain check (family F in M1, compared with logMh of table 3 within 2σ)

**14/15, for a threshold of 12.** The baryons + window chain is not suspect, and the verdict is not “with reservation”.

The only failure is NGC5440: required log M200 = 12.99, against 12.6 ± 0.1, i.e. 3.9σ. The 15 objects are “capable”. The log M200 required by family F is on average about 0.1 to 0.2 dex above the values of table 3; this is consistent with f_c = 0.84 and a halo definition that is not necessarily the same.

## 6. Information (no effect on the verdict)

- **Without NGC5635 and UGC12591**: T1 unchanged (−0.0149 ± 0.0147), T3 = 11/12. The only remaining H object, UGC12811, is described by the law, so T2 = 0/1. Result: **NOT SUPPORTED**. REFUTED is unreachable with a single H object (reading 7).
- **Δ_L as a function of V_flat (15 objects, M1)**:
  - weighted slope: **+0.089 ± 0.023 dex per 100 km/s**, with χ² = 5.1 for 13 degrees of freedom; unweighted slope: +0.083;
  - slope over the L objects only: +0.079 ± 0.044.
- **Jump at the threshold**:
  - weighted means: H = +0.096 ± 0.029 and L = −0.015 ± 0.015, hence **H − L = +0.111 ± 0.032 dex**;
  - with a “slope + step” model, the step is only **+0.039 ± 0.051 dex**, compatible with zero, and the slope is +0.067 ± 0.037.
  - Reading: the offset of the H objects is explained just as well by a continuous drift of Δ_L with V_flat as by a discontinuity at the threshold. The data cannot tell the two apart.

## 7. Summary

- Main verdict (M1, R×1, B/T = 0.2, window [4; 8]): **SUPPORTED**, with T1 = −0.0149 ± 0.0147 dex (met), T2 = 2/3 and T3 = 11/12.
- Robustness: SUPPORTED in 6 variants out of 7. **M3 gives REFUTED** (T1 fails, T2 = 1/3, 2 H objects described by the law). Hence a **FRAGILE SUPPORTED**.
- Chain check: 14/15, so no reservation.
- The SUPPORTED rests entirely on NGC5635 and UGC12591, the two “extremely uncertain” decompositions. Without them, the verdict is NOT SUPPORTED.
- The step at the threshold is not significant once the continuous slope is taken into account: +0.04 ± 0.05 dex.
