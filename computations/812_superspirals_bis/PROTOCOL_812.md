# Protocol 812 — Super-spirals, clean redo of 810 (“810bis”)

Written on 1 December 2026, before any computation. The criteria no longer change; any departure will be declared “outside the protocol”.

**Object.** The threshold σ* of 809c predicts that rotating discs with V_flat > 344.3 km/s are in the frozen phase. The test: are the objects above the threshold (H) better described by the frozen phase than by the law, and the objects below the threshold (L) by the law?

**Author's decision rule (1 Dec.).** Verdict SUPPORTED: the 811 term is accepted and step 3 is started. Any other verdict: σ* is abandoned and the discussion on “memory of history” is opened.

**Honesty statement.**
- The results of 810 are known. With point-like baryons and the asymptote, the law under-predicts the H objects by 0.09 to 0.21 dex, and the frozen phase (Moster) over-predicts them.
- The criteria below were written knowing these numbers. They are symmetric and were not tuned to produce a given verdict.
- **Low power.** There are only 3 H objects. The authors call the decompositions of two of them (NGC5635 and UGC12591) “extremely uncertain”, and UGC12811 is only 1.6 km/s above the threshold. Even a SUPPORTED verdict would be only a weak hint.

## 1. Data

**Check (done before this protocol).** `untrusted/web/diteodoro23_tables.csv` was compared with a second independent extraction of tables 1 and 3 (ar5iv), copied into `812/data/diteodoro23_ar5iv_2nd_extraction.csv`. Result: 120 values compared, **0 differences**. Status: consistent, but still unreliable on principle (two extractions of the same HTML text). The second extraction adds j*, log c and the bulge flag.

**Masses**
- M_gas = 10^logMgas, factor 1.36 included.
- Three conventions for the stellar M/L:
  - **M1 (main)**: logMs_dec, masses from the decomposition of table 3;
  - **M2**: logMs_W1, with Υ_W1 = 0.6 (table 1);
  - **M3**: logMs_W1 + log(0.9/0.6) = +0.176 dex, i.e. Υ_W1 = 0.9, top of the authors' range of about 40 %.

**Geometry (P)**
- **R_d = j* / (2 V_flat)**. This is the relation for an exponential disc with a flat curve. Variant **R×1.4**, motivated by the only object shared with SPARC: for UGC02885, R_disk(SPARC), scaled to D = 71 Mpc, is 10.0 kpc, against 7.3 kpc for j*/(2V).
- **Stellar disc**: thin exponential disc (Freeman), of mass M*(1 − B/T).
- **Gas**: thin exponential disc, of scale length 2R_d.
- **Bulge**: Hernquist of radius a = 0.1 R_d, only for the 5 objects flagged “bulge” (NGC1167, NGC1324, NGC2713, NGC5635, UGC08179).
  - Main: B/T = 0.2.
  - Variants: B/T = 0 and 0.4.
- V_bar²(r) = V_d² + V_g² + V_b² in the plane.

## 2. Threshold (unchanged since 809c and 810)

- V_thr = 243.5 × √2 = 344.3 km/s.
- H objects: NGC5635, UGC12591, UGC12811. The other 12 are L.

## 3. Predictions

**Comparison window (P).** V_pred = mean of V_c(r) over 41 evenly spaced radii r ∈ [4R_d; 8R_d]. This is the outer flat part, about 30 to 60 kpc.
- Window variants: [3; 6] R_d and [6; 12] R_d.

**Law (soft phase)**
- g_N(r) = V_bar²/r.
- Solve g_N = 2B(y − D(y)) for y, then g = B(2y − D) and V_c² = g·r.
- Constants: B = 6a0, a0 = 1.132e-10 m/s².
- Algebraic-law approximation in the mid-plane (P), as for SPARC in 801 and 809.

**Frozen phase**
- V_c² = V_bar² + f_c V_NFW², with f_c = 0.84 (807 convention).
- **Family M (Moster)**, no free parameter:
  - M200 obtained by inverting Moster 2013 at z = 0 for the M* of the convention;
  - c = 10^(0.905 − 0.101 log(M200 h / 10¹²)) (Dutton–Macciò 2014), h = 0.674;
  - R200 defined at 200 ρ_crit, with H0 = 67.4.
- **Family F (free, bounded by the baryon fraction)**:
  - log M200 ∈ [log(M_b/f_b); 15], with f_b = 0.157;
  - c fixed on Dutton–Macciò.
  - We look for the M200 that gives V_pred = V_flat. Three outcomes: “capable” (solution in the interval), “too slow” (even M200 = 10¹⁵ is not enough), “too fast” (even the f_b bound over-predicts).

**Uncertainties**
- Law: σ_L = √[(eV/(V ln10))² + (¼ · M*/M_b)²(elogMs² + 0.1²)] (formula of 810).
- Frozen, family M: σ_F = √(σ_L² + 0.10²). The 0.10 dex term represents the scatter of M_h at fixed M*, taken as 0.3 dex, with V ∝ M_h^(1/3).
- Residuals: Δ_L = log(V_flat / V_law) and Δ_F = log(V_flat / V_F,M).

## 4. Per-object classification (main convention: M1, R×1, B/T = 0.2, window [4; 8])

- Law OK if |Δ_L| ≤ 2σ_L.
- Frozen OK if |Δ_F| ≤ 2σ_F.
- **H “passes as frozen”**: frozen OK, family F capable, and |Δ_F|/σ_F < |Δ_L|/σ_L.
- **H “described by the law”**: law OK and |Δ_L|/σ_L < |Δ_F|/σ_F.
- **L “described by the law”**: law OK and |Δ_L|/σ_L < |Δ_F|/σ_F.

## 5. Tests and verdicts (main convention)

- **T1 (law below the threshold).** Mean of Δ_L over the L objects, weighted by 1/σ_L². Met if |mean| < 2 errors or |mean| < 0.05 dex.
- **T2.** Number of H objects that “pass as frozen”.
- **T3.** Number of L objects “described by the law”.

| Verdict | Condition |
|---|---|
| **SUPPORTED** | T2 ≥ 2/3, T1 met and T3 ≥ 9/12 |
| **REFUTED** | At least 2 H objects are “described by the law” |
| **NOT SUPPORTED** | All other cases (the reason is given) |

**Robustness.** The verdict is recomputed for M2, M3, R×1.4, B/T ∈ {0; 0.4} and the two other windows, changing one factor at a time. If the main verdict is SUPPORTED but changes in at least one variant, it is labelled **FRAGILE SUPPORTED**. For the author's rule, a FRAGILE SUPPORTED remains a SUPPORTED; it will be flagged.

**Chain check (information, no effect on the verdict).** Family F, fitted to V_flat in M1, must recover the log M_h of table 3 within 2σ (elogMh) for at least 12 objects out of 15. If not, the baryon-and-window chain is declared suspect and the verdict is marked “with reservation”.

**Information (no effect on the verdict)**
- Verdict recomputed excluding NGC5635 and UGC12591.
- Δ_L as a function of V_flat: slope and jump at the threshold.

## 6. Organisation

- **E**: `812_superspirals_bis/E/`. **V**: `812_superspirals_bis/V/`, an independent agent that does not read E.
- `python3 -I -B`, numpy and scipy. Nothing in /tmp, no kill.
- Constants: G = 6.674e-11 SI, M☉ = 1.989e30 kg, kpc = 3.0857e19 m.
