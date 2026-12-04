# Protocol 795 — Independent recomputation of RC100 (written before any computation, 1 Dec. 2026)

Aim: move from Ca to C the result of the paper (§ Comparisons, “High-redshift galaxies”):
median missing-mass fraction at the effective radius, 0.32 predicted by the law in the soft phase, 0.29 observed.

## Data (untrusted by principle)
`data/astro/content/09_rc100/rc100_table3_transcribed.csv`
This is table 3 of Nestor Shachar et al. 2023 (ApJ 944, 78), transcribed by hand.
Columns used: Re (kpc), Vc (km/s), fDM, efDM.
Check 0: 100 rows; 0 < fDM < 1, or fDM ≤ 0 flagged; Re > 0; Vc > 0; efDM > 0. Any anomaly is declared, and no row is removed.

## Method (fixed)
- g_obs = Vc² / Re (spherical geometry). SI units: kpc = 3.0857×10¹⁹ m.
- Law: g_N = 2B(y − D(y)), g = B(2y − D(y)), D(y) = y(√(1+9y²) − 3y), B = 6 a0, a0 = 1.132×10⁻¹⁰ m s⁻².
- For each galaxy, solve g(y) = g_obs (g is increasing in y), then g_N = g_N(y) and f_S = 1 − g_N/g_obs.
- Normalised residual: r = (fDM − f_S)/efDM.
- χ²_ν = Σ r² / 100.

## Quantities to produce
1. Median of f_S. 2. Median of fDM. 3. Median of r. 4. χ²_ν. 5. Numbers of galaxies with r > 2 and r < −2.

## Criteria (fixed before computation)
- **R1 (reproduction of the paper)**: median f_S = 0.32 ± 0.01 and median fDM = 0.29 ± 0.01.
- **R2 (reproduction of study 763)**: median r = −0.05 ± 0.03; χ²_ν = 2.37 ± 0.05; 13 above and 16 below, within ±1.
- **R3 (E/V agreement)**: E–V gap < 10⁻³ on each quantity 1 to 4, and strict equality on quantity 5.

If R1 and R3 are satisfied, the paper goes back to C. If R1 fails, the number of the paper is corrected according to E = V.
Departures from R2 are declared without changing the criteria. Any additional analysis is declared “outside the protocol”.
