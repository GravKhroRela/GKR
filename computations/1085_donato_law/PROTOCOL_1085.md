# Study 1085 — The Donato relation from the law alone, with no added rule

Protocol written on 9 December 2026 before any computation on data (version 2; version 1, which assumed an imposed threshold g* ≈ a0/4 on the charge field, was dropped before any computation at the author's request: no threshold is added).

## 0. Analytic preliminaries (D, `E/a1085_burkert.py`)
Burkert profile, x = r/r0: M(<r0) = 1.598 ρ0 r0³; the halo field peaks at x = 0.963 with value 1.599 G ρ0 r0; central column Σ(0) = (π/2) ρ0 r0.
- Donato et al. 2009 (log ρ0r0 = 2.15 ± 0.2) ⇔ peak halo field ≈ 0.28 a0 (a0 = 1.132e-10 m/s²), in line with the maximal halo acceleration 0.2–0.4 a0 of Milgrom & Sanders 2005.
- Saturation of the rotors (ψ_ph → a0) would give ρ0r0 ≤ 508 Msun/pc².
- Milgrom 2009: MOND predicts Σ_M = a0/2πG as an upper limit and accumulation value; low-acceleration systems lie below.
- Expectation (I): ρ0r0 grows as √Σ_b at low surface density and saturates at high surface density.

## 1. Question
Does the law alone (charge at rest, ψ_ph from the rotor potential U1, no cohesion, no threshold), analysed as observers do, give the Donato relation — and above all, does it give what the SPARC data give with the same method?

## 2. Method (C)
- SPARC, 175 galaxies; main sample Q < 3, i ≥ 30°. Υ_disk = 0.5, Υ_bulge = 0.7 (variants ±0.1 dex). Spherical law (no disk correction).
- Law halo V_h² = V_law² − V_bar²; data halo V_h² = V_obs² − V_bar². Both receive the same Burkert fit (ρ0, r0 free, weights 1/(2 V_obs e_V)², same radii). Fits with r0 at a bound are flagged and set aside.
- Quantities: log ρ0r0, r0; regressions on log M_b (M_b = 0.5 L[3.6] + 1.33 M_HI), log Σ_eff, R_d; scatter; paired difference law − data.

## 3. Tests
T0a law alone; T0b data, same method; T0c paired difference law − data, by class (dwarfs V_flat < 100 km/s, LSB central disk surface brightness < 100 Lsun/pc², HSB); T1 r0 versus R_d.

## 4. Criteria (fixed before computing)
- YES: |median paired difference| ≤ 0.1 dex on log ρ0r0, and slopes in log M_b compatible at 2σ.
- PARTIAL: level or slope agree, not both.
- NO: median difference > 0.2 dex or incompatible slopes.
Central slopes (core or cusp) are not judged here.

## 5. Independent check
V was written by an independent agent that never read E/, with its own fitting code.

## Result (see paper, paragraph "Pente centrale")
YES at the standard SPARC mass-to-light ratios: law 2.28, data 2.28–2.30 (median log ρ0r0); paired difference +0.004 (E), −0.002 ± 0.026 (V); slopes in log M_b 0.19 (law) and 0.20 (data). PARTIAL robustness at ±0.1 dex on Υ (level shifts by ∓0.10–0.12 dex; slopes differ by 0.08, ≈ 3σ, at −0.1 dex).

## Running
From the repository root: `python computations/1085_donato_law/E/e1085_t0.py` (about 1 min) and `python computations/1085_donato_law/V/v1085_analysis.py`. Outputs: `E/e1085_t0.json`, `E/e1085_t0_galaxies.csv`, `V/v1085_results.json`, `V/v1085_summary.txt`, `V/v1085_mass_bins.txt`, `V/v1085_galaxies_*.csv`.
