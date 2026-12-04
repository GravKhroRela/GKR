# Protocol 839 — Soft phase bounded by the crossing of the layers (splashback radius)

Written on 2 Dec. 2026, before any computation. The criteria do not change afterwards.

## Hypothesis tested
The condensate is in the soft phase where its layers have crossed (multi-stream flow, σ_c > 0), inside the halo of a galaxy; it stays frozen where it is single-stream (linear field, cold outer accretion). The edge is the splashback radius R_sp. It is a local criterion without a constant. The distinction between galaxies and clusters (ρ/σ³ clause) is outside the scope of this study.

## Splashback radius (fixed)
More, Diemer & Kravtsov 2015: R_sp/R200m = 0.54 [1 + 0.53 Ω_m(z)] [1 + 1.36 exp(−Γ/3.04)], Γ = accretion rate. Main Γ = 1.5; variants Γ = 0.5 and 3. R200m with 200 ρ̄_m(z), converted from M200c through the NFW profile (Dutton–Macciò). Lenses at z = 0.22.

## Part A — Lensing (conventions and code of 838: projected ΔΣ, Sheth–Tormen two-halo term main and b = 0)
- Model **S**: soft phase up to R_w = R_sp, then frozen condensate with continuity of the flux.
- Data: D1 GAMA; D2 whole isolated KiDS; D3 KiDS bins.
- Contamination by satellites beyond R = 0.3 Mpc (Brouwer 2021, MICE): factor f_sat applied to the models. Readings: f_sat = 1 (none) and f_sat = 1.3 (published estimate).
- **Criterion A**: S admitted if χ²(S) − χ²(L) ≤ +10 on D1, and, with f_sat = 1.3, on whole D2 and whole D3 (main b ST). Also compare with L with f_sat = 1.3.

## Part B — Growth (837)
Seen from outside, a halo in the soft phase up to R_sp acts with the mass M_ph(<R_sp) instead of M_ΛCDM(<R_sp) = M_b + M_NFW(<R_sp). Compute ε(M) = M_ph(R_sp)/M_ΛCDM(R_sp) − 1 for galaxy haloes from 10^10.5 to 10^13 M☉, then the mass-weighted mean ε̄ = ∫ n_ST M F(M) ε dM / ρ̄_m, with F(M) = fraction of M200 within R_sp.
- **Criterion B**: |ε̄| ≤ 0.07 (tolerance of 837).

## Part C — Galaxies (SPARC)
Fraction of the SPARC points measured inside R_sp (Moster halo). **Criterion C**: ≥ 99 %.

## Verdicts
- **SB-YES**: A, B and C hold. The physical edge of the soft phase is the crossing of the layers.
- **SB-PARTIAL**: A holds only with f_sat = 1.3, or B holds only for part of the masses. The report specifies.
- **SB-NO**: A or B violated in all readings.

## Method
E computes (`E/e_839.py`). V redoes everything independently from this protocol and protocol 838, reusing its own V code of 838, without reading any E/. Python 3 -I -B, numpy/scipy.
