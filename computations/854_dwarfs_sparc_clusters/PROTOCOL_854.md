# PROTOCOL 854 — Is birth through a dense cluster (F2″) compatible with the SPARC dwarfs? (written before computation, 2 Dec. 2026)

Study, without modification of the action.

## Question
Under F2″, a galaxy enters the soft phase only if it has formed, at some point, a region of ≥ 1e5 M☉ within ~1 pc (831), i.e. a massive star cluster. The SPARC galaxies follow the law: almost all of them must be soft.

## Two estimators of P(birth | M*)
- **A, lower bound (survival): present globular-cluster occupation.** Logistic with slope k = 0.92 per dex, with 50 % at log M* = 7.0 (Berek et al. 2023) and ~80 % at 10^8.5 (ELVES II).
- **B, probability of ever having formed a cluster ≥ 1e5 M☉.** Sampling of the cluster mass function, dN/dM ∝ M⁻², from 1e2 to 1e7 M☉, with a cluster formation efficiency Γ = 0.1 (standard value, assumed):
  - N(> 1e5) = Γ M* (1e-5 − 1e-7)/ln(1e5);
  - P = 1 − e^{−N}.
  - Variants Γ = 0.05 and 0.2.

SPARC M* = 0.5 L[3.6]. Classical dwarfs: M* from Read et al. 2019.

## Criteria
- **S1 (SPARC)**: expected fraction of galaxies born soft ≥ 0.90 (estimator B, Γ = 0.1).
- **S2 (dwarfs)**: P(birth) ≤ 0.2 for Draco, UMi, Sextans and Leo II, and ≥ 0.8 for Fornax (B, Γ = 0.1).
- **Verdicts.** BIRTH-OK if S1 and S2; PARTIAL if one of the two; NO otherwise.
- Estimator A is given for information: a lower bound, since clusters may have been destroyed.
