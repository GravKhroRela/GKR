# Study 1087 — Rotor cohesion versus MOND, same method

Protocol written on 9 December 2026 before any computation.

## Question
Does rotor cohesion, (κ/2) λ |grad P|² with a single constant κ, fit the SPARC rotation curves better than the law alone (MOND to within 3.5 %), without degrading the dense galaxies and without moving the ρ0r0 level found in study 1085?

## Model
Spherical equilibrium of the charge at rest: h(p) − κ [p'' + 2p'/r − 2p/r²] = g_b(r), h(p) = U1'(p) − p, p(0) = 0, p = law at the outer boundary; total field g = g_b + p. κ = 0 gives the law back.

## Tests
SPARC, Q < 3, i ≥ 30°, Υ_disk free per galaxy (log-normal prior 0.5, 0.1 dex), Υ_bulge = 1.4 Υ_disk; same fit for κ = 0 and κ > 0.
T1 global κ grid; T2 κ free per galaxy and its correlations; T3 classic cores (DDO 154, DDO 168, IC 2574, NGC 3109, F568-3, NGC 7793); T4 HSB (tolerance +1 %); T5 ρ0r0 with the method of study 1085.

## Criteria (fixed beforehand)
YES: one global κ improves the total χ² significantly (bootstrap over galaxies), improves dwarfs/LSB, HSB ≤ +1 %, ρ0r0 within 0.1 dex of the data. PARTIAL: real gain but class-dependent κ (factor > 3) or ρ0r0 shifted by 0.1–0.2 dex. NO: no significant gain.

## Result
YES with reservations at κ = 0.1 kpc²: Δχ² = −1510 (E) / −1847 (V), negative in 99.6–99.9 % of bootstrap draws; dwarfs −11 to −14 %, HSB −0.2 to −0.4 %; ρ0r0 shifted by −0.01 dex. κ = 0.3 gives a slightly larger gain that is not significant (UGC 05764 degrades). Per-galaxy κ (0.04–4.8 kpc², 16–84 %) does not correlate with M_b, Σ_eff or R_d (V). Gain concentrated in five dwarfs. A robustness run with distance and inclination free (E/e1087c.py) is in progress.

## Running
From the root: `python computations/1087_cohesion_vs_mond/E/e1087.py` (≈ 5 min), then `E/e1087b.py`; V: `V/v1087_run.py` (≈ 20 min), then `V/v1087_analyse.py`, `V/v1087_extra.py`.
