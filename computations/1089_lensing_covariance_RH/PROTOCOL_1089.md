# Study 1089 — Weak lensing with the full covariance; choice of R_H

Protocol written on 9 December 2026 before any computation.

## Data
Brouwer et al. 2021 (KiDS-1000), isolated lenses, ESD(R) of the four stellar-mass bins (Fig. 3), R = 0.035–2.6 Mpc (h70), full covariance across bins and radii, bias corrections applied. Mean baryonic mass (stars + cold gas, B21): log M_gal = 10.14 / 10.57 / 10.78 / 10.96. B21 judge the isolation unreliable beyond 0.3 Mpc: ranges A (R < 0.3 Mpc) and B (0.3–1 Mpc).

## Models (point mass, 3D mass projected to ESD = Σbar(<R) − Σ(R))
1. Law alone (≈ MOND). 2. GKR, R_H = ∞: law up to r_ex = 228/309/490/939 kpc, then constant enclosed mass (variant: charge limited to R200, r_ex = 112/163/266/518 kpc). 3. GKR, R_H = 2.2 Mpc: g = g_law(g_b + Δ), Δ = G M_c,dom/(2 R_H²), r_ex = 193/263/371/550 kpc. No free parameter; variants ±0.1 dex on M_gal.

## Tests and criteria
T1 χ² with the full covariance per bin and in total (A, B, A+B). T2 Δχ²(finite − infinite). T3 large-scale instability of the note "Simplifications de la GKR v21.2": ω²/(4πGρ0) = κ_p H(k)² − 1, H = k²R_H²/(1 + k²R_H²). R_H = ∞ is retained if Δχ² ≥ −4 on A+B.

## Result
Below 0.3 Mpc the GKR matches the law alone (χ² 73–74 vs 74–75 for 28 points, E and V); the deficit of studies 1069–1070 lies beyond 0.3 Mpc, where isolation is unreliable. Δχ²(finite − infinite) on A+B = −0.8 (E) / −0.3 (V) at nominal mass, but −30 to +34 for ±0.1 dex: lensing is neutral. R_H = ∞ removes the instability (H = 1), whose critical wavelength 2πR_H√(q0/a0) ≈ 1.4–2.7 Mpc approaches the size of the largest domains for R_H = 2.2 Mpc. R_H = ∞ retained (provisional).

## Running
From the root: `python computations/1089_lensing_covariance_RH/E/e1089.py`; V: `python computations/1089_lensing_covariance_RH/V/v1089_chi2.py` (and `V/v1089_tests.py` for the projection checks).
