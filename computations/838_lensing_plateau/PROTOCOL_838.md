# Protocol 838 — Is the lensing plateau beyond R200 required?

Written on 2 Dec. 2026, before any computation. The criteria do not change afterwards.

## Question
Study 837 requires limiting the soft phase to virialised haloes. Does weak lensing around isolated galaxies allow this, once the profile is computed properly (projected ΔΣ) and the two-halo term is included? The GAMA data (spectroscopic redshifts, isolation reliable beyond 0.3 Mpc according to Brouwer et al. 2021) are the main judge.

## Data (unreliable on principle; `untrusted/.../brouwer/`)
- **D1 (main): isolated GAMA**, `Fig-4-C1_RAR-GAMA-isolated_Nobins.txt` + covariance (15 g_bar bins).
- **D2: isolated KiDS-bright**, `Fig-4-5-C1_RAR-KiDS-isolated_Nobins.txt` + covariance, whole and limited to g_bar ≥ 7.56e-14 m/s² (R ≤ 0.3 Mpc for the mean mass).
- **D3: KiDS in four mass bins**, fig. 3 (radii), as in 817 and 835.
- Conversion of the data: ESD corrected for the bias (bias column); covariance corrected likewise. h70 units kept (h70 ≈ 0.963, declared).

## Model galaxy
- D1 and D2: mean baryonic mass log M_gal = 10.69 (Brouwer 2021, isolated KiDS-bright sample, normalised on GAMA); variants ±0.2 dex. Radius of each bin: R = √(G M_gal / g_bar). Lenses at z = 0.22.
- D3: M_gal = 1.3 M_* at the bin centres (817 convention).
- Halo: Moster (M_* = M_gal/1.3), Dutton–Macciò concentration, R200 on ρ_crit(0).

## Models (3D enclosed mass M(r), then ΔΣ projected out to 20 Mpc, compared with the data through g = 4G·ΔΣ, the authors' conversion)
- **L**: law everywhere, M(r) = g_law(G M_gal/r²) r²/G.
- **H1**: soft phase up to R_w = R200, then frozen condensate: M = M_ph(R_w) + M_NFW(r) − M_NFW(R_w).
- **H2**: same with R_w = 2 R200.
- **Λ**: ΛCDM, M = M_gal + M_NFW(r).
- **Two-halo term**, added to all models: ΔΣ_2h = b ρ̄_m [w̄(<R) − w(R)], with w(R) = 2∫₀^{100 Mpc} ξ_lin(√(R² + π²)) dπ, ξ_lin from the BBKS spectrum (σ8 = 0.811) at z = 0.22. Main: b = Sheth–Tormen bias of the Moster halo. Variant: b = 0.

## Criteria
- χ² with the published covariance. Δ_H = χ²(H1) − χ²(L).
- **P1 — PLATEAU REQUIRED**: Δ_H > +10 on D1 in the main case AND in the b = 0 variant.
- **P2 — PLATEAU NOT REQUIRED**: Δ_H ≤ +10 on D1 in the main case. State whether H1 is better than L.
- **P3 — CONTRADICTORY**: the conclusions of D1 and of D2 limited to R ≤ 0.3 Mpc are opposite, or the verdict depends on the mass (±0.2 dex). The report says so.
- Information: χ² of Λ; χ²/ν of each model.

## Method
E computes (`E/e_838.py`). V redoes everything independently from this protocol and the data, without reading any E/. Python 3 -I -B, numpy/scipy only.
