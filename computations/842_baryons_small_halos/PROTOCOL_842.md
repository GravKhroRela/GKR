# Protocol 842 — Baryonic content of small haloes and growth (study; the action is not modified)

Written on 2 Dec. 2026, before any computation. The criteria do not change afterwards.

## Question
With the rule of 841 (rank 3 + degeneracy, m = 3.4 eV), a soft halo acts outwards with M_ph(R_sp), the phantom mass of its baryons. Growth (837) therefore depends on the baryonic content M_b(M200, z) of the small haloes. With a realistic content (stars + gas, reionisation), is growth respected?

## Models of M_b (fixed)
- **(a) Stars only**: M_b = 1.3 M_*(Moster 2013 at z = 0, relation of 841).
- **(b) Stars + gas after reionisation (main)**: M_b = M_* + f_b M200 / [1 + (2^{1/3} − 1) M_c(z)/M200]³ (Gnedin 2000 form), filtering mass M_c(z) = 6.5e9 h⁻¹ M☉ × exp(−0.63 z) for z ≤ 6 (Okamoto et al. 2008 form), and M_c = 1e6 M☉ before reionisation (z > 6).
- **(c) Cosmic fraction**: M_b = f_b M200 (upper bound).
- Variant of (b): M_c(0) multiplied by 0.5 and by 2.

## Computation (conventions of 841 and 839, Γ = 1.5)
ε(M, z) = M_ph(R_sp)/[M_b + M_NFW(R_sp)] − 1 for the degenerate haloes from 1e8 M☉ to M_deg(z); ε̄(z) weighted by Sheth–Tormen, at z = 0; 0.5; 1; 2; 3; 5; 6; 8; 10, with μ = 1 + ε̄(z) taken equal to 1 beyond z = 10. Integrate the growth.

## Criteria
- **C1**: |σ8(0)/σ8,ΛCDM − 1| ≤ 0.10; **C2**: |fσ8/fσ8,ΛCDM − 1| ≤ 0.10 at z = 0.3 and 0.5.
- **G-YES**: (b) main and its two variants satisfy C1 and C2. Give σ8/σ8,ΛCDM (S8 direction if < 1).
- **G-NO**: (b) main violates C1 or C2.
- **G-FRAGILE**: (b) main holds, but a variant violates.
- Information: ε(M) for M = 1e9, 1e10, 1e11, 1e12 at z = 0 in the three models; gas fraction of M_b.

## Method
E computes (`E/e_842.py`). V redoes everything independently from this protocol and protocols 839 and 841, reusing its own V code, without reading any E/. Python 3 -I -B, numpy/scipy only.
