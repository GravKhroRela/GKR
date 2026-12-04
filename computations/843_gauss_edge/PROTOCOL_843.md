# Protocol 843 — Conservative edge: the soft phase reorganises mass without creating any (study; the action is not modified)

Written on 2 Dec. 2026, before any computation. The criteria do not change afterwards.

## Hypothesis
The soft phase does not create gravitating mass: the phantom mass of the law is the mass of the condensate and of the baryons, reorganised (conserved charge). The soft domain of a halo therefore stops at the radius R_G where the enclosed phantom mass equals the enclosed real mass:
M_ph(R_G) = M_b + M_c(<R_G), with M_ph(r) = g_law(G M_b/r²) r²/G and M_c = Moster NFW (838 convention).
Beyond it, the field is that of the real mass: growth is that of ΛCDM by construction (D).

## Part A — Radius of the edge
R_G/R200 for M_b = 1.3 M_* (Moster) and for the mean KiDS galaxy (log M_gal = 10.69), as well as for log M_* = 9, 10, 10.5, 11. If M_ph > M_real everywhere or nowhere, flag it (no edge).

## Part B — Lensing (code and conventions of 838: projected ΔΣ, Sheth–Tormen and b = 0 two-halo term, D1 GAMA, D2 KiDS, D3 KiDS bins)
Model G: law up to R_G, real mass beyond (automatic continuity). Readings f_sat = 1 and 1.3 beyond 0.3 Mpc.
- **Criterion B**: χ²(G) − χ²(L) ≤ +10 on D1, and on D2 and D3 with f_sat = 1.3 (b ST).

## Part C — SPARC
Fraction of the measured points inside R_G (Moster halo, SPARC M_b at the last point). **Criterion C**: ≥ 95 %.

## Verdicts
- **GAUSS-YES**: B and C hold. Emergent edge without a constant, ΛCDM growth guaranteed.
- **GAUSS-PARTIAL**: C holds, B holds only on D1 or only with f_sat = 1.3 for a part.
- **GAUSS-NO**: C violated, or B violated on D1.

## Method
E computes (`E/e_843.py`). V redoes everything independently from this protocol and protocol 838, reusing its own V code, without reading any E/. Python 3 -I -B, numpy/scipy only.
