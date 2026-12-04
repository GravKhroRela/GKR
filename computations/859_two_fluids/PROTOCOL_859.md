# Protocol 859 — Two-fluid reading (inspired by Berezhiani–Khoury 2015), fixed before computation
Literature: (i) MOND leaves a residual cluster mass ~ M_b, centred on the galaxies, collisionless (Bullet: Famaey 2026,
arXiv:2605.10022; Angus 2007); (ii) lensing mass of the Bullet aligned with the BCG within 4 kpc and with the ICL at ~20 kpc (Rihtaršič 2026; Cha 2025);
(iii) Berezhiani–Khoury: condensate = mixture of superfluid + normal component, condensed fraction 1 − (T/T_c)^{3/2}; clusters are hotter.
Hypothesis 859: only the condensed fraction f_s = max(0, 1 − 2.612/(n λ³)) (m = 3.4 eV, n λ³ of the frozen NFW halo) can go into the
soft phase; the normal fraction stays frozen (collisionless, ΛCDM-like). Total field in the soft domain:
g = g_law(g_N,b) + G M_norm(<r)/r²; frozen reference: g_froz = G [M_b + 0.84 M_NFW]/r².
Criteria:
C1 (clusters 1e15 and 3e14, z = 0.3): g/g_froz ≥ 0.85 at 30 and 100 kpc → OK.
C2 (Bullet, offset): share of the field carried by the soft phase (g_law − g_N,b) ≤ 0.15 of g at 100–300 kpc → OK.
C3 (galaxies): excess g/g_law − 1 ≤ 0.26 (0.1 dex) at 10–100 kpc for a 1e12 halo (baryons 6e10) and at 3–30 kpc for a 1e10 halo (baryons 1e9) → OK.
Verdict: TWO-FLUIDS-OK if C1, C2, C3; otherwise the violated criteria are named.

# Part B (added after the verdict of part A, before computation) — F2″ + depairing σ* (809–812; Landau criterion of B–K)
Rule: the soft phase is forbidden where the Jeans dispersion of the condensate σ_J > σ* (term 811, steep ramp); elsewhere, F2″ unchanged.
σ* = 248 km/s (window 235–255 of 809). σ_J: isotropic Jeans of the condensate in the total frozen potential (NFW + BCG/bulge + disc + BH).
B1 (clusters 1e15, 3e14 with BH): σ_J > σ* over the whole domain where birth (g_b ≥ 4.3 g_c) is possible AND over 1–150 kpc → CORES-OK.
B2 (spiral 1e12, dwarf 1e10): σ_J < σ* over the soft domain of 858/854 (≥ 50 kpc for the spiral) → GALAXIES-OK.
B3 (information): halo mass M200 beyond which the core (10 kpc) exceeds σ*.
