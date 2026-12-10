# 1118 — Isothermal (warm) charge vs SPARC; author's partial-support thermostat

Main verdict: PARTIAL. A self-gravitating isothermal charge (ordinary gravity) fits bulgeless SPARC discs at least as well as the GKR law with fixed M/L (better in dwarfs/LSBs), but contracts exponentially in compact bulges (98% of the BIC penalty) and its predicted transition bump is absent from the data. Fitted sigma follows V_flat/sqrt(2) (hence the BTFR slope ~0.26-0.31) with no mechanism setting it from M_b.
Amendment A1 (partial support U_eta = eta q^2/8piG + Delta U_1, collisionless): REJECTED. The action does not impose the BTFR (the 1/r^2 term acts as an effective central mass; equilibria exist for any sigma); imposing sigma^4 = G M_b a0/4 worsens fits in ~2/3 of galaxies; scatter of sigma_fit/sigma_BTF 0.17-0.20 dex.
E: e1118.py (L, I1, I2, NFW), e1118_p2.py (P1/P2, vectorised RK4 with critical-density edge search), a1118.py. V: independent scripts v1118_*.py.
