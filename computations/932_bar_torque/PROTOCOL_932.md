# Protocol 932 — Bars: torque exerted by the condensate out to corotation (fixed before computation, 3 Dec. 2026)

Follow-up of study 898 (K1: the slaved condensate exerts zero torque by symmetry; K2 partly failed: small margin beyond 2 R_b).

## Question
What fraction of the torque that a ΛCDM halo would exert on the bar is carried by the free condensate of GKR, and what becomes of ℛ = R_CR/R_b over 5 Gyr?

## Method (E)
1. **ΛCDM reference torque** — classical restricted simulation (rigid rotating bar in a halo of test particles, fixed spherical potential, as in the restricted version of Weinberg & Katz 2007):
   - Milky-Way-like galaxy: baryons M_b = 6×10¹⁰ M☉ (Hernquist, a = 3 kpc), NFW halo M200 = 1.2×10¹² M☉, c = 10;
   - Dehnen (2000) bar, R_b = 3.5 kpc, initial ℛ = 1.2, amplitude α_b = 0.01, growth over 1 Gyr;
   - halo of 2×10⁵ particles drawn from the isotropic Eddington distribution function in the total potential;
   - torque = −Σ m ∂Φ_bar/∂φ, measured between 1 and 3 Gyr, split by particle radius (dT/dr).
2. **Free fraction** — ρ_avail/ρ_ph(r) recomputed as in 898 (Blumenthal-contracted NFW, fraction 0.84; “simple” law). The condensate is slaved where the local ratio, modulated by the bar (m = 2, ±20 %), stays ≥ 1; it is free elsewhere. Weight w(r) = azimuthal fraction where it is free.
3. **GKR torque** = ∫ w(r) dT/dr dr. Slowing: dΩ_p/dt = T/I_b, with I_b the moment of inertia of the bar (Ferrers, mass 1×10¹⁰ M☉). Evolution of ℛ over 5 Gyr for ΛCDM and for GKR.

## Check (V, does not read E)
Tremaine–Weinberg formula (1984, LBK) for the linear torque at corotation and at the ILR, computed on the same galaxy with a code written from scratch; comparison of the order of magnitude of the ΛCDM torque (agreement required within a factor of 2, as in the literature) and of the ratio T_GKR/T_ΛCDM (agreement within 30 %).

## Criteria (fixed)
- **B1** (validation): the ΛCDM torque gives a slowing compatible with simulations (ℛ goes above 1.4 in less than 5 Gyr); otherwise the method is judged unreliable.
- **B2** (GKR verdict): T_GKR/T_ΛCDM < 0.2 and ℛ_GKR(5 Gyr) < 1.4 → fast bars predicted. Otherwise, a tension is declared and quantified.
- **B3**: V reproduces E within the tolerances above.

## Limitations stated in advance
Restricted simulation (no self-gravity of the halo response, which strengthens the torque by a factor ~2; Weinberg & Katz 2007); rigid bar; no Stage II dynamics beyond the symmetry argument.
