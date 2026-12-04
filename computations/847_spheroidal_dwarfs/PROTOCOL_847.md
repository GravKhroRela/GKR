# PROTOCOL 847 — Dwarf spheroidals under rule R841 (written before any computation, 2 Dec. 2026)

Study: no modification of the action. Rule tested (R841 + budget 845): the condensate is soft if it is multi-stream in a halo AND degenerate (m = 3.4 eV), and frozen (GR + dust) otherwise. Study 841 D: the 8 classical dwarfs are degenerate, hence soft, and the isolated law under-predicts σ (factor 2.4–2.5 for Draco and UMi). This study establishes whether the failure is robust and what it imposes.

## Data
`untrusted/astro/dsph_847.csv`:
- LVDB (Pace): D, d_GC, log M* (M/L_V = 2), circularised r_h, σ, proper motions, v_los;
- Pace, Erkal & Li 2022, MW+LMC potential: pericentres and apocentres.

Gas: HI upper limits from 10² to 10³·⁶ M☉, neglected.

## Soft-phase model
- GKR law of 838 (`glaw`, A0 = 1.132e-10, B = 6 A0).
- Plummer sphere with scale a = r_h (projected radius).
- σ_1D predicted by the exact virial theorem, valid for any anisotropy: 3 M σ² = ∫ ρ r g(r) dV.
- The isolated form is **the most favourable case**: the external field effect can only reduce σ.
- M_b = M* × (M/L_V)/2 with M/L_V ∈ [1; 3].

## Parts and criteria (fixed before computation)
- **A. Soft success per dwarf** if σ_obs ≤ σ_iso(M/L = 3) + 2 err. Otherwise: soft failure.
- **B.** Required mass factor f = M_b,req / M_b(M/L = 2), in the isolated law.
- **C. “Tides, out of equilibrium” hypothesis (H-T).**
  - Tidal radius at pericentre in the soft phase: r_t = r_p [M_eff/(2 M_host(r_p))]^{1/3}, with M_eff = M_b ν(g_int(r_h)) (isolated effective mass, an upper bound) and M_host(r) = v_c² r / G, v_c = 200 km/s.
  - Time since the last pericentre: orbit integrated backwards in a logarithmic potential v_c = 200 km/s, from the present position and velocity (Sun: R0 = 8.122 kpc, z0 = 20.8 pc, (U, V+V_c, W) = (12.9; 245.6; 7.78) km/s).
  - **H-T viable for a dwarf if r_t/r_h ≤ 2 AND t_since_peri ≤ 5 t_cr**, with t_cr = r_h/σ_obs: an inflated out-of-equilibrium σ relaxes or disperses within a few crossing times.
- **D. Frozen reading (GR + dust)**, information: Wolf mass M(r½) = 930 σ² r½ (r½ = 4/3 r_h), ratio M_dyn/M_b, and V_max of an NFW (Dutton–Macciò c) that reproduces M(r½).
- **E. Separators (I, n = 8, indicative).** Spearman between log(σ_obs/σ_iso(M/L = 2)) and r_t/r_h, Σ_b = M_b/(2π r_h²), g_ext/g_int, r_peri.

## Verdict
- **DWARFS-OK** if all 8 pass A.
- **DWARFS-PARTIAL** if all failures of A are H-T viable.
- **DWARFS-FAIL** if at least one failure of A is not H-T viable. The rule must then leave these dwarfs frozen, and a derived, non-tuned criterion becomes necessary.

V cross-check with an independent script:
- σ in deep MOND by the closed formula σ⁴ = (4/81) G M a0, to be compared with the numerical computation;
- orbits with a leapfrog integrator rather than solve_ivp;
- r_t recomputed independently.

V does not read E.
