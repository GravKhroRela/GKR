# PROTOCOL 850 — Confining the soft domain to the splashback: which forms of action? (written before computation, 2 Dec. 2026)

Study of possible forms. None is adopted: modifying the action is the author's decision.

## Local balance (treatise v0.63)
Energy densities of a point, in Pa, compared between frozen and soft phases.
- **Volume driver** of the soft phase: A_pol |G_2L(y)|, with y the reduced field of the law. It is positive for all y > 0: the soft phase is always lower.
- **Wall curvature pressure**: 2Υ/r, with Υ = 5.96e5 J/m². It opposes the advance.
- **Multi-stream energy of the condensate**: E_ms = (κ/2) ρ_c ⟨|Δu|²⟩, with κ = 10.
  - ⟨|Δu|²⟩ = 3σ²(r) in the multi-stream region (r < R_sp), σ given by isotropic Jeans on a Dutton–Macciò NFW.
  - ⟨|Δu|²⟩ ≈ 0 beyond (single stream).
- **Barrier height** already present: W_0,p = 3.6e-14 Pa.

## Forms tested
- **F0, current action.** E_ms weighs on the soft phase (χ_lock = λ³). The domain advances as long as A_pol|G_2L| − E_ms > 2Υ/r.
- **F1, spring moved into the frozen phase** (χ_lock = (1 − λ)³). E_ms weighs on the frozen phase. The domain advances as long as A_pol|G_2L| + E_ms > 2Υ/r.
- **F2, F1 plus a volume cost of the soft phase** ε_b = W_0,p, an existing constant, not tuned. The domain advances as long as A_pol|G_2L| + E_ms − ε_b > 2Υ/r.
- **F2 controls.** ε_b = W_0,p/3 and 3 W_0,p, to measure the sensitivity, with indicative status.

## Criteria (fixed before computation)
For M200 = 1e10, 1e11, 1e12 and 1e13 M☉ at z = 0:
- **(a)** domain edge r_e in [0.7; 1.3] R_sp;
- **(b)** rotation-curve region (r ≤ 0.15 R200) soft.

Verdicts:
- **CONFINE-YES** for a form if (a) and (b) are met for all four masses, without tuning.
- **CONFINE-PARTIAL** if (a) is met for at least two masses.
- **CONFINE-NO** otherwise.

Information:
- clusters (1e14–1e15 M☉) are multi-stream, hence soft under F1/F2, unless the degeneracy clause applies;
- consequences for the spring κ (NGC 2419, tidal dwarfs).

V recomputes σ(r), E_ms and the edges independently, without reading E.
