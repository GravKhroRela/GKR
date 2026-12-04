# Protocol 833 — Physical conditions between z ≈ 2 and z ≈ 0.2: does a local criterion replace the clock of 832?

Written on 2 Dec. 2026, before any computation. The criteria do not change afterwards.

## Starting point (832, E = V)
Only the pair (ρ_c/σ_c³, z) separates the A zones (condensate absence required: SPARC, isolated KiDS) from the P zones (presence required: linear, Lyman-α, X-COP, groups), with a switch between z* ≈ 2 and z* ≈ 0.2. The obstacle to a local rule is the KiDS zone beyond R200 (cold, not virialised) against the Lyman-α gas.

## Part I — Inventory (before the tests)
List, with values at z = 5, 2, 1, 0.63, 0.3, 0.2, 0 (Planck 2018: H0 = 67.4, Ω_m = 0.315, Ω_Λ = 0.685, Ω_b = 0.049):
1. H(z), c·H(z) compared with a0 (a0 ≈ cH0/2π?), ρ_crit(z), ρ̄_m(z).
2. Ω_Λ(z), epoch of matter–Λ equality, transition from deceleration to acceleration (q = 0).
3. Growth rate f(z) ≈ Ω_m(z)^0.55 and end of linear growth.
4. Baryonic events: peak of star formation and AGN activity (z ≈ 2), He II reionisation (z ≈ 3), IGM temperature.
For each item, say whether a collisionless condensate can be sensitive to it directly (gravitation, expansion) or only through the baryons.

## Part II — Candidate variables (closed list)
Evaluated on the same zones and points as 832 (same conventions; each point keeps its z):
- **L1** ρ_c/ρ_Λ (ρ_Λ constant: local variable).
- **L2** ρ_c/ρ_crit(z) (equivalent to t_dyn·H).
- **L3** ρ_c/ρ̄_m(z) (overdensity).
- **L4** g_N/(c H(z)); **L5** g_b/(c H(z)); **L6** g_c/(c H(z)), with g_c = g_N − g_b.
- **L7** σ_c/(H(z) r), ratio of internal velocity to Hubble flow at radius r (0 if cold).
- **G1** Ω_Λ(z); **G2** q(z) (global: physical clocks, counted as z).

## Tests (identical to 832)
- A variable separates if a threshold leaves all A zones on one side and all P zones on the other (5–95 % ranges; full ranges for P1 and P2).
- A pair separates if an AND or OR rule (free directions), tested on the 5–95 % trimmed points, misclassifies no point.
- Pairs tested: all pairs among {L1…L7} and the local variables of 832 (ρ_c, σ_c, g_b, g_N, M_b/M_c, |Φ|/c², ρ_c/σ_c³, virialised).

## Verdicts
- **T1 — EMERGENT LOCAL CRITERION**: a variable or a pair without G1, G2 or z separates, **and** can be written with the GKR fields (g_b, g_c, g_D, a0) and cosmological constants already present (H, Λ, c), with no new constant other than a number of order unity.
- **T2 — NON-EMERGENT LOCAL CRITERION**: a local separation exists but requires a new constant (e.g. a threshold in ρ/σ³).
- **T3 — PHYSICAL CLOCK**: only a pair with G1 or G2 separates; name the clock (Λ or acceleration) and the switch epoch it imposes, and compare it with the 0.2–2 interval.
- **T4 — NOTHING**: no separation without raw z.

## Method
E computes (`E/e_833.py`). V redoes everything independently from this protocol, protocol 832 and the data, without reading any E/. Python 3 -I -B, numpy/scipy.
