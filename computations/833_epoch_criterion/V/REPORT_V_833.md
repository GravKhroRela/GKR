# Report of V, study 833: does a local criterion replace the clock of 832?

Report of 2 December 2026, independent check.

**What I read.** `PROTOCOL_833.md`, `PROTOCOLE_832.md`, and my own V work for 832 (`832_cahier_condensat/V/`). **I opened nothing in any E/ folder.**

**What I took over from 832.** To keep the same zones and the same points, I copied my V code of 832 into `v833_base.py` and `v833_zones.py`. I made a single addition: storing the physical radius r of each point, needed for L7.
- Check: `zones833.npz` reproduces `zones.npz` of 832 identically, all keys.

**Scripts and outputs, all in `V/`.** Run with `python3 -I -B`, with numpy and scipy only.

| Script | Role | Output |
|---|---|---|
| `v833_inventory.py` | Part I | `inventory.out` |
| `v833_tests.py [mode]` | Part II: ranges, single-variable test, pair test | `tests_<mode>.out` |
| `v833_detail.py` | Best local pair, point by point, and epochs of the clocks | — |
| `v833_kids.py` | The KiDS obstacle beyond R200 against Lyman-α | — |

## Part I — Inventory

Planck 2018 cosmology, flat, matter + Λ; radiation is neglected (see ambiguity 4). H0 = 67.4 km/s/Mpc.

### 1–3. Expansion, Λ and growth (computed values)

| z | age [Gyr] | H [km/s/Mpc] | cH [m/s²] | cH/a0 | cH/(2π a0) | ρ_crit [kg/m³] | ρ̄_m [kg/m³] | ρ̄_m/ρ_Λ | Ω_m(z) | Ω_Λ(z) | q | f ≈ Ω_m^0.55 | exact f | D/D0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 1.17 | 558.7 | 5.43e-9 | 48.0 | 7.63 | 5.86e-25 | 5.81e-25 | 99.3 | 0.990 | 0.010 | +0.485 | 0.995 | 0.995 | 0.211 |
| 2 | 3.27 | 204.3 | 1.99e-9 | 17.5 | 2.79 | 7.84e-26 | 7.26e-26 | 12.4 | 0.925 | 0.075 | +0.388 | 0.958 | 0.959 | 0.417 |
| 1 | 5.85 | 120.7 | 1.17e-9 | 10.4 | 1.65 | 2.74e-26 | 2.15e-26 | 3.68 | 0.786 | 0.214 | +0.179 | 0.876 | 0.877 | 0.607 |
| 0.63 | 7.69 | 96.6 | 9.39e-10 | 8.29 | 1.32 | 1.75e-26 | 1.17e-26 | 2.00 | 0.667 | 0.333 | 0.000 | 0.800 | 0.801 | 0.720 |
| 0.3 | 10.26 | 79.1 | 7.68e-10 | 6.79 | 1.08 | 1.18e-26 | 5.91e-27 | 1.01 | 0.503 | 0.497 | −0.246 | 0.685 | 0.685 | 0.853 |
| 0.2 | 11.28 | 74.7 | 7.26e-10 | 6.41 | 1.02 | 1.05e-26 | 4.65e-27 | 0.795 | 0.443 | 0.557 | −0.336 | 0.639 | 0.638 | 0.899 |
| 0 | 13.80 | 67.4 | 6.55e-10 | 5.78 | 0.921 | 8.53e-27 | 2.69e-27 | 0.460 | 0.315 | 0.685 | −0.528 | 0.530 | 0.527 | 1.000 |

Columns: D/D0 is the exact linear growth, Heath integral. “exact f” is d ln D/d ln a.

**a0 and the expansion.**
- cH0 = 6.548e-10 m/s² and cH0/2π = 1.042e-10 m/s². Hence **a0 = 1.086 · cH0/2π**: the relation a0 ≈ cH0/2π holds within 9 %.
- Tighter still: **B = 6 a0 = 1.037 · cH0**.
- Via Λ: Λ = 1.091e-52 m⁻² and c²√(Λ/3) = cH0√Ω_Λ = 5.42e-10 m/s², hence 2π a0/(c²√(Λ/3)) = 1.31.
- Epochs at which the equality would be exact with H(z) instead of H0:

| Equality | z | Age |
|---|---|---|
| cH(z) = 2π a0 | 0.162 | — |
| cH(z) = B | 0.074 | — |

**Λ landmarks.**
- ρ_Λ = 5.85e-27 kg/m³ and ρ_crit,0 = 8.53e-27 kg/m³.
- Matter–Λ equality (Ω_Λ(z) = ½): z = 0.296, at age 10.30 Gyr.
- Transition from deceleration to acceleration (q = 0): z = 0.632, at age 7.69 Gyr.

**Slowing of growth.** D(1+z), normalised at z = 100, is 0.986 at z = 2, 0.956 at z = 1, 0.926 at z = 0.63 and 0.788 at z = 0.
- Exact f crosses 0.9 at z = 1.17; 0.8 at z = 0.63; 0.7 at z = 0.34.
- The approximation Ω_m^0.55 is exact to within 0.003.
- There is no sharp “end”: the slowing is gradual, dominated by z ≲ 1. It reaches 50 % of its total effect (21 %) around z ≈ 0.5.

### 4. Baryonic events (orders of magnitude FROM MEMORY, not computed, not checked here)
- **Peak of star formation** (Madau and Dickinson 2014): z ≈ 1.9, with ψ ≈ 0.1 to 0.2 M☉ yr⁻¹ Mpc⁻³. ψ then decreases by a factor ~10 down to z = 0. Half of today's stars formed before z ≈ 1.3.
- **Peak of AGN and quasar activity**: z ≈ 2 to 2.5. The black-hole accretion density roughly follows star formation.
- **H I reionisation**: z ≈ 7 to 8 (Planck: z_re ≈ 7.7), completed around z ≈ 5.5 to 6.
- **He II reionisation**: from z ≈ 4 to z ≈ 2.7–3.
- **IGM temperature at mean density**:
  - T0 ≈ 1e4 K, with a maximum of about 1.5 to 2e4 K around z ≈ 3 (He II heating);
  - adiabatic decrease afterwards;
  - index γ ≈ 1.3 to 1.6.
- **Warm-hot gas (WHIM, 1e5 to 1e7 K)**: it appears at z ≲ 2 through structure shocks. At z = 0, it carries ~30 to 50 % of the baryons, while the photo-ionised forest goes from about 90 % of the baryons at z ~ 3 to about 30 % at z ~ 0.
- **Assembly of clusters** (M > 1e14 M☉) at z ≲ 1, and build-up of the red sequence (quenching of star formation) at z ≲ 2.

### Sensitivity of a collisionless condensate

| Item | Directly sensitive (gravitation, expansion)? |
|---|---|
| H(z), ρ_crit(z), ρ̄_m(z) | **Yes**: expansion and gravitation. |
| Ω_Λ(z), q(z) | **Yes**, through the expansion. Ω_Λ(z) = Λc²/3H². Locally, Λ acts only through ρ_Λ, a constant, which is the variable L1. |
| cH(z) compared with a0 | Only if the law brings in H; GKR has a constant a0, so **no** as it stands. |
| f(z), slowing of growth | **Yes**: gravitation and expansion. |
| Star formation, AGN, reionisations, T_IGM, WHIM | **Not directly**: only through the gravitation of the redistributed baryons, or through a non-gravitational coupling to the gas or radiation, which would be new physics. |

The four baryonic events (star-formation peak, AGN peak, He II, WHIM) all fall in 2 ≲ z ≲ 4 or ≲ 2. They are “in the interval” of 832, but cannot be tested here, for lack of a local variable that carries them.

## Part II — Variables and ranges per zone

These are the same points as in 832:

| Zone | Points |
|---|---|
| A1 | 3391 |
| A2 | 60 |
| P1 | 244 |
| P2 | 3465 |
| P3 | 26 |
| P4 | 14 |

Each point keeps its z.
- L7 = σ_c/(H(z) r), with r the physical radius.
- M_b/M_c is the ratio of enclosed masses (see ambiguity 3).

Ranges: 5–95 % percentiles for A1, A2, P3 and P4; full range for P1 and P2. Main mode.

| Variable | A1 SPARC | A2 KiDS | P1 linear | P2 Lyα | P3 X-COP | P4 groups |
|---|---|---|---|---|---|---|
| L1 ρ_c/ρ_Λ | 7.0e3 – 1.1e6 | 0.385 – 4.8e3 | 522 – 5.4e8 | 10.4 – 832 | 40 – 1.5e4 | 67 – 733 |
| L2 ρ_c/ρ_crit(z) | 4.8e3 – 7.8e5 | 0.215 – 2.7e3 | 0.84 – 4.37 | 0.78 – 8.3 | 25 – 9.3e3 | 44 – 495 |
| L3 ρ_c/ρ̄_m(z) | 1.5e4 – 2.5e6 | 0.485 – 6.1e3 | 0.84 – 4.37 | 0.84 – 8.38 | 69 – 2.6e4 | 127 – 1.5e3 |
| L4 g_N/cH | 0.028 – 1.21 | 7.7e-5 – 0.058 | 8.8e-6 – 3.5e-4 | 0 – 2.8e-3 | 0.025 – 0.345 | 0.014 – 0.056 |
| L5 g_b/cH | 4.0e-3 – 1.06 | 5.8e-7 – 5.6e-3 | 1.4e-6 – 5.5e-5 | 0 – 4.3e-4 | 7.4e-3 – 0.069 | 3.6e-3 – 7.4e-3 |
| L6 g_c/cH | 0.022 – 0.18 | 7.7e-5 – 0.048 | 7.4e-6 – 2.9e-4 | 0 – 2.3e-3 | 0.018 – 0.262 | 9.8e-3 – 0.049 |
| L7 σ_c/(H r) | 56 – 1.2e3 | 0 – 38.7 | 0 | 0 – 2.94 | 6.5 – 105 | 9.8 – 22.7 |
| G1 Ω_Λ(z) | 0.673 – 0.685 | 0.557 | 1.6e-9 – 1.6e-3 | 0.010 – 0.0745 | 0.626 – 0.654 | 0.653 – 0.677 |
| G2 q(z) | −0.527 – −0.509 | −0.336 | 0.498 – 0.500 | 0.388 – 0.485 | −0.482 – −0.439 | −0.515 – −0.479 |
| M_b/M_c | 0.123 – 8.1 | 0.008 – 0.142 | 0.186 | 0.186 | 0.229 – 0.636 | 0.112 – 0.400 |

The local variables of 832 (ρ_c, σ_c, g_b, g_N, |Φ|/c², ρ_c/σ_c³, virialised flag, z) are identical to those of the V 832 report; see `tests_principal.out`.

**The obstacle of 832 in L variables.** I compare the 35 KiDS points beyond R200 (σ = 0) with Lyman-α:

| Variable | KiDS beyond R200 | Lyman-α |
|---|---|---|
| L1 | 0.39 – 51 | 10 – 832 |
| L2 | 0.22 – 28 | 0.78 – 8.3 |
| L3 | 0.49 – 64 | 0.84 – 8.4 |
| L4 | 6e-5 – 7e-3 | 0 – 2.8e-3 |
| L5 | 9e-8 – 1.4e-4 | 0 – 4.3e-4 |
| L6 | 6e-5 – 7e-3 | 0 – 2.3e-3 |
| L7 | 0 | 0 – 2.9 |

**All L variables overlap the two.** Normalising by H(z) or by ρ(z) does not break the degeneracy: both media are cold and moderately overdense, and have the same structure g/(cH) ~ (Ω_m/2)(1+δ)(Hr/c).
- Only M_b/M_c tells them apart (0.001 to 0.04 against 0.186). This is a convention artefact: for KiDS, M_b = 1.3 M_* ignores the hot gas.

## Tests

### Single variable (boxes)
**No variable separates**: neither L1 to L7, nor G1 or G2, nor any local variable of 832.
- G1 and G2 fail alone because P3 and P4 are at low z (z ≈ 0.01 to 0.09), hence in the same Ω_Λ interval as SPARC.

### Pairs
The test is on the trimmed points: for A1, A2, P3 and P4, I keep the points within [5 %; 95 %] of both variables of the pair; P1 and P2 are taken whole. AND and OR rules, free directions. For each pair I give:
- an exact zero-error test;
- the minimum number of misclassified points;
- in addition, the maximum misclassified fraction per zone;
- a box test as a check.

**Local pairs.** There are 105, taken among L1 to L7 and the eight local variables of 832.
- **None separates**, in any mode and in either test (trimmed points, boxes).
- Best pairs (main mode):

| Pair | Misclassified points | Of which | Rule | Max fraction per zone |
|---|---|---|---|---|
| (L2, M_b/M_c) | 10 | 10 out of 22 in P3 | P if L2 ≤ 596 AND M_b/M_c ≥ 0.12 | 0.084 |
| (L3, M_b/M_c) | 10 | 8 in P3, 2 in A2 | P if L3 ≤ 9.9e3 AND M_b/M_c ≥ 0.12 | 0.070 |
| (L7, M_b/M_c) | 11 | — | — | — |
| (L6, M_b/M_c) | 22 | — | — | — |
| (L3, ρ_c/σ_c³) | 25 | all in A2 | P if L3 < 9.5 OR ρ/σ³ < 6.8e-40 | — |
| (L6, σ_c) | 26 | all in A2 | — | — |

With local ρ_b/ρ_c instead of M_b/M_c (variant `rhob`), the best is (L3, ρ_b/ρ_c): 8 misclassified points, and a maximum fraction per zone of 0.035.

**These near-separations are effects of the trimming.**
- On the untrimmed points, the rule (L3, M_b/M_c) misclassifies 75 to 388 SPARC points depending on the threshold.
- The part “M_b/M_c ≥ 0.12” rests on the KiDS artefact described above.
- The overdensity threshold (~1e4) is a new number, not of order unity.

**Pairs with a clock.** There are 31: G1 or G2 with each local variable, plus (G1, G2).
- **(G1, ρ_c/σ_c³) and (G2, ρ_c/σ_c³) separate** exactly, with 0 misclassified points, and also in boxes, in all 5 modes.
  - Rule: condensate present if **Ω_Λ(z) < Ω_Λ* OR ρ_c/σ_c³ < x***, with Ω_Λ* ∈ ]0.0745; 0.557[ (equivalently q* ∈ ]−0.336; 0.388[) and x* ∈ ]1.5e-40; 6.8e-40[ SI.
- **(G1, σ_c) and (G2, σ_c) separate** in 4 modes out of 5 (σ* ≈ 270–282 km/s). They fail in mode `sigtot`, as in 832.
- No other pair with a clock separates. The next best are (G, M_b/M_c), with 6 misclassified points (P4), and (G, |Φ|/c²), with 15.
- Check with raw z: (z, ρ/σ³) and (z, σ) separate exactly as in 832. The G pairs and the z pairs are equivalent, since G1 and G2 are monotonic in z.

**Modes tested** (`tests_<mode>.out`):
- `main` (default; output file `tests_principal.out`);
- `rhoA2z02` (KiDS background × 1.2³);
- `sigtot` (SPARC σ in the total potential);
- `rhob` (ρ_b/ρ_c instead of M_b/M_c);
- `rhoder` (ρ_c of P3 and P4 by derivative).

The conclusions change in no mode, except the failure of (G, σ_c) in `sigtot`.

## Verdict: **T3 — PHYSICAL CLOCK**

Only pairs containing G1 or G2 separate. Their local member is ρ_c/σ_c³, robust, or σ_c, fragile.
- **The clock can be Λ or the acceleration; the data do not distinguish them.** G1, G2 and z are monotonic functions of one another: in flat matter + Λ cosmology, q = ½ − (3/2)Ω_Λ.
- **The switch imposed** lies at Ω_Λ* ∈ ]0.075; 0.557[, which is equivalent to q* ∈ ]−0.34; +0.39[ and to **z* ∈ ]0.2; 2[**. This is exactly the interval of 832: the conversion does not tighten it.
- **Natural landmarks inside the interval**:
  - matter–Λ equality, Ω_Λ = ½: z = 0.296;
  - q = 0: z = 0.632.
- **Landmarks just outside**: a clock tied to a0 such as cH(z) = 2π a0 (z = 0.162) or cH(z) = 6 a0 (z = 0.074). It would put KiDS (z = 0.2) on the “present” side. It is therefore excluded, but only through the z = 0.2 convention for KiDS.
- The baryonic landmarks (star-formation and AGN peak at z ≈ 2, He II at z ≈ 3) are at the edge of the interval or outside it. In any case, no local variable carries them.

**Can the separator be written with g_b, g_c, g_D, a0, H, Λ, c without a new constant? No.**
- The clock half, yes: Ω_Λ(z) = Λc²/3H², with Ω_Λ* = ½ or q* = 0 as admissible numbers of order unity.
- The local half, no: it requires σ_c, a kinetic property of the condensate that is not a GKR field, and a new dimensional threshold (ρ/σ³ ~ 3e-40 SI, i.e. a degeneracy mass ~2 eV, or σ ~ 275 km/s).
- No combination of g_b, g_c, g_D, scaled by cH or not, separates, even with a clock: the best pairs (G, L4/L5/L6) misclassify 30 to 35 points (all of P3 and P4).
- Neither T1 nor T2: no local separation exists, even with a new constant.

## Ambiguities and readings
1. **“5–95 % trimmed points”.** I read them as a joint trimming, zone by zone, on both variables of the pair, with no trimming for P1 and P2. The box test of 832 is given as a check. The two readings agree on the separations.
2. **“Number of misclassified points”.** I minimise the total. P2 has 3465 grid points against 10 to 26 for P3 and P4, so the optimum sacrifices the small zones. I therefore add the maximum fraction per zone.
3. **M_b/M_c (833) versus ρ_b/ρ_c (832).** Main: ratio of enclosed masses. Variant `rhob`: local ratio of 832. The verdict is the same.
4. **H(z) with matter + Λ only.** At z = 1100, radiation would raise H by about 15 %, which has no effect here. q = Ω_m(z)/2 − Ω_Λ(z).
5. **z per point.**
   - SPARC: z = H0 D/c.
   - KiDS: fixed z = 0.2. This is the point that bounds Ω_Λ*; a different effective z for the lenses would move the lower bound.
   - Groups: z from memory (as in 832).
6. **L7.** r is the physical radius: λ/(1+z) for P1 and P2, r_D for P4. L7 = 0 where σ = 0.
7. **KiDS background.** It is taken at ρ_crit(0), as in 817. The ×1.2³ variant has no effect.
8. **“Virialised” flag.** It is included in the local pairs, in line with the list of 832.
9. **Difference of reading between L1 and L2–L3.** L1 uses a constant ρ_Λ: it is local in the strict sense. L2 and L3 bring in H(z) and (1+z)³: they are local variables normalised by a clock. I counted them as local, as the protocol does.

## Summary in 10 lines
1. I took over my V zones of 832 (the same ~7200 points, reproduced identically), adding r for L7, without reading any E/.
2. Inventory: a0 = 1.086 · cH0/2π and B = 6a0 = 1.037 · cH0; Ω_Λ = ½ at z = 0.296; q = 0 at z = 0.632; f ≈ Ω_m^0.55 is 0.96 at z = 2 and 0.64 at z = 0.2.
3. Baryonic events (from memory): star-formation and AGN peak at z ≈ 2, He II at z ≈ 3–4, T_IGM ≈ 1–2e4 K, WHIM at z ≲ 2. They act on a collisionless condensate only through the baryons.
4. No single variable separates: neither L1–L7, nor G1, nor G2.
5. The KiDS-beyond-R200 vs Lyman-α obstacle persists in all L variables: ρ/ρ̄, ρ/ρ_crit, g/cH and σ/Hr overlap.
6. None of the 105 local pairs separates. The best, (L3 or L2, M_b/M_c), misclassifies 8 to 10 trimmed points, but hundreds without trimming.
7. Separate exactly, in all modes: (G1, ρ_c/σ_c³) and (G2, ρ_c/σ_c³). (G, σ_c) also separates, but fails in mode `sigtot`.
8. **Verdict T3 (physical clock)**: Λ or acceleration, indistinguishable. The switch is Ω_Λ* ∈ ]0.075; 0.557[, i.e. z* ∈ ]0.2; 2[, which contains Ω_Λ = ½ (z = 0.30) and q = 0 (z = 0.63).
9. A clock tied to a0 (cH(z) = 2π a0, z = 0.16) falls just outside the interval and would misclassify KiDS at z = 0.2.
10. The separator cannot be written with g_b, g_c, g_D, a0, H, Λ, c alone: the clock can, but the local half requires σ_c and a new threshold (ρ/σ³ ~ 3e-40 SI).
