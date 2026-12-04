# Protocol 809c — Observed σ: does a threshold σ* keep SPARC galaxies soft and X-ray groups and clusters frozen, cores included?

This protocol was written on 1 December 2026, before any computation. The criteria will not be changed; any departure will be declared “outside the protocol”.

## Data

**SPARC galaxies (175), population S.**
- σ_S = V_flat/√2, with V_flat read from the MRT table, field 16 (index 15).
- If V_flat = 0, we take σ_S = max(V_obs)/√2 (declared).

**X-ray groups, population F_g.** Gastaldello et al. 2007, table 4, file `data/web/gastaldello07_table4.csv`.
- These data are untrusted: web extraction, and the columns of the second batch were read in order.
- For each group:
  - an NFW profile of concentration c_Δ and radius r_Δ is built, normalised by M_Δ (total mass);
  - H0 = 70 for r_Δ, without conversion.

**X-COP clusters (12), population F_a.** NFW (c200, MHSE200, R200), conventions of 807.

**File “milgrom10”.** No longer used: it is untrusted and inconsistent (gas too low, M_dyn too high, NGC 5371 listed twice).

## “Frozen required” check for the groups

- The enclosed MOND mass at r_Δ is computed:
  - M_b = f_gas,Δ M_Δ + M*, with M* = 1.0 × L_K (in M☉);
  - g = glaw(G M_b / r_Δ²);
  - M_MOND = g r_Δ² / G.
- A group “requires the frozen phase” if M_MOND/M_Δ < 0.8.
- The other groups are excluded from F_g and declared.

## Dispersion of the condensate in the frozen objects

- σ_J(r) is the isotropic Jeans dispersion of the total NFW, extended without truncation up to 100 r_Δ.
- It is evaluated over r ∈ [10 kpc; r_Δ] for the groups and over [10 kpc; R500] for the clusters.
- **Variant (information):** the central galaxy is added, modelled by a Hernquist profile of mass M* = 1.0 L_K and parameter a = 5 kpc; the Jeans dispersion is computed in the total potential.

## Criterion

1. **Lowest frozen value.** σ*_F = min over F_g ∪ F_a of min_{r ∈ [10 kpc; R]} σ_J(r).
2. **Compatible galaxies.** N_S,ok = number of galaxies with σ_S < σ*_F × 10^(−0.02).
3. **If N_S,ok ≥ 158:** **PASSES**. All frozen objects stay above the threshold outside the 10 kpc core.
4. **Otherwise,** we take σ* = the 158th σ_S in increasing order, multiplied by 10^0.02. We then count:
   - N_a: number of clusters with r_s > 10 kpc, where r_s is the largest r such that σ_J(r) < σ*;
   - N_g: number of groups with r_s > 10 kpc.

**Verdicts (main convention, NFW only):**

| Verdict | Condition |
|---|---|
| **PASSES** | point 3 satisfied |
| **PARTIAL** | N_a = 0 and N_g ≤ 2 |
| **FAILS (criterion for abandoning the local-σ lead)** | in all other cases |

**Information:** the 6 galaxies and the frozen objects that set the thresholds are given, together with the r_s.

## Organisation

- E and V work independently, in 809_depairing/E and 809_depairing/V, with files suffixed _c.
- python3 -I -B, numpy and scipy.
- Nothing is written in /tmp; no process is killed.
