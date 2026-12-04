# Report V — study 809, step 1 (criterion E1)

Independent checker V, 1 December 2026. Only step 1 of protocol 809 is applied. Steps 2 and 3 are not started.

I read neither `809_depairing/E/` nor `807_separation_map/E/`. I reread my own 807 conventions (`807_separation_map/V/map807.py`) and `PROTOCOL_807.md`, then rewrote the computation in a standalone script.

## Files

All files are in `computations/809_depairing/V/`.

| File | Content |
|---|---|
| `e1_809.py` | Full script (`python3 -I -B e1_809.py`, numpy and scipy, matplotlib for the figure only) |
| `results_V_809.txt` | Raw output: tables, E1 and variants |
| `values_V_809.npz` | σ, Q and ν of all objects |
| `E1_sigma_Q_809V.png` | Figure: log σ and log Q per population, with the best threshold |

## 1. Conventions applied

Constants: G = 6.67430·10⁻¹¹ SI; h = 0.674; f_c = 0.84; ρ_crit = 3H₀²/8πG.

Units:
- Q is given in M☉ kpc⁻³ (km/s)⁻³;
- ρ̄_c(<R) = M_c(<R) / (4π R³/3).

### (S) SPARC, 175 galaxies, at the point R_last

These are the 807-V conventions, unchanged.
- M* = 0.5 L[3.6] (MRT file).
- M200 by inversion of Moster 2013.
- c from Dutton–Macciò 2014: log c = 0.905 − 0.101 log(M200 h/10¹² M☉).
- **σ** = V_max,NFW/√2. V_max is taken at x_m = r/r_s = 2.16258, on the NFW halo of total mass M200, as in 807-V.
- **ρ̄_c** = f_c M_NFW(<R_last) / (4π R_last³/3).
- **g_N** = V_bar²/R_last, with Υ_d = 0.5, Υ_b = 0.7 and gas ×1, signed terms as in 807. Hence **ν** = σ²/V_bar²(R_last).
- g_N > 0 at R_last for all 175 galaxies, so no undefined ν.

### (F1) X-COP, 12 clusters × (R500, R200) = 24 points

- **σ** = √(G M200,HSE / 2R200). It is the same value for the two points of a cluster.
- M_b = (f_gas + f_*) M_HSE, with f_* = 0.012 at R500 and 0.010 at R200. This is the 807 convention.
- **ρ̄_c** = (M_HSE − M_b) / (4π R³/3).
- **ν** = σ² R / (G M_b).

### (F2) 10 groups of the file `author_milgrom10_groups.csv`, at radius R_proj

The fields are taken as they are. R_proj is used directly as the radius of the sphere: no deprojection.
- **σ** = sigma_obs_kms.
- **Reading of f_gas adopted (A)**: it is the one given by the formula of the protocol. f_gas is the gas fraction of the baryonic mass, so M_b = M*(1 + f_gas/(1 − f_gas)) = M*/(1 − f_gas).
- M* = 10^log10_Mstar and M_dyn = 10^log10_Mdyn.
- f_b,tot = M_b/M_dyn, so **ρ̄_c** = (1 − f_b,tot) M_dyn / (4π R_proj³/3) = (M_dyn − M_b) / (4π R_proj³/3).
- **ν** = σ² R_proj / (G M_b).
- **Variant B (information)**: f_gas = M_gas/M_dyn, so M_b = M* + f_gas M_dyn.

## 2. Check σ_MOND < σ_obs for the groups (fields of the file)

| Group | Alias | R_proj (kpc) | σ_obs | σ_MOND (file) | Requires frozen? | M_b (A, M☉) | Q (A) | ν (A) |
|---|---|---|---|---|---|---|---|---|
| NGC 4472 | Virgo B/M49 | 696 | 291 | 216 | yes | 3.01e12 | 3.88e-3 | 4.55 |
| NGC 3311 | Hydra I | 520 | 426 | 225 | yes | 3.62e12 | 4.20e-3 | 6.07 |
| NGC 4696 | Centaurus | 690 | 303 | 224 | yes | 3.48e12 | 3.43e-3 | 4.24 |
| NGC 1316 | Fornax | 454 | 244 | 200 | yes | 2.13e12 | 1.49e-2 | 2.94 |
| NGC 4261 | — | 358 | 276 | 168 | yes | 1.04e12 | 1.22e-2 | 6.10 |
| NGC 5846 | — | 395 | 228 | 150 | yes | 6.75e11 | 1.41e-2 | 7.07 |
| **NGC 3992** | Ursa Major | 452 | **120** | **140** | **no: excluded** | 4.83e11 | 3.13e-2 | 3.13 |
| NGC 5371 | — | 455 | 195 | 175 | yes | 1.21e12 | 1.63e-2 | 3.32 |
| NGC 3223 | Antlia | 368 | 404 | 181 | yes | 1.50e12 | 1.47e-2 | 9.31 |
| NGC 5044 | — | 480 | 245 | 164 | yes | 9.86e11 | 7.56e-3 | 6.79 |

σ in km/s and Q in M☉ kpc⁻³ (km/s)⁻³.

**Result.** 9 groups out of 10 require a frozen phase. **The Ursa Major group (NGC 3992) is declared and excluded**, as the protocol provides: σ_MOND = 140 km/s ≥ σ_obs = 120 km/s. F2 therefore has 9 groups.

## 3. Values per population

| Population | σ min (km/s) | σ max (km/s) | Q min | Q max | ν |
|---|---|---|---|---|---|
| S (175) | 29.0 (median 62.6) | 508 (UGC02487) | 1.72e-2 (UGC02487) | 1.26e3 (median 10.4) | 0.63–15.5 (median 2.44) |
| F1 R500 (12) | 877 | 1183 | 3.72e-5 | 9.14e-5 | 2.29–4.45 |
| F1 R200 (12) | 877 | 1183 | 1.53e-5 | 3.58e-5 | 2.02–4.90 |
| F2 (9, reading A) | 195 (NGC 5371) | 426 (Hydra I) | 3.43e-3 | 1.63e-2 (NGC 5371) | 2.94–9.31 |

The galaxies with the lowest Q are:

| Galaxy | Q | σ (km/s) |
|---|---|---|
| UGC02487 | 1.72e-2 | 508 |
| UGC09133 | 2.21e-2 | 326 |
| UGC02885 | 2.56e-2 | 434 |
| NGC0801 | 5.0e-2 | 353 |

22 galaxies have σ ≥ 195 km/s, that is, above the coldest frozen group. The hottest are UGC02487 (508), UGC02885 (434), NGC6195 (423), UGC11455 (408) and NGC5371 (378).

ν does not separate the populations (information only, no criterion): the intervals of S, F1 and F2 overlap widely.

## 4. Criterion E1 (F = F1 at R500 and R200, i.e. 24 points, ∪ F2, i.e. 9 groups, reading A)

| Variable | Frozen direction | Interval S | Interval F | Gap (dex) | Disjoint with margin ≥ 0.05 dex? | N_S,ok | N_S,ok with threshold moved back by 0.05 dex |
|---|---|---|---|---|---|---|---|
| σ | large σ | [29.0; 508] | [195; 1183] | **−0.416** (overlap) | **no** | **153/175** | 150 |
| Q | small Q | [1.72e-2; 1.26e3] | [1.53e-5; 1.63e-2] | **+0.022** | **no** (0.022 < 0.05) | **175/175** | 174 |

The optimal thresholds are:
- for σ, σ* = 195 km/s (the group NGC 5371);
- for Q, Q* = 1.63·10⁻² (the same group NGC 5371).

The closest pair for Q opposes the galaxy UGC02487 (Q = 1.72·10⁻²) to the group NGC 5371 (Q = 1.63·10⁻²).

### Robustness variants (information, they do not replace the main result)

| Variant | σ: gap, N_S,ok | Q: gap, N_S,ok |
|---|---|---|
| Reading B of f_gas | −0.416; 153 | +0.036; 175 |
| F1 at R500 only or at R200 only | identical | identical (the maximum of F is a group) |
| Without excluding Ursa Major (reading A) | −0.627; 133 | −0.260; 172 |
| S against F1 alone | +0.237; 175 | +2.27; 175 |
| S against F2 alone | −0.416; 153 | +0.022; 175 |

It is the groups that make σ fail.

## 5. Verdict E1

**E1 PASSES, through the variable Q, according to the verdict table of the protocol**: N_S,ok = 175/175 ≥ 158. σ fails with N_S,ok = 153/175 < 158.

**Reservation, to be read with the verdict.** The text of the protocol defines “X separates” by disjoint intervals with a margin ≥ 0.05 dex. For Q, the intervals are disjoint, but by only 0.022 dex. **Q therefore does not separate in the strict sense of the definition.**

The verdict table bears only on N_S,ok, and I apply that table. Even with the margin imposed on the threshold, N_S,ok = 174 ≥ 158. The divergence between the two clauses is an ambiguity of the protocol, which I declare without settling it further. The decision is the author's.

## 6. Choices, ambiguities and points to flag

1. **Reading of f_gas (declared).** I adopted reading A, f_gas = M_gas/M_b, which is that of the formula of the protocol.
   - Outside the protocol, for information: recomputing σ_MOND = (4 G M_b a₀/81)^{1/4} with M_b from reading A gives back the σ_MOND of the file within 1–2 km/s (a₀ = 1.132·10⁻¹⁰). The file is therefore internally consistent with reading A.
   - With reading B, the same recomputation gives σ_MOND ≥ σ_obs for 6 groups out of 10: NGC 4472, NGC 4696, NGC 1316, NGC 3992, NGC 5371 and NGC 5044.
   - The check “these groups require the frozen phase” therefore depends strongly on the reading of f_gas. Yet reading A implies gas making up only 1 to 10 % of the baryons, which is unusually low for groups. The protocol asks for the fields to be taken as they are, which was done. This point is flagged to the author.
2. **M_dyn of the file.** The ratio G M_dyn / (σ² R_proj) is between 7.8 and 14.6. This is high for a virial estimator. The values were taken as they are, and Q depends on them linearly.
3. **R_proj used as a 3D radius**, without deprojection. A deprojection (larger R) would lower Q for the groups and widen the gap. This is not done, as it would be outside the protocol.
4. **Very small margin in Q.** The verdict rests on a single pair, UGC02487 against NGC 5371, at 0.022 dex. It also rests on the exclusion of Ursa Major: without it, the gap falls to −0.26 dex, but N_S,ok stays at 172.
5. **Nature of Q.** Q is evaluated at R_last for the galaxies (a few kpc to a few tens of kpc) and at 360–700 kpc for the groups. The separation in Q therefore largely reflects the scale of the evaluation radius, ρ̄ ∝ M/R³. This is a remark of interpretation, with no effect on the verdict.
6. **σ of the galaxies.** σ is computed on the NFW of total mass M200, without the factor f_c, as in 807-V. The protocol only says “V_max,NFW/√2”, which remains ambiguous. With f_c, all galaxy σ drop by 0.038 dex. Q would then rise by 0.11 dex and σ would still fail; I did not do this computation, as it would be outside the protocol.
7. **NGC 3992 and NGC 5371** are both SPARC galaxies of population S, with σ = 273 and 378 km/s, and central galaxies of F2 groups. The two roles were treated independently, as the protocol requires.
8. **No departure from the protocol in the main computation.** Everything marked “variant” or “outside the protocol” is informative.

## Short summary

- With the 807 conventions, σ separates SPARC and X-COP, but not SPARC and the groups. The overlap is −0.42 dex and N_S,ok = 153/175: σ fails.
- Q = ρ̄_c/σ³ leaves all 175 galaxies above all frozen objects, i.e. 24 X-COP points and 9 groups (Ursa Major is excluded by the check σ_MOND ≥ σ_obs). N_S,ok = 175/175, so **E1 PASSES** according to the table.
- The margin is only 0.022 dex, below the 0.05 dex of the definition of “separates”: strict separation with margin is not reached, and this ambiguity is declared.
- The result is fragile: it depends on a single pair (UGC02487 against NGC 5371), on the exclusion of Ursa Major and on reading A of f_gas. With reading B, most groups would no longer require the frozen phase.
