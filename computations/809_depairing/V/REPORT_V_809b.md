# Report V — study 809b: Q(r) in the cores of clusters and groups

Independent checker V, 1 December 2026. I apply `PROTOCOL_809b.md`, with the conventions of step 1 of 809 (`PROTOCOL_809.md` and my script `e1_809.py`). I did not read `809_depairing/E/`. Everything was derived again in a standalone script.

## Files

All files are in `computations/809_depairing/V/`.

| File | Content |
|---|---|
| `calc_809_b.py` | Full computation: Q*, r_s, verdict, 4 variants, figure (`python3 -I -B calc_809_b.py`, about 3 s) |
| `results_V_809_b.txt` | Raw output |
| `values_V_809_b.npz` | Q*, Q(R_last) of the galaxies, r_s,gal, r_s of clusters and groups (4 conventions) |
| `Q_r_809V_b.png` | Figure Q(r): galaxies (5 examples and envelope of the 175), clusters, groups, Q* and Q*_low |
| `info_809_b.py` | Information only (outside the protocol): Jeans σ compared with the adopted σ |

## 1. Conventions applied

Q(r) = ρ̄_c(<r)/σ³, in M☉ kpc⁻³ (km/s)⁻³. Constants: G = 6.67430·10⁻¹¹ SI, h = 0.674, f_c = 0.84, ρ_crit = 3H₀²/8πG (z = 0).

**Galaxies (175 SPARC).** 807/809-V conventions, unchanged:
- M* = 0.5 L[3.6];
- M200 from Moster 2013;
- c from Dutton–Macciò 2014;
- σ = V_max,NFW/√2, on the NFW of total mass M200, without f_c;
- ρ̄_c(<r) = f_c ρ̄_NFW(<r). This is the main convention of 809; Q* reproduces exactly the value of step 1.

**X-COP clusters (12).**
- NFW with M200 = MHSE200 and c = c200, taken from the file. R200 is also taken from the file (`R200_Mpc`), as for σ in 809.
- ρ̄_c = (1 − f_b) ρ̄_NFW(<r), with f_b = f_gas200 + 0.010.
- σ = √(G M200/2R200).
- r ∈ [5 kpc; R500].
- Consistency check: M_NFW(<R500)/MHSE500 lies between 0.993 and 1.003 for the 12 clusters. The NFW of the file therefore reproduces the mass at R500.

**Groups (9).** NGC 3992 (Ursa Major) is excluded, as in 809 (σ_MOND ≥ σ_obs).
- M_b = M*/(1 − f_gas), reading A.
- The condition (1 − f_b) M_NFW(<R_proj) = M_dyn − M_b, with f_b = M_b/M_NFW(<R_proj), reduces exactly to **M_NFW(<R_proj) = M_dyn**. It is solved for M200, with c(M200) from Dutton–Macciò (h = 0.674) and R200 from ρ_crit(z = 0).
- f_b = M_b/M_dyn is constant over the whole profile.
- σ = σ_obs.
- r ∈ [5 kpc; R_proj].

**Computation of r_s.** Q(r) is evaluated on 2000 logarithmic points (600 for variant 3). We take the last point where Q ≥ Q*, then refine with brentq. We set r_s = 0 if Q < Q* everywhere. In the main convention and in variant 2, Q(r) is strictly decreasing, so r_s is unique.

## 2. Threshold Q*

| Convention | Q* | Galaxy that sets it |
|---|---|---|
| Main: ρ̄_c(<R_last), σ = V_max/√2 | **1.7188·10⁻²** | UGC02487 |
| Variant 1: Q*_low = Q* × 10⁻⁰·⁰² | 1.6415·10⁻² | — |
| Variant 2: local density ρ_c(R_last) | 9.128·10⁻³ | UGC02487 |
| Variant 3: Jeans σ at R_last | 2.251·10⁻² | UGC02487 |

The next galaxies in increasing order of Q are the same for the three conventions: UGC09133, UGC02885, NGC0801.

## 3. r_s per cluster and per group (kpc)

### X-COP clusters

| Cluster | c200 | f_b | σ (km/s) | R500 | Q(5 kpc) | Q(R500) | **main r_s** | Var. 1 (Q*_low) | Var. 2 (local ρ) | Var. 3 (Jeans σ) |
|---|---|---|---|---|---|---|---|---|---|---|
| A1644 | 1.46 | 0.136 | 900 | 1054 | 4.14e-2 | 8.4e-5 | **12.0** | 12.5 | 14.9 | 45.0 |
| A1795 | 4.55 | 0.154 | 895 | 1153 | 1.36e-1 | 8.5e-5 | **35.8** | 37.3 | 41.3 | 48.8 |
| A2029 | 4.26 | 0.162 | 1101 | 1423 | 8.19e-2 | 4.5e-5 | **22.8** | 23.8 | 27.3 | 41.8 |
| A2142 | 3.14 | 0.178 | 1149 | 1424 | 5.27e-2 | 4.0e-5 | **15.0** | 15.7 | 18.4 | 39.8 |
| A2255 | 1.37 | 0.156 | 1045 | 1196 | 2.89e-2 | 5.4e-5 | **8.4** | 8.8 | 10.5 | 40.7 |
| A2319 | 4.86 | 0.247 | 1036 | 1346 | 9.79e-2 | 4.8e-5 | **26.7** | 27.8 | 31.4 | 41.3 |
| A3158 | 2.88 | 0.165 | 899 | 1123 | 7.81e-2 | 8.3e-5 | **21.9** | 22.9 | 26.5 | 46.6 |
| A3266 | 2.04 | 0.118 | 1183 | 1430 | 3.34e-2 | 3.8e-5 | **9.7** | 10.1 | 12.0 | 39.8 |
| A644 | 5.58 | 0.149 | 945 | 1230 | 1.59e-1 | 7.3e-5 | **40.5** | 42.2 | 45.8 | 47.8 |
| A85 | 3.31 | 0.169 | 976 | 1235 | 7.69e-2 | 6.4e-5 | **21.6** | 22.5 | 26.0 | 44.5 |
| RXC1825 | 3.35 | 0.165 | 877 | 1105 | 9.73e-2 | 9.0e-5 | **26.8** | 28.0 | 31.9 | 48.0 |
| ZW1215 | 2.11 | 0.102 | 1129 | 1358 | 3.89e-2 | 4.6e-5 | **11.2** | 11.8 | 13.9 | 41.4 |

Summary for the main convention:
- 10 clusters out of 12 have r_s > 10 kpc; only A2255 (8.4) and A3266 (9.7) stay below 10 kpc;
- r_s,max(clusters) = 40.5 kpc (A644);
- r_s/R500 ranges from 0.007 to 0.033.

### Groups

| Group | Alias | M200 (M☉) | c | R200 (kpc) | f_b | σ_obs | R_proj | Q(5 kpc) | Q(R_proj) | **main r_s** | Var. 1 | Var. 2 | Var. 3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NGC 4472 | Virgo B/M49 | 2.32e14 | 4.82 | 1300 | 0.022 | 291 | 696 | 3.16 | 3.9e-3 | **320.6** | 329.0 | 282.4 | 70.0 |
| NGC 3311 | Hydra I | 6.87e14 | 4.32 | 1867 | 0.019 | 426 | 520 | 1.28 | 4.2e-3 | **217.3** | 224.3 | 212.8 | 52.6 |
| NGC 4696 | Centaurus | 2.27e14 | 4.83 | 1291 | 0.026 | 303 | 690 | 2.78 | 3.4e-3 | **296.5** | 304.4 | 263.5 | 70.3 |
| NGC 1316 | Fornax | 2.22e14 | 4.85 | 1281 | 0.025 | 244 | 454 | 5.30 | 1.49e-2 | **421.4** | 431.8 | 358.0 | 70.8 |
| NGC 4261 | — | 1.36e14 | 5.09 | 1088 | 0.021 | 276 | 358 | 3.31 | 1.22e-2 | **297.3** | 304.8 | 256.8 | 81.8 |
| NGC 5846 | — | 9.21e13 | 5.30 | 955 | 0.016 | 228 | 395 | 5.42 | 1.41e-2 | **356.8** | 365.2 | 295.2 | 92.2 |
| NGC 5371 | — | 8.91e13 | 5.31 | 945 | 0.025 | 195 | 455 | 8.52 | 1.63e-2 | **443.8** | 453.8 | 356.9 | 92.6 |
| NGC 3223 | Antlia | 2.03e15 | 3.87 | 2679 | 0.007 | 404 | 368 | 1.92 | 1.47e-2 | **331.1** | 341.7 | 326.1 | 41.3 |
| NGC 5044 | — | 9.17e13 | 5.30 | 954 | 0.019 | 245 | 480 | 4.35 | 7.6e-3 | **318.4** | 326.1 | 267.0 | 92.1 |

Summary for the main convention:
- the 9 groups have r_s between 217 and 444 kpc, i.e. 42 % to 98 % of R_proj;
- r_s,max(groups) = 443.8 kpc (NGC 5371);
- N_g,30 = 9.

Q(5 kpc) lies between 1.3 and 8.5 for the groups. This is 75 to 500 times Q*.

## 4. Verdict (main convention)

| Quantity | Value | PASS condition | PARTIAL condition |
|---|---|---|---|
| r_s,max(clusters) | **40.5 kpc** | ≤ 10 kpc: no | ≤ 10 kpc: no |
| r_s,max(groups) | **444 kpc** | ≤ 10 kpc: no | — |
| N_g,30 | **9** | — | ≤ 2: no |

**Verdict: FAILS.** The PARTIAL condition fails on both its clauses: the clusters exceed 10 kpc (10 out of 12) and the 9 groups exceed 30 kpc. For the groups, the predicted soft core covers most of the observed radius, well beyond the central galaxy.

## 5. Variants (information, the verdict does not change)

| Variant | Q* | r_s,max(clusters) | r_s,max(groups) | N_g,30 | Verdict the table would give |
|---|---|---|---|---|---|
| 1. Q*_low | 1.64e-2 | 42.2 | 453.8 | 9 | FAILS |
| 2. Local density ρ_c(r) | 9.13e-3 | 45.8 | 358.0 | 9 | FAILS |
| 3. Isotropic NFW Jeans σ(r) | 2.25e-2 | 48.8 | 92.6 | 9 | FAILS |

Details on variant 3:
- the density remains the mean ρ̄_c(<r); only σ changes;
- σ(r) is the isotropic radial dispersion of an untruncated NFW, integrated to infinity;
- for the galaxies, it is the NFW of total M200, without f_c, as for the main σ;
- for the groups, it is the NFW of the M200 solved in § 1.

Effect of variant 3:
- **Clusters.** σ_J is low at the centre (250 to 440 km/s at 5 kpc), which raises Q and pushes r_s up to 40–49 kpc.
- **Groups.** σ_J(R_proj) = 410 to 1220 km/s, i.e. about 1.7 to 3 times σ_obs. Q drops and r_s falls to 41–93 kpc, but stays above 30 kpc for the 9 groups.
- **Galaxies.** σ_J(R_last)/(V_max/√2) lies between 0.78 and 0.93.

**Variant 4: soft radius of the galaxies, r_s,gal such that Q(r_s,gal) = Q*.** The main Q is applied to the 175 galaxies, with the NFW extended without truncation beyond R200.

| Quantile | 0 | 10 % | 25 % | 50 % | 75 % | 90 % | 100 % |
|---|---|---|---|---|---|---|---|
| r_s,gal (kpc) | 80.4 | 156 | 189 | 206 | 209 | 211 | 213 |
| r_s,gal/R_last | 1.00 | 3.3 | 7.5 | 17.5 | 31.8 | 54.7 | 299 |
| r_s,gal/R200 | 0.08 | 0.38 | 0.88 | 1.90 | 2.37 | 3.02 | 4.50 |

Reading of these quantiles:
- 172 galaxies out of 175 have r_s,gal > 100 kpc;
- 126 galaxies have r_s,gal > R200, hence in the zone where the NFW is extrapolated;
- the smallest value is UGC02487, where r_s,gal = R_last by construction;
- the dwarfs saturate around 213 kpc.

The saturation of the dwarfs has a simple explanation. Far from r_s, ρ̄(<r) ≈ M200/r³ up to a logarithmic factor, and σ³ ∝ V200³ ∝ M200. Q(r) there becomes almost independent of mass, and the threshold Q* sets a quasi-universal radius of about 200 kpc.

**The prediction for the size of soft domains is therefore 100 to 200 kpc**, mostly beyond R200. It is not a size tied to the disc.

## 6. Choices, departures and points to flag

1. **No departure from the protocol in the main computation.** `info_809_b.py` is outside the protocol: it compares σ_J with the adopted σ, for information only.
2. **R200 of the clusters.** I took the value of the file, not the one recomputed from ρ_crit(z) with my constants. The recomputation gives R200 larger by 2 to 2.5 %. M_NFW(<R500) reproduces MHSE500 to better than 1 %.
3. **Groups: very high M200.** The condition of reading A imposes M_NFW(<R_proj) = M_dyn. With the M_dyn of the file (G M_dyn/σ²R between 8 and 15, already flagged in 809), one gets M200 = 0.9 to 20·10¹⁴ M☉. Antlia (NGC 3223) reaches 2·10¹⁵ M☉, with R200 = 2.7 Mpc. These values come from unreliable data taken as they are.
4. **Very low f_b of the groups**, between 0.007 and 0.026. This is a consequence of reading A (f_gas of 1 to 10 % of the baryons). With this f_b, (1 − f_b) ≈ 1 and the verdict is not sensitive to it.
5. **Robustness of the verdict.** It does not hinge on one pair of objects. The Q of the groups at R_proj is already barely below Q* (this is the 0.022 dex margin of 809-E1). Since Q grows towards the centre, almost all of each group goes above Q*. For the clusters, Q(5 kpc) exceeds Q* by a factor 1.7 to 9.3.
6. **Interpretation, with no effect on the verdict.** Q* corresponds to a radius of about 200 kpc for a galactic halo (variant 4), and the r_s of the groups (217 to 444 kpc) are of the same order. The criterion “soft if Q > Q*”, applied locally, therefore hardly distinguishes a galaxy from a group within a few hundred kpc. The separation of 809-E1 came from the choice of evaluation radius: R_last for the galaxies, R_proj or R500 for the frozen objects.

## Short summary

- Q* = 1.719·10⁻² M☉ kpc⁻³ (km/s)⁻³, set by UGC02487; Q*_low = 1.641·10⁻².
- **Clusters.** r_s = 8.4 to 40.5 kpc. Only A2255 and A3266 stay below 10 kpc; r_s,max = 40.5 kpc (A644).
- **Groups.** r_s = 217 to 444 kpc, i.e. 42 to 98 % of R_proj; N_g,30 = 9/9.
- **Verdict: FAILS.** Variants 1 to 3 (Q*_low, local density, Jeans σ) would also give FAILS. Variant 3 brings the groups down to 41–93 kpc but pushes the clusters to 40–49 kpc.
- Variant 4: the galaxies would be soft out to r_s,gal ≈ 80 to 213 kpc (median 206 kpc, i.e. 1.9 R200).
- Q is a criterion that mostly follows the radius scale. Applied as a profile, it leaves the cores of groups soft over hundreds of kpc.
