# Report V — study 843: conservative edge R_G (“Gauss”)

V, 2 Dec. 2026. Independent computation from `PROTOCOL_843.md` and `PROTOCOL_838.md`. I read no E/ file.

**Code** (in `V/`)
- `v843.py`: crossings M_ph = M_real, R_G (two readings), model G, parts B and C.
- `v843_A.py`, `v843_A2.py`: part A (masses of the protocol, scan, edgeless window).
- `v843_run.py`: parts B and C (`ext` = main reading, `int` = variant).
- `v843_C2.py`: diagnosis of the edgeless SPARC galaxies, and variant M_b = 1.3 M_*.
- Modules taken as they are from my V/838 and V/839 (only the path changes): `v838.py` (projected ΔΣ, sphere truncated at 20 Mpc, BBKS two-halo term, ST bias), `vbase.py`, `v837cos.py`.

**Outputs**: `run_A.out`, `run_A2.out`, `run_ext.out`, `run_int.out`, `run_C2.out`. Run with `python3 -I -B`, numpy/scipy only.

**Continuity check**: χ²(L) gives back V/838 exactly, i.e. D1 20.70 / 18.61, D2 105.78 / 128.76 and D3 249.30 / 258.82 (b ST / b = 0).

**Definitions**
- M_ph(r) = g_law(G M_b/r²) r²/G, with point-like baryons (838 convention).
- M_real(r) = M_b + M_NFW(<r). Moster z = 0 halo with M_* = M_b/1.3, c from Dutton–Macciò, R200 on ρ_c(0).
- D(r) = M_ph − M_real.

## 0. Main ambiguity: D(r) generally has two zeros

Near the centre, M_ph − M_b ≈ a0 r²/G, whereas M_NFW ≈ 2π ρ_s r_s r². M_ph therefore slightly exceeds M_real at small r: the ratio is 1.02 to 1.18 at 0.01 R200.

The typical profile has three regions:
1. M_ph > M_real at the centre;
2. a **first descending zero** (0.03 to 0.19 R200);
3. a trough (minimum around 0.2 R200), then an **ascending zero**, beyond which M_ph > M_real everywhere (M_ph ∝ r against M_NFW ∝ ln r).

Readings adopted:
- **Main reading (`ext`)**: R_G = last ascending zero. It is the edge beyond which the law would create mass at every radius, and the only zero that matches the picture of the protocol (“the soft phase stops where…”).
- **Variant (`int`)**: R_G = first zero from the centre, literal reading of “the domain stops at the radius where M_ph = M_real”.

**Edgeless cases.** There are masses where M_ph > M_real **everywhere** (no zero), flagged as the protocol asks (§1, §3).

## 1. Part A — R_G/R200 (M_b = 1.3 M_*, `ext` reading)

| galaxy | log M_b | log M200 | R200 [kpc] | zeros [kpc] | **R_G/R200** (ext) | R_G/R200 (int) |
|---|---|---|---|---|---|---|
| **Mean KiDS, log M_gal = 10.69** | 10.690 | 12.066 | 222.5 | 17.5 ↓; 137.2 ↑ | **0.617** (137 kpc) | 0.079 |
| KiDS −0.2 dex (10.49) | 10.49 | 11.798 | 181.2 | 31.5 ↓; 45.3 ↑ | 0.250 | 0.174 |
| KiDS +0.2 dex (10.89) | 10.89 | 12.476 | 304.8 | 10.2 ↓; 504 ↑ | 1.653 | 0.034 |
| log M_* = 9 | 9.114 | 10.997 | 98.0 | 3.9 ↓; 96.3 ↑ | **0.982** | 0.039 |
| log M_* = 10 | 10.114 | 11.499 | 144.0 | 27.0 ↓; 30.5 ↑ | **0.212** | 0.188 |
| log M_* = 10.5 | 10.614 | 11.949 | 203.4 | 21.3 ↓; 89.8 ↑ | **0.441** | 0.105 |
| log M_* = 11 | 11.114 | 13.030 | 466.2 | 2285 ↑ (only zero; M_ph < M_real inside) | **4.90** | 4.90 |

**Scan** (`run_A.out`, `run_A2.out`). R_G/R200 is not monotonic:
- 5.0 at log M_* = 7, then 0.98 at 9, then 0.21 at 10.0;
- **no edge for log M_* ∈ [10.02; 10.36]**. In this window, M_ph > M_real everywhere, with a minimum of the ratio of 1.000 to 1.021, reached around 0.2 R200: the two zeros merge and then disappear;
- then 0.29 at 10.4, then 0.69 at 10.6, 1.87 at 10.8, 4.9 at 11.0 and 60 at 11.6;
- finally, no zero up to 10⁵ kpc at log M_* = 11.8 (M_ph < M_real everywhere).

**D3 bins** (ext):

| bin (log M_*) | R_G [kpc] | R_G/R200 | remark |
|---|---|---|---|
| 9.4 | 71 | 0.63 | |
| 10.45 | 69 | 0.36 | |
| 10.7 | 300 | 1.12 | |
| 10.9 | 1176 | 3.06 | three zeros: 0.5, 6.3 and 1176 kpc |

**Physical reading.** The edge is not “emergent and stable”. It lies between 0.2 and 5 R200 depending on the mass, disappears in a 0.35 dex window around log M_* ≈ 10.2, and its position is very sensitive to the mass (±0.2 dex around the KiDS galaxy gives 0.25 to 1.65 R200). For the mean KiDS galaxy, M_ph/M_real stays between 0.88 and 1.03 up to R_G: **model G is almost ΛCDM everywhere**.

## 2. Part B — lensing

**Model G**: M_ph(r) for r ≤ R_G, then M_b + M_NFW(r). Continuity is automatic. The projection, the truncation, the two-halo term and the data are those of V/838.

**f_sat**: main = factor applied to the total model (1h + 2h) for R > 0.3 Mpc (convention of my V/839). Variant: factor on the one-halo term only.

Notation: G(f), L(f) and Λ(f) are the χ² with f_sat = f. N = 15, 15 and 60 for D1, D2 and D3.

### Main reading (`ext`), f_sat on the total
| set | b | G(1) | L(1) | Λ(1) | G(1.3) | L(1.3) | Λ(1.3) | G1−L1 | **G1.3−L1** | **G1.3−L1.3** |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | ST | 20.45 | 20.70 | 20.51 | 16.84 | 27.92 | 16.90 | **−0.25** | −3.86 | −11.08 |
| D1 | 0 | 24.54 | 18.61 | 24.58 | 20.10 | 20.73 | 20.14 | +5.93 | +1.49 | −0.63 |
| D2 | ST | 287.68 | 105.78 | 291.64 | 175.58 | 91.27 | 179.49 | +181.91 | **+69.81** | **+84.31** |
| D2 | 0 | 392.59 | 128.76 | 396.27 | 284.36 | 61.62 | 288.00 | +263.83 | +155.60 | +222.75 |
| D3 | ST | 338.71 | 249.30 | 612.05 | 288.40 | 251.97 | 694.30 | +89.41 | **+39.10** | **+36.43** |
| D3 | 0 | 409.87 | 258.82 | 671.94 | 334.21 | 193.76 | 723.13 | +151.05 | +75.39 | +140.46 |

**Information, restriction R ≤ 0.3 Mpc** (f_sat has no effect here), G − L with b ST: D2 +1.10, D3 +10.09.

**Variant with f_sat on the one-halo term only**, b ST:
- D1: G1.3 − L1 = −3.55 and G1.3 − L1.3 = −8.67;
- D2: +88.96 and +116.25;
- D3: +40.26 and +60.39.

**D1 mass ±0.2 dex**, b ST:
- log M = 10.49: G − L = +5.57 (f_sat = 1);
- log M = 10.89: G − L = −3.69.

D1 stays ≤ +10 with b ST, but reaches +11.49 with b = 0 at −0.2 dex.

### `int` variant (edge at the first zero)
- G equals Λ to within 0.1 (R_G = 0.5 to 24 kpc, below all points).
- D1: G − L = −0.19 (b ST, f_sat = 1).
- D2: +73.7 (f_sat = 1.3 against L(1)) and +88.2 (against L(1.3)).
- D3: +445 and +442.

### Criterion B (b ST, χ²(G) − χ²(L) ≤ +10)
- **D1: holds** in all readings (−0.25; −3.86; −11.08; `int` variant −0.19). With b = 0, +5.93. D1 does not discriminate: G, Λ and L are within 6 of each other.
- **D2, f_sat = 1.3: violated**, +69.8 against L(1) and +84.3 against L(1.3). It should be ≤ +10.
- **D3, f_sat = 1.3: violated**, +39.1 against L(1) and +36.4 against L(1.3).
- No reading (f_sat on 1h, b = 0, `int`) restores D2 or D3.

**B holds only on D1.** The reason is structural: for the mean KiDS mass, G ≈ Λ (χ² 287.7 against 291.6 on D2). The conservative edge removes the lensing signal that the law produces beyond ~140 kpc, whereas KiDS requires it. On D3, G does better than Λ (339 against 612) only because R_G is large for the two massive bins (1.1 and 3.1 R200).

## 3. Part C — SPARC

**Data**
- 175 galaxies and 3391 points.
- M_* = 0.5 L[3.6] (column 8 of the mrt), for the Moster z = 0 halo with c from Dutton–Macciò and ρ_c(0).
- M_b = V_bar² R/G at the last point, with V_bar² = V_gas|V_gas| + 0.5 V_disk|V_disk| + 0.7 V_bul|V_bul|.

**`ext` reading**
- **Galaxies with an edge (116)**: all their points are inside R_G.
  - The worst case is NGC3741: R_max/R_G = 0.65 (R_G = 10.8 kpc = 0.20 R200).
  - R_G/R200 ranges from 0.20 to 26, median 0.82.
- **59 galaxies (1124 points) have no edge**: M_ph > M_real at every radius.
  - These are mostly gas-rich galaxies (M_b/M_* from 1.4 to 21), for example NGC3198, NGC2403, IC2574, DDO170 and UGC00128.
  - The minimum excess, over [1 kpc; 10 Mpc], ranges from 0.3 % to 16 % (median 4.2 %).

| reading of the “edgeless” case | fraction of points inside R_G | criterion C (≥ 95 %) |
|---|---|---|
| no edge = unbounded soft domain (everything counts as inside) | **3391/3391 = 100.0 %** | holds |
| no edge = no conservative domain (nothing counts as inside) | 2267/3391 = **66.9 %** | **violated** |

**Other readings**
- M_b = max V_bar² R/G instead of the last point: identical results (100 % / 66.9 %).
- `int` variant: **87.4 %** if the edgeless galaxies are counted inside, 54.3 % otherwise. **C is violated** in both cases. 66 galaxies have points outside R_G, for example UGC05253 (R_G = 2.5 kpc).
- Information: M_b = 1.3 M_* (convention of part A) instead of the SPARC M_b gives 7 edgeless galaxies, and 99.88 % / 96.0 % of the points inside.

## 4. Verdict

| criterion | main reading (`ext`) | other readings |
|---|---|---|
| B, D1 | **holds** (−0.25) | holds everywhere with b ST |
| B, D2 and D3 (f_sat = 1.3, b ST) | **violated** (+69.8 / +84.3; +39.1 / +36.4) | violated everywhere |
| C | **100 %** if the absence of an edge means an unbounded domain; **66.9 %** otherwise | `int`: 87.4 % or 54.3 % |

Application of the grid:
- **GAUSS-YES** is excluded, since B is violated on D2 and D3.
- **GAUSS-PARTIAL** requires C to hold and B to hold only on D1: this is the case in the main reading if the edgeless galaxies are counted as inside.
- **GAUSS-NO** applies if the edgeless galaxies are counted outside (C = 66.9 %), or in the `int` variant (C = 87.4 %).

**V verdict: GAUSS-PARTIAL in the main reading (R_G = last ascending zero, absence of edge = unbounded domain), bordering on GAUSS-NO.**

- C holds only thanks to this reading of the edgeless case, which concerns a third of the SPARC points.
- The strict reading (“the law creates mass everywhere, so the conservative hypothesis is violated”) gives **GAUSS-NO**.
- In all cases, B clearly fails on KiDS, because the edge makes the model almost ΛCDM for galaxies of KiDS mass.

## 5. Ambiguities and readings flagged

1. **Choice of the zero**: two zeros (sometimes three) in general (§0). The first zero, around 0.03 to 0.19 R200, is merely an effect of the a0 r²/G term against the NFW core in r². I keep the last ascending zero; the `int` variant is given.
2. **Absence of an edge**: for log M_* ∈ [10.02; 10.36] with M_b = 1.3 M_*, and for 59 SPARC galaxies, M_ph > M_real everywhere. The protocol asks to flag it, but does not say how to count these points in part C. The verdict depends on it (PARTIAL or NO).
3. **Central excess**: even with an edge, M_ph > M_real at small radii (up to +18 % at 0.01 R200 for log M_* = 9). The hypothesis “creates no mass” is therefore satisfied only in the Gauss sense at the edge, not radius by radius.
4. **Point-like baryons**: this is the 838 convention. With an extended distribution, the central zone would change, as would the first zero. The outer zero would move little.
5. **f_sat**: applied to the total as main; the variant on the one-halo term only does not change the conclusion. Comparisons made against L(1) and against L(1.3), both are given.
6. **Sensitivity to the mass**: R_G/R200 goes from 0.25 to 1.65 for ±0.2 dex around the mean KiDS galaxy. An edge “without a constant” is therefore extremely dependent on the M_*–M_halo relation and on M_b.
7. **SPARC halo**: Moster with M_* = 0.5 L, but M_b taken from the rotation curve. The ratio M_b/M_* (up to 21 for the gaseous dwarfs) drives the absence of an edge. With M_b = 1.3 M_*, only 7 edgeless galaxies remain.
8. **Growth (D)**: ΛCDM by construction outside R_G. I did not recompute it, since the protocol does not make it a criterion.

## 6. Summary (10 lines)

1. D(r) = M_ph − M_real generally has two zeros: a first descending one at 0.03–0.19 R200, then an ascending one. I take R_G = the outer ascending zero; the `int` variant (first zero) is given.
2. A: R_G/R200 = 0.617 (137 kpc) for the mean KiDS galaxy (log M_gal = 10.69). For log M_* = 9 / 10 / 10.5 / 11: 0.98 / 0.21 / 0.44 / 4.90.
3. A: no edge (M_ph > M_real everywhere) for log M_* ∈ [10.02; 10.36]. R_G/R200 is not monotonic (5 at log M_* = 7, 60 at 11.6) and is 0.25 to 1.65 for ±0.2 dex around KiDS.
4. B, D1 (b ST): G 20.45 against L 20.70 (−0.25); f_sat = 1.3: 16.84 against 20.70 / 27.92. Holds. G ≈ Λ (20.51).
5. B, D2 (b ST, f_sat = 1.3): G 175.6 against L 105.8 / 91.3, i.e. **+69.8 / +84.3**. Violated; G ≈ Λ (179.5).
6. B, D3 (b ST, f_sat = 1.3): G 288.4 against L 249.3 / 252.0, i.e. **+39.1 / +36.4**. Violated. No reading (b = 0, f_sat 1h, `int`) saves D2 or D3.
7. C: 116 galaxies with an edge, all their points inside (worst R_max/R_G = 0.65). 59 gas-rich galaxies (1124 points) have no edge.
8. C = 100 % if the absence of an edge means an unbounded domain, 66.9 % otherwise. `int` variant: 87.4 % or 54.3 %.
9. The conservative edge makes the law almost ΛCDM for KiDS masses: it erases the lensing signal beyond ~140 kpc, which KiDS requires.
10. **V verdict: GAUSS-PARTIAL** (main reading; B holds only on D1, C holds), **bordering on GAUSS-NO** (strict reading of the edgeless case or `int` variant).
