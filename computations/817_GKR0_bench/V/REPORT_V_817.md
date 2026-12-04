# Study 817: report of the independent checker (V)

Written on 2 December 2026. V read no E folder (neither `817_GKR0_bench/E/` nor any other). The only specification followed: `PROTOCOL_817.md`, to the letter.

**Sources read by V.**
- V reports and scripts of 799, 801, 813, 816. Studies 771 and 788 are not on disk: for them, V reasoned from the article (`787_article/article/le_temps_qui_pese_article.tex`).
- Unreliable data:
  - SPARC (MRT and rotmod);
  - `gastaldello07_table4.csv` and `xcop_eckert19.csv`;
  - Di Teodoro 2023 in the 2nd extraction of 812 (`diteodoro23_ar5iv_2nd_extraction.csv`, columns logMs_dec, logMgas, logMh, logc);
  - Brouwer 2021, Fig-3 (4 bins and covariance).

**Execution.** `python3 -I -B`, numpy 2.5.3, scipy 1.18.1, nothing in /tmp.

| File (in `817_GKR0_bench/V/`) | Content |
|---|---|
| `base817.py` | constants of the protocol, law (stable forms), closed ΔP_pol, criterion f, NFW, Dutton–Macciò, Moster, holding scan (coverage, R_eq) |
| `s0_controles.py` → `.out` | closed ΔP = form of the protocol = quadrature; g_c*/g_D |
| `sB_fit.py` → `sB_fit_Ud0.5.out`, `sB_fit_Ud0.6.out`, `fits_Ud*.npz` | NFW fits of the 175 galaxies |
| `sB_robustness.py` → `sB_robustness.out`, `sB_res.npy`; `sB_convergence.py` → `.out` | B: main, V1, V2, V3, information |
| `sC_super.py` → `.out` | C |
| `sD_groups_clusters.py` → `.out`; `sD2_analytique.py` → `.out` | D, and numerical check of D2 |
| `sE_kids.py` → `.out`, `relation_E.npz` | M200(M_b) relation and KiDS |
| `sF_cosmo.py` → `.out` | F |
| `sI_info.py`, `sI_degeneracy.py`, `sI_scan_lw.py` → `.out` | information (no effect on the verdict) |

**Common conventions.**
- Constants of the protocol. ρ_crit (H0 = 67.4) = 8.533×10⁻²⁷ kg/m³, and σ_w(100 pc) = 5.966×10⁵ Pa·m.
- Criterion: f(R) = [ΔP_pol(g_b) − g_b p_c]/4πG − 2σ_w/R, with p_c = G M_c(<R)/R²; if p_c > g_D, f = −∞ (failure).
- ΔP_pol is taken in the form of the protocol, rewritten without cancellation. It agrees with the form of the protocol to 7×10⁻¹³ and with the quadrature ∫₀^{g_b} g_D dg′ to 5×10⁻¹². g_c*/g_D is 0.6687 / 0.6730 / 0.6877 / 0.7406 / 0.8898 / 0.9841 for g_b/a0 = 10⁻³ … 100, which recovers 816.
- Condensate halo: M_NFW up to 3R200 (whole halo, f_c = 1), then M_NFW(3R200) + (4π/3)(R³ − 27R200³)δΩ_cρ_crit.
- Grid of 4000 logarithmic points, R_eq refined by bisection. Check at 16 000 points: f_cov and median R_eq unchanged.

**Declared readings.** The protocol does not fix them; they are not departures.
1. **Bounds of the fit.** log c is bounded to [−0.5; 2.5], a bound never reached. Five galaxies (CamB, NGC4389, PGC51017, UGC02455, UGC07577; none of Q = 1) hit log M200 = 8.
2. **Variant V1.** c = c_DM(M200), mean value, without fitting.
3. **Haloes of C.** log M_h of table 3 is read as M200 (200ρ_crit, H0 = 67.4).
4. **Relation of E.**
   - “Regression of the median” is read as a quantile regression at 0.5 (least absolute deviations, exact solution by linear programming).
   - log M_b means M_b,last, the only baryonic mass defined in B.
   - The choice total M_b = 0.5 L[3.6] + 1.33 M_HI is given for information.
5. **Range in R for E and F.** The protocol does not specify it. V takes [3R_M; 30R200], as in C, and sets R_eq = 0 if nothing holds.
6. **KiDS.**
   - Radii and masses are taken as they are (h70 units), haloes at H0 = 67.4.
   - K = 4G M☉/pc² = 5.5767×10⁻¹³ with the constants of the protocol (801: 5.5795×10⁻¹³, i.e. 0.05 %).
7. **Variant 1.5M\* of F.** The halo is the relation of E evaluated at M_b = 1.5M*.

---

## A. Black holes and Solar System (analytic)

**Method.** Inventory of the terms of GKR-0, compared with the ingredients of results 771 and 788 as stated in the article, then numerical bound (`sI_info.out`, part 4).

**(i) κ = 0: removal of v_μ.**
- v_μ enters only through L_v = −(c²λ_C²/2)κλ(u)|(∂ + iv)Ψ|² + its own terms.
- This coupling vanishes:
  - in the frozen phase (λ = 0);
  - and, in the soft phase, for a single-stream flow (u = v_s), because the spring force is −(κ/2)∇[λ|u − v_s|²].
- κ therefore acts only for a **multi-stream condensate in the soft phase** (virialised halo; protection energy (3/2)κλρσ²).
- Neither of the cited results depends on it:
  - **771**: γ = β = 1, ξ = 0, α₁ = −4α and α₂ = 0 come from the khronometric block alone, with β = 0 and λ_kh = α/(1 − 2α). The “no plateau” comes from the double filtering of Stage II; neither Ψ nor v_μ enters;
  - **788**: the matching of the static black hole rests on the khronometric block, the stiffness Λ_soft of the smoothing (soft phase), and the coupling L_TΨ with a **single-stream** flow (radial free fall, static condensate beyond the sonic radius) in the frozen phase. In both cases, κλ|…|² vanishes.
- Removing v_μ removes 3 degrees of freedom (9 → 6) and the second-class pair (π_v⊥, C_v). This does not affect the sectors used.

**(ii) Gauss correction (P_vac = λq, −D·q ≥ 0).**
- Where λ = 1, the constraint is identical to that of the article. Where λ = 0, P_vac = 0 and General Relativity with cold dust is recovered.
- The Solar System is therefore unchanged in both phases:
  - **frozen**: exact General Relativity, γ = β = 1, without Stage II;
  - **soft**: computation of 771 unchanged.
- The only difference is the boundary layer of 801 (6 to 12 % deficit over δ ≈ 2√(Rℓ_w)), which exists only close to a wall. For ℓ_w = 100 pc and a wall at R ≳ 30 kpc, δ ≈ 3.5 to 5 kpc: the Sun, at 8 kpc, is outside it.
- Around a black hole, the nearest wall is at the galactic scale, so 788 is not affected.

**(iii) ΔL_self = +(1/8πG)λ²|g_c|².**
- It contains only Φ_c (the condensate's own field) and λ.
- It vanishes in the frozen phase (λ = 0), hence in clusters and around frozen M87*.
- It modifies only the equation of Ψ (self-gravity, see 816 A3).
- Its contribution to T_μν is of order |g_c|²/8πG ~ (Φ_c/c²)·ρ_c c², i.e. of order v²/c² relative to ρ_c c².
- In the soft phase near a black hole, g_c is the field of the **condensate alone**: it is negligible compared with Λ_soft ≈ 1.57 Pa, which sets r_eq.

**(iv) Numerical bound (ρ_c ≤ 0.01 M☉/pc³ = 6.77×10⁻²² kg/m³; uniform sphere, upper bound).**

| | r | g_c (m/s²) | g_c/g_☉ | \|Φ_c\|/c² | \|g_c\|²/8πG in units of ρ_c c² | induced acceleration via T_μν |
|---|---|---|---|---|---|---|
| Earth | 1 AU | 2.8×10⁻²⁰ | 4.8×10⁻¹⁸ | 2.4×10⁻²⁶ | 7.9×10⁻²⁷ | 2.2×10⁻⁴⁶ m/s² |
| Saturn | 9.58 AU | 2.7×10⁻¹⁹ | 4.2×10⁻¹⁵ | 2.2×10⁻²⁴ | 7.2×10⁻²⁵ | 2.0×10⁻⁴³ m/s² |
| Neptune | 30.1 AU | 8.5×10⁻¹⁹ | 1.3×10⁻¹³ | 2.1×10⁻²³ | 7.1×10⁻²⁴ | 6.1×10⁻⁴² m/s² |

There are two levels of bound.
- **Direct effect** (energy of ΔL_self as a source of the metric): ≤ 2×10⁻⁴³ m/s² at Saturn, i.e. ~10⁻³⁹ g_☉.
- **Widest bound**: even if ΔL_self redistributed all the local condensate, its field would not exceed its full Newtonian field, 2.7×10⁻¹⁹ m/s² at Saturn. This is 10 times less than the already published Stage II residual (3×10⁻¹⁸ m/s²) and far below the Cassini and ephemeris bounds.
- **Time scale.** The self-gravity of dust at 0.01 M☉/pc³ acts over 1/√(Gρ_c) ≈ 150 Myr, and on Jeans scales far larger than the Solar System. Since Ψ does not feel the Sun in the soft phase (816 A3-ii), no local accretion is induced.

**Verdict A: MET, status D** (conditional on 771 and 788, not reread on disk, and on 801 and 816 A3). This holds in both phases.

---

## B. The 175 SPARC galaxies

**Method.**
- Fit of V_obs by V² = V_bar² + V²_NFW, minimising χ² + [(log c − log c_DM)/0.11]², on a 0.02 dex × 0.01 dex grid refined by L-BFGS-B.
- For R ≥ R_last, g_b = G M_b,last/R², which equals V_bar²/R at R_last. The “data” branch below R_last plays no role, since the explored range starts at R_last.
- Explored range: R ∈ [R_last; 30R200], with ℓ_w = 100 pc and δ = 1.

**Analytic first.**
- In deep MOND, with x = R/R_M, the condition f > 0 reads μ(R) ≡ M_c(<R)/M_b < (2/3)x − τx³, where τ = 0.02531 ℓ_w/R_M.
- The maximum is **μ_max = (4/9)x\***, reached at x\* = √(2/9τ). At ℓ_w = 100 pc:
  - R_M = 1 kpc (M_b ≈ 10⁹): μ_max ≈ 4.2 (R ≈ 9 kpc);
  - R_M = 15 kpc (M_b ≈ 2×10¹¹): μ_max ≈ 16 (R ≈ 540 kpc).
- **Degeneracy at R_last.** If the curve follows the law, the fitted halo reproduces the phantom mass: p_c(R_last) ≈ g_D. But the threshold is g_c* ≈ 0.67–0.74 g_D. A fitted halo therefore almost always fails at R_last; holding can only come from the NFW extrapolation beyond R_last, and it is capped by the tension for small R_M.
- Prediction: low f_cov, increasing with mass, and close to 0.9 without tension.
- Check (`sI_degeneracy.out`): at R_last, p_c/g_D has median 0.93 (Q = 1) against a median threshold of 0.68; only 21 % of the Q = 1 galaxies have p_c < g_c* at R_last.

**Results** (`sB_robustness.out`):

| Case | f_cov (175) | f_cov (Q = 1) | median R_eq (covered) | Failures: p_c > g_D everywhere / f ≤ 0 everywhere / mixed |
|---|---|---|---|---|
| **Main** (Υ_d = 0.5; fitted halo; 100 pc) | **66/175 = 0.377** | **30/99 = 0.303** | **53.9 kpc** (median R_eq/R200 1.09) | 6 / 33 / 70 |
| V1: Moster halo | 9/175 = 0.051 | 6/99 = 0.061 | 36.3 kpc | 8 / 51 / 107 |
| V2: ℓ_w = 30 pc | 82/175 = 0.469 | 39/99 = 0.394 | 99.5 kpc | 6 / 21 / 66 |
| V3: Υ_d = 0.6 (fit redone) | 79/175 = 0.451 | 39/99 = 0.394 | 63.9 kpc | 4 / 26 / 66 |
| info: δ = 10 | 0.377 | 0.303 | 53.9 kpc | — |
| info: no tension (ℓ_w → 0) | 0.914 | 0.919 | 2.55 Mpc | — |

- By mass bin (main, Q = 1):

| log M_b | 8.5–9.5 | 9.5–10.5 | 10.5–11 | 11–12 |
|---|---|---|---|---|
| f_cov | 0.04 | 0.19 | 0.45 | 0.68 |

- The covered galaxies have median η 0.69, against 0.17 for the uncovered ones. At R_last, they have median g_obs/g_law of 0.70: **coverage selects the galaxies that the law overestimates**, which further weakens the consistency (information).

**Verdict B: NOT MET.** f_cov = 0.377 over the 175 galaxies and 0.303 over Q = 1, against a threshold of 0.9. No variant comes close to 0.9.

Cause: at R_last, the fitted halo carries p_c ≈ g_D > g_c* (halo / phantom-mass degeneracy). Beyond, the tension (ℓ_w = 100 pc) caps μ at (4/9)x*, which dooms mostly the low-mass galaxies.

---

## C. Super-spirals (Di Teodoro et al. 2023, table 3)

**Method.** M_b = 10^logMs_dec + 10^logMgas, point-like; NFW (log M_h, log c) up to 3R200, then the background (δ = 1); R ∈ [3R_M; 30R200], ℓ_w = 100 pc.

**Analytic.** We compare μ_halo(R\*) with μ_max = (4/9)x\*. The ratio μ_halo(R\*)/μ_max is below 1 for NGC0338 (0.68), NGC2599 (0.56), NGC2713 (0.45) and UGC02849 (0.96), and is 1.04 for NGC2862. These are exactly the objects that hold numerically (NGC2862 barely: margin 1.001). The others have ratios from 1.09 to 2.2.

**Results** (`sC_super.out`):

| Object | log M_b | log M200 | η | max margin | Holds | R_eq (kpc) |
|---|---|---|---|---|---|---|
| NGC0338 | 11.25 | 12.1 | 0.90 | 1.51 | yes | 730 |
| NGC1167 | 11.25 | 12.7 | 0.23 | 0.49 | no | – |
| NGC1324 | 11.24 | 12.6 | 0.28 | 0.57 | no | – |
| NGC2599 | 10.96 | 11.7 | 1.17 | 1.85 | yes | 470 |
| NGC2713 | 11.52 | 12.2 | 1.33 | 2.23 | yes | 1309 |
| NGC2862 | 11.33 | 12.4 | 0.55 | 1.001 | yes | 501 (R1 = 457) |
| NGC5440 | 11.28 | 12.6 | 0.30 | 0.62 | no | – |
| NGC5533 | 11.02 | 12.2 | 0.42 | 0.80 | no | – |
| NGC5635\* | 11.24 | 13.4 | 0.04 | 0.23 | no (p_c > g_D everywhere) | – |
| NGC5790 | 11.53 | 12.7 | 0.43 | 0.83 | no | – |
| UGC02849 | 11.26 | 12.3 | 0.59 | 1.08 | yes | 582 |
| UGC02885 | 11.30 | 12.5 | 0.40 | 0.77 | no | – |
| UGC08179 | 11.50 | 12.6 | 0.50 | 0.95 | no | – |
| UGC12591\* | 11.61 | 14.0 | 0.03 | 0.12 | no (p_c > g_D everywhere) | – |
| UGC12811 | 11.62 | 12.8 | 0.42 | 0.84 | no | – |

\* Decomposition judged “extremely uncertain” by the authors.

- **5/15 hold**, and 5/13 excluding NGC5635 and UGC12591.
- Information: 10/15 at ℓ_w = 30 pc; 13/15 without tension; 10/15 with log M200 lowered by 1σ; 12/15 with −0.3 dex.
- UGC02885 holds with the fitted SPARC halo (B), but not with that of table 3 (log M200 = 12.5 against 12.59, and c = 7.9 against 7.6): the result is sensitive to the halo.

**Verdict C: NOT MET** (5/15 < 13). Cause: M_c(<R\*)/M_b exceeds μ_max ≈ 16 to 20 for 10 objects, by a factor 1.09 to 2.2 (8 to 12 for the two doubtful objects).

---

## D. Groups and clusters

**Method.** Models of 813 (groups, μ = 0, selection M_law/M_D < 0.8, R ∈ [10 kpc; r_D]) and of 816 (X-COP, gas 0.15 M_NFW, condensate 0.85 M_NFW, R ∈ [10 kpc; R200]), at ℓ_w = 100 pc.

**Results** (`sD_groups_clusters.out`).
- **Groups: 14 selected** (NGC5129 and RGH80 excluded), **14/14 frozen**, all with p_c > g_D everywhere. min p_c/g_D ranges from 1.43 to 2.93, and min p_c/g_c\* from 2.11 to 3.57, as in 816.
- The two excluded groups are frozen too. Without tension, all 16 remain frozen.
- **Clusters: 12/12 frozen**, with p_c > g_D everywhere. min p_c/g_D ranges from 1.20 to 1.41.
- Analytic: holding with p_c/g_b = 5.67 would require g_b < 0.0138 a0. But g_b(R200) ranges from 0.038 to 0.052 a0.

**D2 (analytic, checked numerically in `sD2_analytique.out`).**
1. With ΔL_self, E(q;1) = 4πG U₁(q + p_c) − (g_b + p_c)q − ½q² − ½p_c², from the article (l. 145 and 294) and 816.
2. ∂E/∂q = g_N(q + p_c) − g_b, where g_N(P) is the Newtonian component associated with the polarisation P, increasing in P.
3. For p_c > g_D(g_b), we therefore have ∂E/∂q > 0 for all q ≥ 0. Positivity is active (q\* = 0), and:
   **E_eff(1) − E_eff(0) = 4πG U₁(p_c) − ½p_c² = ∫₀^{p_c}[g(P) − P]dP > 0**, since g(P) − P = g_N(P) > 0.
4. This quantity grows with p_c. Its value at p_c = g_D is g_b g_D − ΔP_pol > 0, since ΔP = ∫₀^{g_b} g_D < g_b g_D.
5. Direct minimisation over q ≥ 0 gives back these values to all printed decimals (g_b = 0.01 to 10 a0, p_c/g_D = 0.5 to 3).

Consequence:
- the driving pressure on the wall, −[E_eff(1) − E_eff(0)], is **negative** (inwards) at every point where p_c > g_D, and the tension 2σ_w/R adds to it;
- according to 799 (A1), the energy is linear in the position of the wall: there is neither barrier nor pinning, the ratchet does not oppose translation, and the retreat velocity is linear in the bias, with no threshold;
- **an inherited soft domain, embedded in a medium where p_c > g_D everywhere, is therefore reconquered**, whatever its history. It suffices to observe p_c > g_D, which holds for 14/14 groups and 12/12 clusters.

Reservations (799): thin-wall dynamics, Π_c at Ṙ = 0, no dry friction.

**Verdict D: MET** (14/14 and 12/12 frozen; D2 established, status D conditional on 799).

---

## E. KiDS lensing (Brouwer et al. 2021, fig. 3)

**M200(M_b) relation obtained** (median regression, SPARC Q = 1, N = 99, Υ_d = 0.5):

> **log M200 = 5.3168 + 0.6179 log M_b,last** (M_b from 3×10⁸ to 3.6×10¹¹ M☉)

- Median absolute deviation: 0.27 dex. Residuals at 16 and 84 %: −0.33 / +0.44 dex. 49 points above the line, 48 below.
- Medians per bin (log M_b, median of log M200, value of the line):

| log M_b | 7.5–9 | 9–10 | 10–10.5 | 10.5–11 | 11–11.8 |
|---|---|---|---|---|---|
| median of log M200 | 10.97 | 11.18 | 11.50 | 11.98 | 12.40 |
| line | 10.72 | 11.21 | 11.55 | 11.98 | 12.26 |

- Variants (information):
  - least squares: 5.78 + 0.578 log M_b;
  - Q = 1, 2 and 3: 3.96 + 0.742 log M_b;
  - total M_b (0.5 L + 1.33 M_HI): 5.07 + 0.645 log M_b.
- η = M_b/(f_b M200) along the relation is 0.13 (10^9.5), 0.33 (10^10.56) and 0.50 (10^11).

**Chain of 801.**
- g = 4G·ESD_t/bias, with the full covariance (√diag C = error; diag(bias_cov) = bias² to 10⁻⁴), N = 60.
- χ²_L = **257.39**, against 257.6 for 801-V: the chain is reproduced.

| Bin log M* | log M200 (SPARC) | c | max margin | R_eq | log M200 (Moster) | max margin (Moster) |
|---|---|---|---|---|---|---|
| 9.40 | 11.195 | 10.1 | 0.701 | **0** | 11.180 | 0.711 |
| 10.45 | 11.844 | 8.67 | 0.740 | **0** | 11.883 | 0.709 |
| 10.70 | 11.999 | 8.36 | 0.788 | **0** | 12.304 | 0.541 |
| 10.90 | 12.122 | 8.13 | 0.907 | **0** | 12.778 | 0.381 |

- **No bin holds.** GKR-0 therefore reduces to the frozen phase, G(M_b + M_c)/R², at all measured R (35 kpc to 2.6 Mpc).

| Halo | χ²_L | χ²_GKR0 | **Δχ²** |
|---|---|---|---|
| **SPARC (main)** | 257.39 | **749.07** | **+491.7** |
| Moster (variant) | 257.39 | 716.82 | +459.4 |
| SPARC, total M_b (info) | 257.39 | 700.92 | +443.5 |

- Per bin (diagonal blocks, information): L gives 92.9 / 58.6 / 54.5 / 66.4; GKR-0 gives 132.1 / 174.7 / 229.9 / 298.9.

**Verdict E: NOT MET** (Δχ² = +491.7 > 10). Cause: the SPARC median relation gives μ too large for the wall at ℓ_w = 100 pc at all KiDS masses (margin 0.70 to 0.91). GKR-0 then falls back on a frozen halo, already excluded in 801 (F: 631).

---

## F. Cosmology

**Method.**
- Baldry 2012 converted to h = 0.674: M* = 10^10.693, φ₁ = 3.535×10⁻³ Mpc⁻³, φ₂ = 7.052×10⁻⁴ Mpc⁻³, and dn/dlog M = ln10·e^{−x}[φ₁x^{α₁+1} + φ₂x^{α₂+1}].
- Trapezoidal integration with a step of 0.025 dex over [10⁸; 10^11.5].
- R_eq comes from the relation of E, with c_DM, ℓ_w = 100 pc and R ∈ [3R_M; 30R200].

**Results** (`sF_cosmo.out`):

| Case | δ = 1 | δ = 10 | Masses that hold |
|---|---|---|---|
| **M_b = M\* (main)** | **Q = 1.30×10⁻⁴; Δσ8/σ8 = 9.7×10⁻⁶** | Q = 1.27×10⁻⁴ | log M* ≥ 11.15 only (R_eq = 0.57 Mpc at 11.25 and 1.10 Mpc at 11.5) |
| M_b = 1.5M\* | Q = 6.8×10⁻⁴; Δσ8/σ8 = 5.1×10⁻⁵ | Q = 6.1×10⁻⁴ | log M* ≥ 10.975 |

- Convergence: with a step of 0.0125 dex, Q = 1.289×10⁻⁴ (difference of 0.9 %).
- **Fragility (information)**: Q is carried entirely by the holding threshold log M* ≈ 11.15 and by R_eq³ (≈ 1 Mpc). A 15 % agreement between E and V is therefore uncertain for this quantity.
- Information: Q = 2.9×10⁻³ (ℓ_w = 30 pc), 0 (Moster halo), and **3.08 without tension** (percolation).

**Verdict F: MET** (Q = 1.3×10⁻⁴ < 0.1; Δσ8/σ8 = 9.7×10⁻⁶ ≤ 0.02). It is met **for the wrong reason**: almost no galaxy holds, which is the failure of B, C and E.

---

## Information (no effect on the verdict)

**Ellipticals and discs** (same M_b; Moster halo for the elliptical, SPARC relation for the disc; `sI_info.out`, part 3):

| log M_b | max margin, elliptical | max margin, disc | R_eq elliptical / disc |
|---|---|---|---|
| 9.0 – 10.5 | 0.63 – 0.71 | 0.70 – 0.74 | 0 / 0 |
| 11.0 | 0.30 | 0.90 | 0 / 0 |
| 11.25 | 0.20 | 1.09 | 0 / 567 kpc |
| 11.5 | 0.13 | 1.34 | 0 / 1095 kpc |

- The qualitative prediction of the guiding idea is indeed present: above ~10^10.5, ellipticals are more frozen than discs of the same mass.
- But at ℓ_w = 100 pc, only discs with log M_b ≥ 11.2 hold.

**Distribution of η = M_b,last/(f_b M200) over SPARC**:

| Sample | median | 16 % / 84 % | η > 1 | η < 0.1 |
|---|---|---|---|---|
| 175 galaxies | 0.250 | 0.056 / 0.757 | 13 % | 27 % |
| Q = 1 | 0.238 | 0.057 / 0.648 | — | — |
| covered | 0.69 | — | — | — |
| not covered | 0.17 | — | — | — |

η grows with mass: median 0.12 to 0.13 below 10^9.5, and 0.59 above 10¹¹.

**Scan in ℓ_w** (`sI_scan_lw.out`), to guide a correction:

| ℓ_w (pc) | B f_cov (175 / Q = 1) | C | E Δχ² | F Q (δ = 1) |
|---|---|---|---|---|
| 100 | 0.377 / 0.303 | 5/15 | +492 | 1.3×10⁻⁴ |
| 30 | 0.469 / 0.394 | 10/15 | +342 | 2.9×10⁻³ |
| 10 | 0.549 / 0.485 | 12/15 | +152 | 0.022 |
| 3 | 0.663 / 0.636 | 13/15 | +47 | 0.125 |
| 1 | 0.737 / 0.747 | 13/15 | +33 | 0.41 |
| 0.5 | 0.760 / 0.768 | 13/15 | +29 | 0.72 |
| → 0 | 0.914 / 0.919 | 13/15 | — | 3.08 |

**No value of ℓ_w satisfies B, C, E and F at once**: B and E still fail at 0.5 pc, and F fails as soon as ℓ_w ≲ 3 pc.

---

## Global verdict

| Part | Verdict | Key numbers |
|---|---|---|
| **A** | **MET** (D, conditional on 771, 788, 801, 816) | κ acts only for a multi-stream condensate in the soft phase; ΔL_self zero in the frozen phase and of order v²/c²; at Saturn, g_c ≤ 2.7×10⁻¹⁹ m/s² at the widest, direct effect via T_μν ~ 2×10⁻⁴³ m/s² |
| **B** | **NOT MET** | f_cov = 0.377 (66/175) and 0.303 (30/99, Q = 1); median R_eq 53.9 kpc; V1 0.051, V2 0.469, V3 0.451; without tension 0.914 |
| **C** | **NOT MET** | 5/15 (5/13 excluding NGC5635 and UGC12591) |
| **D** | **MET** | 14/14 groups and 12/12 clusters frozen (p_c > g_D everywhere); D2 proved: E_eff(1) − E_eff(0) = ∫₀^{p_c} g_N dP > 0, retreat without pinning (799) |
| **E** | **NOT MET** | relation log M200 = 5.317 + 0.618 log M_b; no bin holds; χ²_L = 257.4, χ²_GKR0 = 749.1, Δχ² = +491.7 (Moster: +459.4) |
| **F** | **MET** (by lack of holding) | Q = 1.30×10⁻⁴ (δ = 1), 1.27×10⁻⁴ (δ = 10); Δσ8/σ8 = 9.7×10⁻⁶; 1.5M*: Q = 6.8×10⁻⁴ |

### → BENCH NOT PASSED (B, C and E fail)

**Failing parts and causes.**
1. **B (SPARC).** There are two combined causes.
   - **Halo / phantom-mass degeneracy.** For a galaxy that follows the law, the ΛCDM fit attributes the phantom mass itself to the halo: p_c(R_last) ≈ g_D (median 0.93 g_D for Q = 1), above the threshold g_c* ≈ 0.68 g_D. Holding can only come from the NFW extrapolation beyond the last point.
   - **Tension at 100 pc.** It caps μ at (4/9)√(2/9τ) ∝ (R_M/ℓ_w)^{1/2} and dooms the dwarf galaxies (f_cov of 0.04 for Q = 1 between 10^8.5 and 10^9.5).
2. **C (super-spirals).** Same mechanism. The haloes of table 3 give μ(R\*) above μ_max by a factor 1.09 to 2.2 for 8 reliable objects out of 13.
3. **E (KiDS).** The SPARC median relation puts the four bins below the holding threshold (margin 0.70 to 0.91). GKR-0 degenerates into a frozen halo everywhere, hence Δχ² = +492.

**Proposed targeted correction (not applied).**
- The root cause is that the guiding idea measures the amount of condensate by a ΛCDM fit of the rotation curve. In the soft phase, this measurement is **degenerate by construction**: the condensate is part of the phantom mass, and any split between 0 and ρ_ph gives the same curve.
- A corrected bench should therefore:
  - take M_c(<R_last) from a quantity that the law does not reproduce, for example lensing beyond the wall or a history bound of the η type;
  - or leave μ(R_last) free between 0 and the phantom mass, and test only the region R > R_last.
- Reducing ℓ_w is not enough: B reaches at most 0.76 at ℓ_w = 0.5 pc, and F fails (Q ≥ 0.1) as soon as ℓ_w ≲ 3 pc. The bench requires a mechanism that limits R_eq at large distances (a wall that holds near the galaxy, but not at the Mpc) **without** raising the threshold near R_last.
- One lead to evaluate is the pressure Π_c ≈ 0.97 ρ_cσ² of the outer frozen halo (799), absent from the GKR-0 criterion.

**Agreement to check with E**: f_cov within ±3 galaxies (V: 66 and 30); median R_eq within 10 % (V: 53.9 kpc); Q within 15 % (V: 1.30×10⁻⁴, fragile quantity); χ² within 5 % (V: 257.4 and 749.1); verdicts.
