# Report V — Study 841: the “rank 3 + degeneracy” rule

Checker V, 2 Dec. 2026. I applied `PROTOCOL_841.md` as written, also relying on protocols 832, 837, 839 and 840. **I read no E/ file.**

**Code taken over from my earlier V studies**
- zones of 832: `833_epoch_criterion/V/zones833.npz`;
- `vbase.py`, `v837cos.py` (BBKS, Sheth–Tormen, growth), `v838.py` (M_law) and `v839.py` (Rsp_of, eps_of_M): all taken from `839_splashback/V/`.

**A single change**, made by overriding in `v841.py` without touching the file of 839: the search interval for R200m goes from 1e-4 to 10 R200 instead of 0.2 to 10 R200. Without it, the 839 convention (halo defined on ρ_c(0)) fails at z ≥ 3, because R200m falls below 0.2 R200c there. See ambiguity 5.

**Continuity check**: over the range of 839 (10^10.5 to 10^13, z = 0, Γ = 1.5), I recover ε̄ = +0.1056, as in V/839 (+0.106).

**Files** (in `computations/841_layer_crossing/V/`)
- `v841.py` → `run_principal.out`: parts B, C and D;
- `v841_check.py` → `check.out`: continuity with 839 and contributions per mass bin;
- `C_res.npz`.

**Execution**: Python 3 -I -B, numpy and scipy only.

**Constants**: ħ = 1.054571817e-34; G = 6.674e-11; eV = 1.602176634e-19 J; a0 = 1.132e-10 m/s²; c = 2.998e8; ζ(3/2) = 2.612.

**Degeneracy threshold.** For m = 3.4 eV (6.061e-36 kg), s* = 2.612 m⁴/((2π)^{3/2} ħ³) = **1.908e-40 SI**. I checked n λ_th³ = 2.612 at the threshold.
- Variants: s* is 1.50e-40 for m = 3.2 eV and 6.79e-40 for m = 4.67 eV.

---

## Part A — Statements

Notation. The cold fluid is described by its Lagrangian sheet x(q, t). Through a point x pass N streams (preimages q_k), with velocities v_k and densities n_k. The coarse-grained dispersion is:

σ_ij = Σ_k w_k (v_k − v̄)_i (v_k − v̄)_j, with w_k = n_k / Σ n_k.

### A1 — Rank of σ_ij and number of crossed axes

**What is proved (D).**
- σ_ij is symmetric and positive semi-definite: it is a weighted sum of outer products.
- Its image is the space spanned by the {v_k − v̄}. The rank is therefore the dimension of the affine hull of the stream velocities, and it is at most min(N − 1, 3).
- The number of streams is odd (1, 3, 5…) away from caustics. Hence: single stream ⇒ rank 0; 3-stream wall ⇒ rank ≤ 2.

**What is indicative (I): rank = number of crossed axes in the ORIGAMI sense.**
- In the Zel'dovich approximation, v_k = (Ḋ/D)(x − q_k). The rank is therefore that of the affine hull of the preimages {q_k}.
- In a planar collapse, the preimages are aligned along the collapse axis: exact rank 1.
- In the generic 3D case, a wall has 3 preimages that are nearly but not exactly aligned. Its exact rank is then 2, with a very small second eigenvalue. The equality “wall = 1, filament = 2, halo = 3” therefore holds only for an **effective rank**, i.e. with a threshold on the eigenvalues. This threshold is not a pure number.
- **Counter-example: spherical collapse with radial orbits** (Fillmore & Goldreich 1984; Bertschinger 1985). All velocities at a point are radial, so σ_ij is of rank 1 throughout the halo. Yet ORIGAMI would count these particles as crossed along 3 axes, since radial orbits pass through the centre.
- Angular momentum or non-spherical accretion is needed to get rank 3.
- Classification reference: Falck, Neyrinck & Szalay 2012 (ApJ 754, 126), which counts crossings along Lagrangian axes and not the rank of σ_ij.

**Status: D for the bound rank ≤ N − 1; I for the identification of the rank with the number of crossed axes.**

### A2 — The edge of the rank-3 region is the splashback radius

- **(D, self-similar spherical model)** The edge of the multi-stream region of an isolated halo is the last caustic, i.e. the apocentre of the first orbit. This is the definition of splashback (Adhikari, Dalal & Chamberlain 2014; Diemer & Kravtsov 2014; More, Diemer & Kravtsov 2015). Outside, only the accretion stream passes (rank 0); inside, at least 3 streams pass.
- **(I) But in this same model, the interior is of rank 1 (radial), not 3.** Rank 3 requires a tangential dispersion.
  - Near the outer caustic, the two streams that meet have converging velocities, so that σ_ij becomes strongly anisotropic. The edge of effective rank 3 may lie inside R_sp.
  - The filaments that feed the halo (rank ≤ 2) cross R_sp.
  - The real splashback surface is not spherical (Mansfield, Kravtsov & Diemer 2017; Shandarin, Habib & Heitmann 2012 for the multi-stream field).
- **Status: D for “multi-stream edge = R_sp” (spherical); I for “rank-3 edge = R_sp”; O for a proof in generic 3D.**

### A3 — Single stream ⇒ σ_ij = 0 ⇒ rank 0 ⇒ frozen, whatever ρ/σ³

- **(D)** A single stream has distribution f = n δ³(v − u(x)). Hence σ_ij = 0 and the rank is 0. Rule (R) then declares the phase frozen, which follows from the definition of the rule.
- It is this clause that neutralises the difficulty raised in 840: with the amplified formula, Γ ∝ σ⁻² diverges when σ → 0, and n λ³ → ∞ satisfies (B).
- **Reservation (O).** Any residual microscopic dispersion (production velocity of the particle, primordial thermal dispersion) gives σ_ij = σ_th² δ_ij, which is **of rank 3 everywhere**, including in the linear universe. For the rule to keep a pure threshold, the rank must therefore be defined on the **inter-stream** dispersion only, multi-stream and coarse-grained, and not on the full tensor; or else a threshold must be accepted, which is no longer a pure number.
- **Status: D as a logical statement of the rule; O as physics**, since no mechanism in the action freezes a degenerate single stream.

---

## Part B — Zones of 832 (points and conventions unchanged, m = 3.4 eV)

| Zone | Rank (rule) | Result |
|---|---|---|
| **SPARC** (3391 points) | 3 by construction | **degenerate: 100.000 %**. The minimum of (ρ/σ³)/s* is 4.19. Same result with σ in the total potential, and at m = 3.2 or 4.67 eV (minimum 1.18). |
| **KiDS r < R_sp** (Γ = 1.5: 32 points out of 60) | 3 by construction | 832 convention (σ = 0 beyond R200): **100 %** degenerate. Extended NFW Jeans: **90.6 %**. The 3 non-degenerate points are at 413, 413 and 561 kpc, with (ρ/σ³)/s* = 0.77; 0.55; 0.30. Control r ≤ R200: 100 %. |
| | Γ = 0.5 (33 points) / Γ = 3 (29 points) | Extended Jeans: 90.9 % / 96.6 %; 832 convention: 100 % |
| **KiDS r > R_sp** (28 points) | 0 | frozen (case of 839). For information, 32 % of these points would be degenerate with extended Jeans: only (R) freezes them. |
| **Linear universe** P1 (244 points) | 0 | frozen, 100 % (σ = 0 everywhere) |
| **X-COP** P3 (26 points) | 3 | **non-degenerate: 100 %**. Maximum of (ρ/σ³)/s* = 0.78. Variant with derived ρ_c: 100 % (maximum 0.75). |
| **Groups** P4 (14 points) | 3 | **non-degenerate: 100 %**. Maximum 0.92; derived variant: maximum 0.72. At m = 3.2 eV: 92.9 %. |

### Lyman-α forest: mass in haloes (Sheth–Tormen, BBKS, σ8 = 0.811)

**Degenerate-halo criterion (main).** We take ρ̄ = 200 ρ_c(z) and σ = v_c(R200)/√2. Since ρ̄/σ³ ∝ ρ̄^{1/2}/M, each epoch has a mass M_deg(z) above which haloes are no longer degenerate:

| z | 0 | 0.5 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|---|
| log M_deg, mean density (main) | 12.94 | 13.06 | 13.19 | 13.42 | 13.60 | 13.74 | 13.86 |
| log M_deg, edge ρ_NFW(R200) | 12.25 | 12.41 | 12.58 | 12.85 | 13.05 | 13.19 | 13.30 |
| log M_deg, ρ(r_s) | 14.02 | 14.00 | 13.99 | 14.06 | 14.22 | 14.43 | 14.67 |

| z | Mass fraction in haloes ≥ 1e8 (rank 3) | Of which degenerate (mass), mean / edge | Frozen fraction (rank ≤ 2) | Haloes ≥ 1e9: mass fraction | Of which degenerate, mean / edge |
|---|---|---|---|---|---|
| 2 | 0.341 | 0.986 / 0.942 | 0.659 | 0.283 | 0.984 / 0.931 |
| 2.5 | 0.295 | 0.997 / 0.979 | 0.705 | 0.236 | 0.997 / 0.974 |
| 3 | 0.253 | 0.9996 / 0.994 | 0.747 | 0.194 | 0.9995 / 0.992 |
| 3.5 | 0.216 | 1.000 / 0.999 | 0.784 | 0.158 | 1.000 / 0.998 |
| 4 | 0.183 | 1.000 / 1.000 | 0.817 | 0.128 | 1.000 / 1.000 |
| 4.5 | 0.155 | 1.000 / 1.000 | 0.846 | 0.102 | 1.000 / 1.000 |
| 5 | 0.129 | 1.000 / 1.000 | 0.871 | 0.081 | 1.000 / 1.000 |

By number, the fraction of degenerate haloes is at least 0.99995 everywhere.

**Reading.** According to the rule, 13 to 34 % of the mass is soft at z = 2–5: these are the haloes, almost all degenerate. The remaining 66 to 87 % (filaments, walls, voids of the forest gas) are frozen.

### Criterion B

| Requirement | Result | Status |
|---|---|---|
| SPARC degenerate ≥ 99 % | 100 % | holds |
| X-COP non-degenerate ≥ 95 % | 100 % | holds |
| Groups non-degenerate ≥ 80 % | 100 % | holds |

**B HOLDS**, and keeps holding over the whole window m ∈ [3.2; 4.67] eV: SPARC 100 %, X-COP 100 %, groups ≥ 92.9 %.

---

## Part C — Growth

**Method**
- ε(M, z) = M_ph(R_sp)/[M_b + M_NFW(<R_sp)] − 1, computed as in 839: Moster z = 0, M_b = 1.3 M_*, c from Dutton–Macciò, M200c on ρ_c(0), R_sp from More+15 with Γ = 1.5 at z.
- ε̄(z) = ∫_{1e8}^{M_deg(z)} (dn_ST/dlnM) M F ε dlnM / ρ̄_m, with F = M_NFW(<R_sp)/M200.
- Growth: δ'' + (2 + dlnH/dlna) δ' = (3/2) Ω_m(a) μ δ, with μ = 1 + ε̄(z) linearly interpolated in z, and μ = 1 beyond z = 5.

### ε(M, z), main (Γ = 1.5)

| log M | 8 | 9 | 10 | 10.5 | 11 | 11.5 | 12 | 12.5 | 13 |
|---|---|---|---|---|---|---|---|---|---|
| z = 0 | −0.96 | −0.87 | −0.56 | −0.21 | +0.38 | +0.96 | +0.66 | +0.03 | −0.40 |
| z = 0.5 | −0.97 | −0.89 | −0.64 | −0.35 | +0.14 | +0.62 | +0.38 | −0.14 | −0.49 |
| z = 1 | −0.97 | −0.91 | −0.69 | −0.44 | −0.01 | +0.42 | +0.22 | −0.23 | −0.55 |
| z = 2 | −0.98 | −0.93 | −0.75 | −0.54 | −0.18 | +0.19 | +0.03 | −0.34 | −0.60 |
| z = 3 | −0.98 | −0.94 | −0.78 | −0.59 | −0.26 | +0.07 | −0.06 | −0.38 | −0.62 |
| z = 5 | −0.98 | −0.95 | −0.81 | −0.63 | −0.32 | 0.00 | −0.09 | −0.37 | −0.59 |

### ε̄(z) (weight ∫ n M F dlnM / ρ̄_m in brackets)

| Reading | z = 0 | 0.5 | 1 | 2 | 3 | 5 |
|---|---|---|---|---|---|---|
| **Main** | −0.003 (0.47) | **−0.089** (0.43) | **−0.128** (0.38) | **−0.127** (0.25) | −0.096 (0.15) | −0.044 (0.05) |
| M_min = 1e9 | +0.045 | −0.042 | −0.080 | −0.083 | −0.059 | −0.022 |
| Γ = 0.5 | +0.046 | −0.064 | −0.118 | −0.132 | −0.104 | −0.049 |
| Γ = 3 | −0.045 | −0.109 | −0.133 | −0.118 | −0.086 | −0.037 |
| Degeneracy at the edge | +0.003 | −0.064 | −0.104 | −0.121 | −0.096 | −0.044 |
| Halo defined at z (Moster 2013(z), DM14(z), ρ_c(z)) | −0.003 | −0.197 | −0.297 | −0.341 | −0.292 | −0.169 |
| M_b = f_b M200 (outside the protocol) | +1.87 | +1.36 | +1.03 | +0.59 | +0.34 | +0.11 |
| No degeneracy cut (up to 1e15) | −0.227 | −0.198 | −0.168 | −0.129 | −0.096 | −0.044 |

**Contributions to the main case per mass bin** (`check.out`). At z = 1:
- the dwarfs from 1e8 to 1e10.5 give −0.118;
- the haloes from 1e10.5 to 1e12.5 give +0.017.

It is therefore the small haloes, with a tiny M_b = 1.3 M_*(Moster) and ε ≈ −0.6 to −0.98, that dominate ε̄ at z = 0.5–3. At z = 0, a fortuitous compensation: −0.111 (dwarfs) +0.121 (galaxies) −0.013 (> 10^12.5).

### Growth relative to ΛCDM

| Reading | σ8(0)/σ8,ΛCDM | fσ8 (z = 0.3) | fσ8 (z = 0.5) | C |
|---|---|---|---|---|
| **Main** | **0.932 (−6.8 %)** | **0.882 (−11.8 %)** | **0.883 (−11.7 %)** | **VIOLATED** |
| Fine grid in z (11 points) | 0.931 | 0.880 | 0.882 | violated |
| ε̄ extended to z = 7, 10, 15 | 0.925 | 0.875 | 0.876 | violated |
| ε̄(5) held up to z = 10 | 0.917 | 0.868 | 0.869 | violated |
| Γ = 0.5 | 0.933 | 0.889 | 0.887 | violated |
| Γ = 3 | 0.933 | 0.880 | 0.884 | violated |
| Degeneracy at the edge | 0.938 | 0.897 | 0.897 | violated (by 0.3 point) |
| Halo defined at z | 0.821 | 0.709 | 0.708 | violated |
| No degeneracy cut | 0.916 | 0.836 | 0.852 | violated |
| M_b = f_b M200 (outside the protocol) | 1.517 | 2.153 | 1.949 | violated |
| **M_min = 1e9** | 0.959 | 0.931 | 0.929 | **holds** |
| ε̄ only for z ≤ 1 (outside the protocol) | 0.988 | 0.960 | 0.967 | holds |

Control: with ε̄ = 0, we recover 1.000000.

**Criterion C: VIOLATED in the main case.**
- C1 holds: σ8 drops by 6.8 %, in the direction of the S8 tension.
- C2 is violated: fσ8 drops by 11.8 % at z = 0.3 and by 11.7 % at z = 0.5, beyond the 10 % tolerance.

The violation withstands Γ, the grid, the degeneracy criterion at the edge (barely: −10.3 %) and the extension beyond z = 5. It gets worse in the variant where the halo is defined at z. Only the cut M_min = 1e9 removes it.

---

## Part D — Dwarf spheroidals (information)

**Data.** The header contains all the needed columns: name, γ, ρ150, Mstar_1e6, b_pc, D_kpc, sigma_kms. None is missing.
- The σ are flagged “McConnachie 2012, from memory” in the file. They match my own recollection of McConnachie 2012: Draco 9.1; UMi 9.5; Carina 6.6; Sextans 7.9; Leo I 9.2; Leo II 6.6; Sculptor 9.2; Fornax 11.7 km/s. The M_* match too (0.29; 0.29; 0.38; 0.44; 5.5; 0.74; 2.3; 20 × 1e6 M☉).
- However, the b (Hayashi, major axis) differ from McConnachie's r_h for UMi (407 against ≈ 181 pc), Sextans (413 against ≈ 695) and Fornax (838 against ≈ 710). This does not affect the σ prediction, and does not change the order of magnitude of the degeneracy.

**Computations**
- Degeneracy: ratio (ρ/σ³)/s* with three densities, ρ150, ρ(b) = ρ150 (b/150)^−γ, and the Wolf 2010 density M_1/2 = 4σ²b/G within r = 4b/3.
- Prediction: σ⁴ = (4/81) G M a0 with M = M_*, and variant Υ × 2. In the GKR law, the deep regime gives g = √(a0 g_N) with the same a0, so the formula applies as it is.

| Dwarf | observed σ (km/s) | b (pc) | (ρ150/σ³)/s* | (ρ_Wolf/σ³)/s* | predicted σ, M_* (× 2) | obs/predicted | g_N(r_1/2)/a0 |
|---|---|---|---|---|---|---|---|
| Draco | 9.1 | 214 | 1.1e8 | 8.0e7 | 3.83 (4.55) | **2.38** | 0.002 |
| Ursa Minor | 9.5 | 407 | 9.9e7 | 2.1e7 | 3.83 (4.55) | **2.48** | 0.001 |
| Carina | 6.6 | 308 | 1.4e8 | 5.3e7 | 4.10 (4.87) | 1.61 | 0.001 |
| Sextans | 7.9 | 413 | 3.7e7 | 2.5e7 | 4.25 (5.06) | 1.86 | 0.001 |
| Leo I | 9.2 | 270 | 1.2e8 | 4.9e7 | 7.99 (9.51) | 1.15 | 0.026 |
| Leo II | 6.6 | 171 | 2.5e8 | 1.7e8 | 4.84 (5.76) | 1.36 | 0.009 |
| Sculptor | 9.2 | 280 | 9.8e7 | 4.6e7 | 6.43 (7.64) | 1.43 | 0.010 |
| Fornax | 11.7 | 838 | 2.7e7 | 4.0e6 | 11.04 (13.13) | 1.06 | 0.010 |

**Results**
- **Degeneracy**: the 8 dwarfs are degenerate by a factor 4e6 to 2.5e8. They are therefore soft according to the rule.
- **σ**: the law under-predicts σ in all 8 cases.
  - Leo I and Fornax are within 15 %.
  - Draco, UMi, Sextans and Carina are under-predicted by a factor 1.6 to 2.5. With Υ × 2, the gap remains 1.4 to 2.1.
  - This is the known MOND problem for Draco and UMi.
- **External field effect of the Milky Way.** It is not included. For Draco, g_ext ≈ (180 km/s)²/76 kpc ≈ 0.12 a0, which exceeds g_int ≈ √(g_N a0) ≈ 0.04 a0. It would **lower** the prediction further, hence worsen the gap. I give this point for information, without having computed it; it is outside the protocol.

---

## Verdict

- **B: holds.** SPARC is 100 % degenerate, X-COP and the groups are 100 % non-degenerate, over the whole m window.
- **C: violated.**
  - σ8(0)/σ8,ΛCDM = 0.932: C1 holds.
  - fσ8/fσ8,ΛCDM = 0.882 at z = 0.3 and 0.883 at z = 0.5: C2 violated, at −11.8 % and −11.7 %.

## **INCONSISTENT** (criterion C violated)

**Why.** Clause (B) makes all haloes from 1e8 M☉ to M_deg ≈ 10^13–10^13.9 M☉ soft. But with the baryonic-mass convention of 839 (M_b = 1.3 M_*, Moster), the haloes from 1e8 to 1e10.5 M☉ have M_ph(R_sp) ≪ M_ΛCDM(R_sp), i.e. ε ≈ −0.6 to −0.98. They carry 15 to 25 % of the mass at z = 0.5–3, hence ε̄ ≈ −0.09 to −0.13 during late growth. fσ8 then drops by 12 %.

**What would save C** (outside the protocol, indicative):
- a low cut M_min ≥ 1e9 M☉;
- or an M_b convention that does not make the dwarfs extremely “light”.

But the variant M_b = f_b M200 blows C up in the other direction (σ8 × 1.52). The sign and amplitude of C depend entirely on M_b in the small haloes, which the rule does not fix.

---

## Ambiguities and readings

1. **Exact or effective rank (A1–A3).** The exact rank of σ_ij does not equal the number of crossed axes: a generic wall is of rank 2, a halo with radial orbits of rank 1. A residual microscopic dispersion makes everything rank 3. The rule has a “pure threshold” only if the rank is defined on the inter-stream dispersion, with a tolerance, which is itself a parameter.
2. **KiDS r < R_sp, “rank 3 by construction”.** The 832 convention sets σ = 0 between R200 and R_sp (7 points), which gives rank 0 and contradicts the statement. I give both readings: 100 % degenerate (832 convention) and 90.6 % (extended Jeans). The protocol sets no threshold for KiDS, so B does not depend on it.
3. **Degeneracy of a whole halo.** The protocol fixes σ = v_c(R200)/√2 but not ρ. Main: ρ̄ = 200 ρ_c(z). Variants: ρ_NFW(R200) at the edge, ρ(r_s). M_deg varies from 10^12.25 to 10^14 at z = 0. Effect on C: main −11.8 %, edge variant −10.3 %.
4. **Lyman-α, rank 3 = haloes ≥ M_min in the M200 sense** (Sheth–Tormen). Part C weights by F = M(<R_sp)/M200 ≈ 1.3, as in 839.
5. **“ε as in 839” at high z.** My 839 convention keeps z = 0 haloes (Moster z = 0, M200c on ρ_c(0)). At z ≥ 3, R200m(z) then falls inside R200c, hence the widening of the search interval. The consistent variant, with the halo defined at z, makes C much worse (fσ8 −29 %).
6. **μ beyond z = 5**: not fixed by the protocol. Main: μ = 1. Extending with ε̄(7, 10, 15) or holding ε̄(5) slightly worsens the result (−12.5 % and −13.2 %).
7. **Interpolation of ε̄(z)** over the 6 epochs of the protocol: linear. A fine 11-point grid gives the same result within 0.2 point.
8. **M_b of the small haloes**: 1.3 M_*(Moster z = 0) extrapolated down to 1e8 M☉, with M_* ≈ 1e2 M☉. This choice decides C (see the verdict). I flag it as the most fragile point.
9. **Dwarfs.** The file is “unreliable on principle”. I checked σ and M_* against my recollection of McConnachie 2012; they match. b comes from Hayashi (major axis) and differs from McConnachie for UMi, Sextans and Fornax. The σ prediction uses only M_*, and accounts neither for the external field effect nor for gas.
10. **Status of the mechanism**: O. Nothing in the action realises (R) or (B) (840: MICRO-NO for the thermalisation of KiDS).

---

## Summary (10 lines)

1. m = 3.4 eV gives s* = 1.908e-40 SI; n λ³ = 2.612 was checked.
2. A1: rank ≤ N − 1 proved (D); “rank = number of crossed axes” only indicative (I). A generic wall is of rank 2, and radial collapse gives a halo of rank 1.
3. A2: multi-stream edge = R_sp in the spherical model (D); rank-3 edge = R_sp indicative (I), to be proved in 3D (O). A3: single stream ⇒ rank 0 (D), but a microscopic dispersion would make everything rank 3 (O).
4. B: SPARC 100 % degenerate (minimum 4.2 s*); X-COP 100 % non-degenerate (maximum 0.78 s*); groups 100 % (maximum 0.92 s*). **B holds**, over the whole m window.
5. KiDS r < R_sp: 100 % degenerate (832 convention) or 90.6 % (extended Jeans); r > R_sp and linear universe: rank 0, frozen.
6. Lyman-α, z = 2–5: 34 % to 13 % of the mass in haloes ≥ 1e8 (28 % to 8 % for ≥ 1e9), ≥ 98.6 % degenerate; the rest (66 to 87 %) is frozen.
7. M_deg(z) = 10^12.9 (z = 0) to 10^13.9 (z = 5). ε(M) ranges from −0.96 (1e8) to +0.96 (10^11.5); ε̄ = −0.003 / −0.089 / −0.128 / −0.127 / −0.096 / −0.044 at z = 0 / 0.5 / 1 / 2 / 3 / 5.
8. Growth: σ8/σ8,ΛCDM = 0.932 (C1 holds); fσ8 = 0.882 and 0.883 at z = 0.3 and 0.5 (C2 violated, −12 %). The result is robust to Γ, the grid, the extension in z and the edge criterion; only M_min = 1e9 passes.
9. D: the 8 dwarfs are degenerate (×4e6 to ×2.5e8); σ⁴ = (4/81) G M_* a0 under-predicts σ by a factor 1.06 (Fornax) to 2.5 (UMi), and the external field effect would worsen the gap.
10. **V verdict: INCONSISTENT**, through criterion C. The dwarfs from 1e8 to 1e10.5 M☉, soft and degenerate (ε ≈ −0.6 to −1), weaken growth by 12 % in fσ8. The result depends strongly on the M_b convention of the small haloes.
