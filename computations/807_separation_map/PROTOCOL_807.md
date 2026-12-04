# Protocol 807 — Map (g_b, p_c): edges of SPARC discs and X-COP clusters (κ = 0)

Written on 1 December 2026, before any computation. The criteria will not be changed afterwards; any departure will be declared “outside the protocol”.

## Question

Do field galaxies, which must be soft, and clusters, which must be frozen, occupy separable regions of the (g_b, p_c) plane? If not, no local phase criterion of the form E(g_b, p_c) can treat both correctly.

## Data and conventions (taken from 801)

**Galaxies: SPARC, 175 objects.**
- Files: `data/sparc/` (rotmod and MRT).
- g_b(r) = V_bar²/r, with Υ_disc = 0.5, Υ_bulge = 0.7 and gas ×1.

**Condensate halo at the ΛCDM level.**
- NFW with M200 from Moster 2013 (M* = 0.5 L[3.6]) and c from Dutton–Macciò 2014.
- h = 0.674, f_c = 0.84.

**Clusters: X-COP, 12 objects.**
- File: `data/astro/content/07_clusters_groups_xcop/xcop_eckert19.csv`.
- Points taken at R500 and at R200.
- M_b = (f_gas + f_*) M_HSE, with f_* = 0.012 at R500 and 0.010 at R200.
- g_b = G M_b / R².

**Field of the condensate** (main convention “enclosed mass”).
- Galaxies: p_c = f_c G M_NFW(<r) / r².
- Clusters: p_c = G (M_HSE − M_b) / R².
- The background ρ̄ is neglected and this choice is declared.

**Threshold.** g_c*(g_b) defined by E_eff(1; g_b, g_c*) = 0, at κ = 0 (formula of 801). We write y = p_c / g_c*.

**Points of the galaxies.**
- (G1) main: r = R_last.
- (G2) variant: the point r ≤ R_last where y is largest (most constraining point of the disc).

**Convention variant** (C2, informative): for galaxies, the 801-C “local field” convention p_c = (4π/3) G f_c ρ_NFW(r) r.

## Criteria

**S1 (monotone separation).** Consider any rule of the form “soft ⇔ p_c < F(g_b)”, with F non-decreasing. This is the expected physical form, since the gain ΔP_pol increases with g_b.
- A galaxy G is **incompatible** if there is a cluster point A (R500 or R200) such that g_b(G) ≥ g_b(A) and p_c(G) ≥ p_c(A).
- N_sep is the number of compatible galaxies. It is computed for G1 and for G2.

**S2 (separation without monotonicity, by bins).** Bins of 0.2 dex in log g_b. A galaxy is incompatible if its bin contains a cluster point with p_c ≤ p_c(G). We write N_sep2.

**S3 (natural family).** We look for a rule p_c < k · g_c*(g_b), with a single factor k.
- k_min = max over the galaxies (G1) of y.
- k_max = min over the 24 cluster points of y.
- The family is separable if k_min < k_max. The fraction of galaxies saved for k = k_max is also given.

## Verdict (on G1, main convention)

| Value of N_sep (S1) | Verdict |
|---|---|
| ≥ 158 (90 %) | **SEPARABLE**: look for the action term that produces F |
| ≤ 88 (50 %) | **OVERLAP**: impossible for any local rule monotone in (g_b, p_c); a variable is missing |
| in between | **PARTIAL** |

G2, S2, S3 and C2 serve to check that the verdict is robust; they do not replace it.

## Additional information (no criterion)

For each point, the velocity dispersion of the condensate is recorded.
- Galaxies: σ ≈ V_max,NFW / √2.
- Clusters: σ = √(G M200 / (2 R200)).

We check whether σ separates where (g_b, p_c) fails. This is the “kinetic state” candidate.

## Organisation

- E and V each work in their own folder, 807/E and 807/V.
- V derives independently and does not read E.
- Visual check: figure of the (log g_b, log p_c) plane.
