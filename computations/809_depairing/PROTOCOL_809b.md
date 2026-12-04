# Protocol 809b — Q(r) in the cores of clusters and groups: does the criterion “soft if Q > Q*” leave the centres frozen?

Written on 1 December 2026, before any computation. The criteria will not be changed; any departure will be declared “outside the protocol”. The conventions are those of step 1 of 809, unless stated otherwise.

## Definitions

- **Q(r)** = ρ̄_c(<r) / σ³. Units: M☉ kpc⁻³ (km/s)⁻³.

**Threshold Q\*.** We take the smallest value of Q at R_last among the 175 SPARC galaxies, in the main convention. It is lowered by 0.02 dex (Q*_low) to allow for the margin.

**Galaxies.** NFW halo of 807/809, constant σ = V_max,NFW/√2 (total M200, without f_c).

**X-COP clusters (12).**
- NFW of mass M200 = MHSE200 and concentration c200, both taken from the file.
- Condensate: ρ̄_c = (1 − f_b) ρ̄_NFW, with f_b = f_gas200 + 0.010.
- σ = √(G M200 / 2R200), constant.

**Groups (the 9 kept in 809, Ursa Major excluded).**
- NFW whose M200 is set by the condition (1 − f_b) M_NFW(<R_proj) = M_dyn − M_b (reading A of 809).
- Concentration: Dutton–Macciò 2014, with h = 0.674.
- f_b = M_b / M_NFW(<R_proj) is taken constant over the whole profile.
- σ = σ_obs, constant.

## Computation

For each cluster and each group:
- evaluate Q(r) over r ∈ [5 kpc; R500] (clusters) or [5 kpc; R_proj] (groups);
- deduce r_s, the largest radius where Q(r) ≥ Q\*. We set r_s = 0 if Q < Q\* everywhere.

## Criterion (main convention, with Q\*)

We write:
- r_s,max(clusters): the largest r_s among the clusters;
- r_s,max(groups): the largest r_s among the groups;
- N_g,30: the number of groups with r_s > 30 kpc.

| Verdict | Condition |
|---|---|
| **PASSES** | r_s ≤ 10 kpc for all clusters and all groups: any soft core stays within the central galaxy, where baryons dominate. |
| **PARTIAL** | The clusters satisfy r_s ≤ 10 kpc and N_g,30 ≤ 2. |
| **FAILS** | In all other cases. |

## Variants (information, without changing the verdict)

1. Threshold lowered to Q*_low.
2. Local density ρ_c(r) instead of the mean ρ̄_c(<r). Q\* is then recomputed in the same way on the galaxies.
3. Isotropic NFW Jeans profile σ(r) for all populations. Q\* is then recomputed on the galaxies.
4. Soft radius of the galaxies r_s,gal, defined by Q(r_s,gal) = Q\*, given as a distribution. This is the predicted size of the soft domains.

## Organisation

- E and V work independently, in 809_depairing/E and 809_depairing/V. The files carry the suffix _b.
- Tools: python3 -I -B, numpy and scipy.
- Forbidden: writing in /tmp, killing a process.
