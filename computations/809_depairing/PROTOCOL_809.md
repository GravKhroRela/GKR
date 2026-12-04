# Protocol 809 — “Depairing” term: the soft phase gives way beyond a critical kinetic state of the condensate (κ = 0)

Written on 1 December 2026, before any computation. The criteria will not be changed afterwards. Any departure will be declared outside the protocol.

Change of action explored, accepted in principle by the author (“not against”, then “go ahead”). Nothing is adopted without his explicit agreement.

## Step 1 — Does a kinetic variable separate *all* populations?

Study 807 showed that σ separates SPARC and X-COP. But rich groups must also be frozen: in MOND, their predicted dispersion is lower than the observed one. A cheap preliminary step, before writing any term.

### Populations
- **(S) Required soft.** SPARC, 175 galaxies, at the point R_last. NFW halo of the condensate, conventions of 807: Moster 2013, Dutton–Macciò 2014, h = 0.674, f_c = 0.84, M* = 0.5 L[3.6].
- **(F1) Required frozen.** X-COP, 12 clusters, at R500 and at R200 (file xcop_eckert19.csv, conventions of 807).
- **(F2) Required frozen.** The 10 groups of `untrusted/astro/content/07_clusters_groups_xcop/author_milgrom10_groups.csv`, at R_proj. These are untrusted data:
  - the fields are taken as they are;
  - σ_MOND < σ_obs is checked, to verify that these groups do require a frozen phase;
  - a group that does not require it is declared and excluded.

### Candidate variables (computed identically for all populations)
- **σ**, 1D dispersion of the condensate:
  - galaxies: V_max,NFW/√2;
  - clusters: √(G M200/2R200);
  - groups: σ_obs.
- **Q = ρ̄_c(<R)/σ³**, phase-space density, in the sense of Berezhiani–Khoury. ρ̄_c(<R) is the mean density of the condensate within R:
  - galaxies: f_c M_NFW(<R_last);
  - clusters: M_HSE − M_b;
  - groups: (1 − f_b,tot) M_dyn, with M_b = M* (1 + f_gas/(1 − f_gas)) if f_gas is the gas fraction of the baryonic mass. Declare the reading adopted.
- **ν = σ²/(g_N R)**, dimensionless kinetic ratio (information only, no criterion).

### Criterion E1
A variable X separates if the following two sets are disjoint, with a margin of at least 0.05 dex:
- the interval [min, max] of the S galaxies;
- the interval [min, max] of F1 ∪ F2 (in the expected physical direction: frozen for large σ or for small Q).

We also compute N_S,ok, the number of S galaxies on the right side of the best threshold that keeps all F frozen.

| Result | Verdict |
|---|---|
| N_S,ok ≥ 158/175 for at least one variable | **E1 PASSES** |
| Otherwise | **E1 FAILS**. Steps 2 and 3 are not started; report and return to the author. |

## Step 2 (only if E1 passes) — Writing the term and analytic checks

Proposed term, built without a new field from Ψ and the filter 𝒲_{ℓΨ} already present:
- σ² = 𝒲[|DΨ|²]/𝒲[|Ψ|²] − |𝒲[j]/𝒲[ρ]|² (units ħ/m);
- L_dep = −λ(u) ρ_c Φ(σ²/σ*²), with Φ = 0 below 1 and Φ increasing beyond;
- analogous form if Q is the variable that passes.

Checks:
- **D1.** σ² ≥ 0 (Cauchy–Schwarz). Validity of the smoothing: ℓ_Ψ ≫ ħ/(mσ) for the admitted mass m.
- **D2.** Concavity in λ preserved.
- **D3.** Principal part of the Ψ equation: characteristic speeds ≤ c, and no superluminal mode.
- **D4.** Cosmology: u = 0 unchanged (the term is weighted by λ, and the cosmic condensate is cold).
- **D5.** Is the threshold σ* (or Q*) fixed by constants already present? If not, it is a new parameter, declared A.

## Step 3 (only if E1 passes and D1 to D4 pass) — Replay

With the term and a relaxed penalty (c_self ∈ {1; 1.5; 2}):
- **(a)** static SPARC coverage, conventions 801-C and 807-G1;
- **(b)** X-COP 12/12 and groups frozen;
- **(c)** accretion of 805 with step Δt ≤ 0.0125 Myr, for the 5 galaxies.

Success criteria:
- (a) ≥ 0.8;
- (b) all F frozen;
- (c) ≥ 4/5 galaxies with M_c/M_ph ≤ 0.05 and R_w ≥ R_last.

## Organisation

- E and V independent, in 809_depairing/E and 809_depairing/V.
- python3 -I -B, numpy and scipy. Nothing in /tmp, no kill.
