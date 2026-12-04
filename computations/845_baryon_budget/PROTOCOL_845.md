# Protocol 845 — Baryon budget of haloes tolerated by growth (study; the action is not modified)

Written on 2 Dec. 2026, before any computation. The criteria do not change afterwards.

## Question
With the rule of 841 (rank-3, degenerate haloes soft up to R_sp; non-degenerate clusters frozen), growth depends on the baryonic mass M_b that sources the law in each halo (842). What retained fraction f_ret = M_b/(f_b M200) does growth tolerate, and do the observed censuses of halo baryons (stars, cold gas, hot circumgalactic medium) respect it?

## Part A — Tolerance (computation)
Model: M_b = max(1.3 M_*, f_ret f_b M200) for M200 ≥ M_c(z) (filtering mass of 842), and M_b = 1.3 M_* below. Constant f_ret, from 0.05 to 1. Conventions of 841 and 842 (Γ = 1.5, ε̄ weighted by Sheth–Tormen from 1e8 M☉ to M_deg(z), integrated growth).
- Admissible window: f_ret such that C1 (|σ8 − 1| ≤ 0.10) and C2 (|fσ8 − 1| ≤ 0.10 at z = 0.3 and 0.5) hold.
- Variant: mass-dependent f_ret, f_ret(M) = f_ret,12 (M200/1e12 M☉)^0.3, capped at 1.

## Part B — Observed censuses (literature, web search)
Baryon fraction retained in galaxy haloes, by mass (~1e11, ~1e12, ~1e13 M☉), distinguishing stars + cold gas, and hot circumgalactic medium (X-rays, SZ effect, UV absorption). Cite the sources; mark “unreliable” any value not cross-checked.

## Verdicts
- **BUDGET-YES**: the observed fractions (central values) fall in the admissible window for 1e11–1e12 M☉.
- **BUDGET-BORDERLINE**: only the lower bounds of the observations fall in it.
- **BUDGET-NO**: even the lower bounds fall outside.

## Method
E computes A and does the search B. V redoes A independently from this protocol and protocols 841–842, reusing its own V code, without reading any E/. Python 3 -I -B, numpy/scipy only.
