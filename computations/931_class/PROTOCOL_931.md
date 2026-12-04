# Protocol 931 — Linear cosmology of GKR in CLASS (fixed before any computation, 3 Dec. 2026)

## Data (untrusted by principle, in `untrusted/planck_pr3/`)
Planck 2018 (PR3), IRSA mirror: binned TT (R3.01), TE and EE (R3.02) spectra, unbinned TT, and the theoretical spectrum of the ΛCDM best fit TTTEEE+lowl+lowE+lensing (R3.01).
Code: CLASS v3.4.4 (lesgourg/class_public, commit 3ad9caf), compiled in Claude Science.

## Stage A — Validation of the tool (ΛCDM)
- Parameters: those of the file `base_2018_plikHM_TTTEEE_lowl_lowE_lensing.ini` shipped with CLASS (Planck 2018 best fit).
- Comparison: lensed D_ℓ TT, TE, EE from CLASS against the theoretical Planck file (produced by CAMB).
- Criteria (fixed in advance):
  1. |ΔD_ℓ^TT|/D_ℓ^TT < 0.5 % for 30 ≤ ℓ ≤ 2 500;
  2. on each bin of the binned spectra, |D_ℓ(CLASS) − D_ℓ(Planck theory)| < 0.2 σ_bin for TT, TE and EE;
  3. diagonal χ² of the binned spectra: |χ²(CLASS) − χ²(Planck theory)| < 2 over TT+TE+EE together.
  The theoretical spectra are evaluated at the centre of each bin (the binning matrix is not published in these files; same treatment for both models).
- If A fails, stop and look for the cause before any stage B.

## Stage B — GKR (E)
Structure (D, study 911): baryons, photons and neutrinos couple only to the metric; the dark sector of GKR is dust at first order, up to corrections. The three departures identified in 911 are added to CLASS as parameters, in the framework of dark matter coupled to a khronon (Blas, Ivanov, Sibiryakov, JCAP 10 (2012) 057; Audren, Blas, Ivanov, Lesgourgues, Sibiryakov, arXiv:1410.6514):
1. renormalisation of G in the Friedmann equation and in the Poisson equation: G_cos/G_N − 1 = O(α), reference value α = 1e-7, window [2e-8, 1e-6];
2. fraction Y of the inertia of the dust tied to the frame of the clock: Y = γΔ∞, reference value 1e-5;
3. spring term, (kℓ_Ψ)² ≲ 3e-11 at CMB scales.

The equations are taken from the cited papers, without tuning. So that the departures can be measured numerically, Y = 1e-3, 1e-2 and 1e-1, and G_cos/G − 1 = 1e-4, 1e-3 and 1e-2, are also computed; the response is checked to be linear, then extrapolated to the GKR values.

Outputs: ΔC_ℓ/C_ℓ (TT, TE, EE, φφ), ΔP(k)/P(k) at z = 0, Δσ8, Δ(fσ8) at z = 0.5, Δχ² on the binned Planck spectra.

Verdict criterion (fixed in advance): GKR is indistinguishable from ΛCDM at the linear level if, at the reference values,
- max |ΔC_ℓ/C_ℓ| < 1e-3 for 2 ≤ ℓ ≤ 2 500;
- |Δχ²| < 0.1 on the binned spectra;
- |Δσ8/σ8| < 1e-3.
Otherwise the departure is quantified and reported as it is, with the value of α or Y from which Planck would see it (Δχ² = 4).

## Stage V (independent check)
V does not read E. Separate code, in Newtonian gauge, written from scratch: linear sub-horizon equations of dust and baryons with the same two corrections, integrated from z = 100 to 0 on the ΛCDM background. Comparison with E on the growth rate f(k, z) and on ΔP/P at k = 0.1 h/Mpc. Required agreement: relative gap on the correction < 10 % (amplified correction, Y = 1e-2).

## What is not done
No MCMC chains nor the official Planck likelihood (clik), which cannot be installed here: comparison at fixed parameters.

## Amendment 1 (written before any computation of stage B, 3 Dec. 2026)
After reading the paper by Audren et al. (PDF provided, copied into `untrusted/arxiv_1410.6514/`), two corrections to the reference values, without changing the criteria:
1. **Y.** The value Y = γΔ∞ ≈ 1e-5 came from study 911, written with γ = 0.1. With γ = 1e-7 (studies 922–925) and Δ∞ ∈ [3e-5, 1e-2], Y ≤ 1e-9. Reference value: Y = 1e-9.
2. **α.** The “α = 1e-7” of the initial version mixed up two constants. In the framework of Audren et al., α is the coupling of the khronon to gravity. In GKR, α_T = 0: the clock couples to the metric only through the charge, so that G_cos = G_N at first order (reference model) and the α terms of equations (22)–(23) are of the order of the energy fraction of the clock, γΔ∞² ≲ 1e-11. They are omitted in the implementation (leading order in α), which is stated.
3. **Parameters of the khronon equation.** c_χ² = 2Δ∞ (speed of the clock, D); β/α and B are not fixed by GKR: the khronometric values with the PN condition are taken (β/α = 1/2, B = 3c_χ² − 1) and β/α = 0, B = 0 is tested as a variant. Mass term c_χ²k_{Y,0}²: zero (variant) and 10³ H0² (variant) to bracket it.
The amplified runs (Y = 1e-3, 1e-2, 1e-1) remain those of the protocol; the extrapolation is made to Y = 1e-9.

## Amendment 2 (after the runs of amendment 1, before these ones; 3 Dec. 2026)
Mapping error found when rereading the action of the paper (§ Action, khronometric block): GKR **does** have a khronometric block,
L_kh = (P/2)(α a² − λ_kh K²), β = 0, λ_kh = α/(1 − 2α), α = 1e-7 (window [2e-8, 1e-6]). Amendment 1 relied on an earlier reference
model (α_T = 0) and on Δ∞ for c_χ. Correct mapping onto Audren et al. (λ ≡ c2, β ≡ c1 + c3, α ≡ c4 + c1):
α = 1e-7, β = 0, λ ≈ α ⇒ c_χ² = (β + λ)/α = 1/(1 − 2α) ≈ 1; β/α = 0; B = (β + 3λ)/α ≈ 3;
G_N/G_cos − 1 = (α + β + 3λ)/2 ≈ 2α = 2e-7; mass term c_χ² k_{Y,0}² = 3 Y Ω_dm H0²/(α(1 − Y)).
The α terms omitted in (22)–(23) are therefore of order 1e-7 (and not 1e-11): still four orders below the criteria.
Added runs (same code, same criteria): c_χ² = 1, β/α = 0, B = 3, mass term consistent with α = 1e-7, Y = 1e-3, 1e-2, 1e-1;
and, to isolate the effect of the mass term, the same with zero mass term. The runs of amendment 1 are still reported as variants.
