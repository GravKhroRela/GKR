# PROTOCOL 881 — fixed BEFORE computation (3 Dec. 2026)

Follow-up of 880 (criterion not reached: +18.2). Three leads, with no a posteriori tuning.

1. Covariances (correction of the statistics, not a free parameter).
   Vc² = g R with g(R) = 4G ∫_0^{π/2} ΔΣ(R/sinθ) dθ (Mistele et al. 2024, exact).
   ESD assumed independent between rings (shape noise; standard assumption, cf. Mistele & Durakovic 2024).
   Discrete matrix A (linear interpolation in ln R, ΔΣ ∝ 1/R beyond the last ring).
   σ_ΔΣ² derived by non-negative least squares from diag(A D Aᵀ) = σ_g,stat², computed per bin and per sample.
   Systematic errors are added on the diagonal.
   χ² = rᵀ C⁻¹ r over R ≤ 300 kpc (sub-matrix of the full C).
2. CGM from the literature.
   - f_CGM ∈ {0.3; 0.5} (Bregman+22 ≈ 0.3; Oren+24 up to ~0.8; Das+23: baryon sufficiency at high mass).
   - β profile ∈ {0.45 (current); 0.35 (extended)}, r_c = 0.1 R200, normalised within R200.
   - Halo scatter σ = 0.2 dex. Blumenthal contraction. Mistele environment.
   - Observational anchor: for a halo M200 = 2×10¹² M☉, M_gas(250 kpc) ≤ 1.26×10¹¹ M☉ (Bregman+22, 0.98 ± 0.28, at 1σ).
     A combination that violates this anchor is NOT physical.
3. Isolation: sensitivity only (b_e × 1.5), outside the criterion; Mistele/Brouwer consider isolation reliable ≤ 300 kpc.

CRITERION: G − law ≤ +9 (All sample, χ² with covariance) for at least one physical combination (anchor respected).
Also report LTG, ETG, ΛCDM, and the diagonal χ².
