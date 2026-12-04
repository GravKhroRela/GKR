# Protocol 925 — Checks of the overhaul (3 Dec. 2026)

V1 Primordial (radial coefficient 1). Homogeneous code rebuilt (radiation era, units m = 1, ψ = Ψ/(m^{1/4}M^{3/4})).
   Validation: with Z = 1.1 it must give back the values of the pre-920 paper within ±15 %:
   n_c ≈ 0.27 m|Ψmin|² (0.18–0.36), ε ≈ 0.1–0.3, non-quadratic part 0.06–0.4 % at T_osc, < 1e-3 before 2 t_osc.
   If the validation fails, no new numbers are published: the gap is reported.
   Criterion: numbers at Z = 1 within ±15 % of those at Z = 1.1 → text unchanged except for a note; otherwise replace.
   Fragmentation: maximum relative amplification over 1e-2 ≤ k/(am) ≤ 1e2; criterion: isocurvature of 1e-5 stays < 1e-2.
V2 Linear growth: symbolic linearisation (sympy) of ρF + khronometric block + Newtonian gravity,
   symbolic γ. Criterion: determinant = (dust factor) × (clock factor) for any γ.
V3 Adjoint: exact gradient (finite differences) of ∫ρ_W G(σ²) with a non-symmetric kernel and filter,
   against the gradient of the local Lagrangian with frozen weights. Criterion: relative gap < 1e-6.
V4 Kinetic positivity: smallest eigenvalue of the Hessian in ∂_TΨ; (a) local relativistic flow (0.9 c over
   1 % of the kernel) in a slow condensate; (b) relativistic smoothed mean flow. Criterion: (a) > 0; (b) consistent
   with the bound 1 + γ − (2/3)G'|ū_W|².
R  Full rereading of the paper (consistency with 922–924).
