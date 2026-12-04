# PROTOCOL 850d — Does form F2 lift the lock? (written before computation, 2 Dec. 2026)

Study, without modification of the action.

## Phase balance (study 777, isothermal, checked in V at the time)
Current action (F0):
U(1) − U(0) = (2 − f + 3κ f_c/2) ρ_c σ² − G₀
- (2 − f) ρ_c σ²: selection cost by the bound condensate (the lock);
- (3κ f_c/2) ρ_c σ²: cost of the multi-stream spring;
- G₀: polarisation gain, here A_pol |G_2L(y)| on the soft field.

Form F2: the spring moves into the frozen phase and the soft phase costs W_0,p:
U(1) − U(0) = (2 − f − 3κ f_c/2) ρ_c σ² − G₀ + W_0,p in the multi-stream region (r < R_sp);
U(1) − U(0) = (2 − f) ρ_c σ_inf² − G₀ + W_0,p beyond, with σ_inf ≈ 0, single stream.

f ∈ [0; 1] is ill-defined in note 777: both bounds are taken, and f = 0 is the least favourable case. κ = 10, f_c = 0.84 (ΛCDM level).

## Tests (criteria fixed before computation)
- **T1 (lock).** For M200 = 1e10, 1e11, 1e12 and 1e13 M☉ (Dutton–Macciò NFW, isothermal σ² = GM(<r)/2r; V: exact Jeans), compute the fraction of the volume r ∈ [0.02; 1] R_sp where U(1) < U(0).
  - **LOCK-LIFTED** if this fraction is ≥ 90 % for all four masses, f = 0 included.
  - **PARTIAL** if it is for at least two masses.
  - **NO** otherwise.
- **T2 (birth).** Spinodal of F2 at u = 0: curvature U''(0) = 32 W_0,p − 3 A_pol y² − 18·(3κ f_c/2) ρ_c σ². Birth is possible where it is negative. Fraction of r ∈ [0.02; 1] R_sp where this is the case.
- **T3 (intermediate state, alert of 777).** Profile U(u) over u ∈ [0; 1], with the interpolations of the treatise:
  - gain A_pol G_2L(λy)/λ;
  - selection (2 − f) ρσ² λ²;
  - F2 spring 15 f_c ρσ² (1 − λ)³;
  - cost W_0,p λ;
  - barrier 16 W_0,p u²(1 − u)².

  Search for an interior minimum at five radii per mass.
- **Information.** Same balance for the current action F0 (control: the lock must appear).

V: exact Jeans instead of isothermal; alternative form of the selection ΔF = A_pol|G_2L|((x/x*)² − 1) with x = g_c/g_D (table of the treatise); V does not read E.
