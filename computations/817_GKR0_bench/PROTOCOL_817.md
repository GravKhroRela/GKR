# Protocol 817 — Test bench for the GKR-0 working action, history included

Written on 2 December 2026, before any computation. The criteria no longer change; any departure will be declared “outside the protocol”. **Analytic first.**

## The GKR-0 working action (author's agreement for the bench, 2 Dec.; no adoption in the article or in the treatise)

- **κ = 0**: v_μ is removed; 6 degrees of freedom.
- **Gauss correction**: P_vac = λ q_vac, with −D·q_vac ≥ 0.
- **Restored self-gravity**: ΔL_self = +(1/8πG) λ(u)² |g_c|² (c_self = 1, weighted by λ²).
- **Wall thickness**: ℓ_w = 100 pc (P); W₀,ₚ = 3.625e-14 Pa; σ_w = (16/3) W₀,ₚ ℓ_w.

**Wall criterion (816).** f(R) = [ΔP_pol(g_b) − g_b p_c]/4πG − 2σ_w/R > 0, with p_c ≤ g_D; otherwise, failure. Threshold g_c* = ΔP_pol/g_b.

**Guiding idea (author).** History sets the amount of condensate of each object. Discs, with a quiet history, have kept their baryons (Posti et al. 2019; Di Teodoro et al. 2023). The condensate halo is therefore taken **from the data of each object** (ΛCDM fit of its rotation curve) and not from abundance matching (Moster), which ignores morphology. Moster is kept as a variant.

## A — Black holes and Solar System (analytic)

**A1.** Show that GKR-0 changes nothing in the results of 771 (Solar System: γ = β = 1, α₁ = α₂ = 0, no plateau) nor in those of 788 (black-hole matching). Arguments to establish:
- κ only enters for a multi-stream condensate in the soft phase;
- ΔL_self acts only on the condensate and contributes to T_μν at order v²/c²;
- give the numerical bound on the effect of ΔL_self on a planet, with a local condensate density ≤ 0.01 M☉/pc³.

Target status: D (conditional on the cited studies).

## B — Galaxies: the 175 SPARC galaxies

**ΛCDM halo per galaxy**
- Files `untrusted/sparc/rotmod/*_rotmod.dat`.
- V_bar² = Υ_d V_disk|V_disk| + Υ_b V_bul|V_bul| + V_gas|V_gas|, with Υ_d = 0.5 and Υ_b = 0.7.
- NFW fit of V_obs: V² = V_bar² + V_NFW².
  - Parameters: log M200 ∈ [8; 14.5] and log c.
  - Gaussian prior on log c: Dutton–Macciò, h = 0.674, σ = 0.11 dex.
  - We minimise χ² + prior.
- The condensate mass is the fitted M_NFW (the whole halo), up to 3 R200, then the background Ω_c ρ_crit (δ = 1).

**Baryons**
- Up to R_last: g_b = V_bar²/R, from the data.
- Beyond: g_b = G M_b,last/R², with M_b,last = V_bar²(R_last) R_last/G.

**Holding.** The galaxy is **covered** if there is an R ∈ [R_last; 30 R200] such that f(R) > 0. We report R_eq, the largest R such that f > 0 continuously from the first R that holds.

**Variants**
- (V1) Moster halo (M* = 0.5 L[3.6]);
- (V2) ℓ_w = 30 pc;
- (V3) Υ_d = 0.6.

**Criterion B.** f_cov ≥ 0.9 over the 175 galaxies **and** over those of quality Q = 1, in the main convention.

## C — Super-spirals (Di Teodoro et al. 2023, table 3)

- M_b = 10^logMs_dec + 10^logMgas, point-like baryons.
- NFW halo (log M_h, log c from table 3), up to 3 R200, then the background.
- R ∈ [3 R_M; 30 R200], ℓ_w = 100 pc.

**Criterion C.** At least 13 objects out of 15 hold. NGC5635 and UGC12591, whose decomposition the authors judge “extremely uncertain”, are flagged separately.

## D — Groups and clusters

- The 14 Gastaldello groups that require the frozen phase (model of 813, μ = 0) and the 12 X-COP clusters (model of 816, f_gas = 0.15), at ℓ_w = 100 pc.
- **D2 (analytic).** An inherited soft domain, embedded in a medium where p_c > g_D everywhere, is reconquered: the wall retreats without anchoring (799). It is therefore not necessary to follow the history in detail.

**Criterion D.** 14/14 and 12/12 frozen.

## E — KiDS lensing (Brouwer et al. 2021, fig. 3, four mass bins)

**Chain of 801, identical for all models**: g = 4G·ESD; bins M* = 10^9.4, 10^10.45, 10^10.7, 10^10.9; M_b = 1.3 M*.

**Halo**
- Relation M200(M_b) taken from the fits of part B: regression of the median of log M200 against log M_b over the SPARC galaxies of Q = 1.
- Variant: Moster.

**Models compared**
- Pure law (L);
- GKR-0: the law for R < R_eq; beyond, G[M_b + M_c(<R)]/R².

**Criterion E.** χ²_GKR0 − χ²_L ≤ 10 (N = 60).

## F — Cosmology

- **Volume fraction** Q = ∫ φ(M*) (4π/3) R_eq³ dlog M*, with the stellar mass function of Baldry et al. 2012 (converted to h = 0.674, M* ∈ [10⁸; 10^11.5]).
- R_eq is computed with the halo relation of E, M_b = M* (variant: 1.5 M*), ℓ_w = 100 pc, and δ ∈ {1; 10}.
- **Growth.** Δσ8/σ8 ≈ min(Q, 1) × 0.0745, which corresponds to the worst case of 816 (z_s = 3).

**Criterion F (δ = 1).** Q < 0.1 and Δσ8/σ8 ≤ 0.02.

## Information (no effect on the verdict)

- **Ellipticals / discs prediction.** R_eq for an elliptical galaxy, with a Moster halo, compared with that of a disc of the same mass (SPARC halo).
- Distribution of η = M_b/(f_b M200) over SPARC.

## Global verdict

| Verdict | Condition |
|---|---|
| **BENCH PASSED** | A, B, C, D, E and F met |
| Otherwise | Each failing part and its cause are listed, then a targeted correction is proposed. No correction is applied in this study. |

## Organisation and agreement

- **E**: `817_GKR0_bench/E/`. **V**: `817_GKR0_bench/V/`, an independent agent that does not read E.
- Agreement: f_cov within ±3 galaxies; median R_eq within 10 %; Q within 15 %; χ² within 5 %; same verdicts.
- `python3 -I -B`, numpy and scipy. Nothing in /tmp, no kill.
- Constants: G = 6.674e-11, M☉ = 1.989e30 kg, kpc = 3.0857e19 m, a0 = 1.132e-10 m/s², B = 6a0, H0 = 67.4, h = 0.674, Ω_c = 0.264, Ω_m = 0.315, f_b = 0.157.

## Declared limits

- Static and spherical.
- The fitted ΛCDM halo serves as a measure of the amount of condensate bound to each galaxy (I): it is what history has deposited around it, according to ΛCDM.
- The KiDS chain is coarse (801), and serves only to compare the models with each other.
