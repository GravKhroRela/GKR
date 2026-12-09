# Study 1088 — Can R_H leave the action? (estimate)

Protocol written on 9 December 2026 before the computation.

## Question
P_c = R_H² D ρ̄, with ρ̄ the mean of |Ψ|² over R_H = 2.2 Mpc. What changes when R_H → ∞ (ρ̄ = cosmic mean of the charge)?

## Analytic part
For r ≪ R_H in spherical symmetry, 4πG|P_c| = G[M_c(<r) − M̄(<r)]/r². The environment part gives δp = (4πG/3)(ρ̄_RH − ρ̄_cosm) r; the galaxy's own contribution (Yukawa kernel) gives an almost constant correction ≈ −GM/2R_H² (V). R_H → ∞ is well defined and makes the law exact at all radii.

## Estimate
δp/ψ_ph at r = 50, 150, 300, 1000 kpc, M_b = 1e9, 1e10, 1e11 Msun, environments ρ̄_RH/ρ̄_cosm = 1, 3, 10, 30 (E/e1088.py; V table in V/v1088_table.txt).

## Criterion and result
Removable without effect if |δp/ψ| < 1 % up to 300 kpc in all galactic environments; required if > 1 % within 50 kpc. Result: ≤ 0.4 % at 50 kpc (not required by SPARC), 1–150 % at 0.3–1 Mpc in groups (not removable for free): to be decided on weak lensing. Finite R_H gives more lensing signal than R_H = ∞ in groups.
