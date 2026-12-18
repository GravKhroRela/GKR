# 1210 — E : calcul analytique (points Q0 à Q3)

18 décembre 2026. Script : `e1210.py`, sortie : `e1210_output.txt`. Les points Q4 (traversée non linéaire) et Q5 (ondes) ont été traités par V seul (V/V_1210.md) ; E les reprend dans le BILAN sans les refaire.

## Modèle
Voie lactée sphérique équivalente : bulbe de Hernquist 0,92e10 M☉ (a = 0,6 kpc), disque mince 3,5e10 (R_d = 2,5), disque épais 1,05e10 (R_d = 3,0), gaz 1,2e10 (R_d = 4). Loi 𝒱'(q0) = g_b, s = r⁻²d(r²q0)/dr = 4πGρ_c. Ω_b = 35,5 km/s/kpc, donc la résonance est à ω = 2Ω_b = 71.

## Q0 — Étalonnage [N]
| r (kpc) | q0/a0 | ω_⊥ | ω_∥ | 1179 (⊥/∥) |
|---|---|---|---|---|
| 2 | 0,917 | 122,7 | 363,4 | 169/419 |
| 4 | 0,830 | 61,0 | 138,5 | 111/267 |
| 6,6 | 0,724 | 33,8 | 65,5 | 63/129 |
| 9 | 0,636 | 22,2 | 39,7 | 42/77 |

Rayons de résonance : R_⊥ = 3,47 kpc, R_∥ = 6,27 kpc. Les fréquences sont 30 à 45 % plus basses que celles de 1179.

## Q1 — Plafonds [D]
ε_⊥ = [𝒱(a0) − 𝒱(q0)]/s et ε_∥ = [𝒱(a0) − 𝒱(q0) − 𝒱'(q0)(a0 − q0)]/s, avec 𝒱(a0) = 5a0²/3.
Aux résonances : ε_⊥ = 9,23e3 (km/s)², ε_∥ = 1,87e4 (km/s)².

## Q2 — Bilan [D]
ΔE = Ω_b ΔL ; énergie de traversée E_LZ = πF²/(4m|Ω̇|) plafonnée à ε ; équilibre ⟨min(Ω̇_lin f/(⟨f⟩|Ω̇|), Λ)⟩ = 1 avec Λ = ε·(dM/dΩ_b)/(I Ω_b).

## Q3 — Λ et freinage [N]
dM/dΩ_b = 4,09e8 (⊥) et 7,09e8 (∥) M☉/(km/s/kpc).

| I (M☉ kpc²) | Λ_⊥ | freinage ⊥ (Ω̇_lin 1179) | Λ_∥ | freinage ∥ |
|---|---|---|---|---|
| 5e10 | 2,13 | 94 – 101 | 7,46 | 3,7 – 4,8 |
| 1e11 | 1,06 | 47 – 50 | 3,73 | 3,7 – 4,8 |
| 2e11 | 0,53 | 0 (blocage) | 1,87 | 3,7 – 4,8 |

Conclusion E seule : Λ_⊥ ≈ 1, cas marginal ; le canal ∥ ne sature jamais.
