# 1203 — PROTOCOLE : G induit par la mer de Dirac de l'octet (calcul de Sakharov sur réseau)

Écrit le 18 décembre 2026, avant tout calcul. Accord de l'auteur (« va y »). Contexte : 1201 (la condition « raideur des rotors = G » ne découle pas du hamiltonien ; forme G = κ d²c³/ħ) ; 1202 (couplée à un flux U(1) de nombre, la mer de Dirac de l'octet induit une électrodynamique ordinaire, g²/4π ~ 1e-2). Idée de Sakharov (1967) : coupler la mer du vide à la géométrie (à l'énergie, partie newtonienne du spin 2) et lire 1/G dans sa réponse. Statuts : [D], [C], [Ca], [N], [P], [I], [O].

## Cadre
Octet de l'auteur : h(p) = M Γ₀ + b Σ_j sin p_j Γ_j, E² = M² + b² Σ sin² p_j, b = 2t, pas d, 2td = ħc ; mer négative remplie. Champ de gravitation statique faible : φ(x) = Φ/c², métrique isotrope ds² = −(1 + 2φ)c²dt² + (1 − 2φ)dx² (limite newtonienne de la RG). Fonctionnelle d'énergie statique newtonienne : E[Φ] = ∫ [(∇Φ)²/8πG + ρΦ] dV, convexe, dont le minimum donne ∇²Φ = 4πGρ et l'énergie −∫(∇Φ)²/8πG. Une réponse du vide ΔE_vac = ∫ A |∇Φ|² dV contribue 1/(8πG_ind) = A : **A > 0 donne une gravitation attractive, A < 0 une gravitation de mauvais signe**.

Deux couplages de la mer à la géométrie, fixés avant le calcul :
- **(A) lapse seul** : chaque terme du hamiltonien multiplié par le lapse local N = 1 + φ (sur un lien, la moyenne des deux sites) ; H(φ) est linéaire en φ.
- **(B) métrique faible complète** : terme de masse × N, sauts × N/a avec a = 1 − φ (facteur d'échelle spatial), soit (1 + φ)/(1 − φ) sur chaque lien (moyenne des deux sites) ; H(φ) n'est plus linéaire.

## Questions
- **Q1 (D)** : pour un couplage linéaire en φ (A), montrer que l'énergie du vide est concave en φ, et en déduire le signe de A (le signe de G induit).
- **Q2 (N)** : calculer ΔE_vac pour φ = ε cos(kx) (réseau L³ ; séparation en p_y, p_z), en déduire A(k) et sa limite k → 0, pour M/b = 0,01 ; 0,1 ; 1, dans les couplages (A) et (B). Exprimer le résultat en G_ind = κ d²c³/(πħ) (κ = k²/16A̅ en unités d = ħc = 1, avec A̅ = ΔE/(V ε²)) ; donner le signe et la valeur de κ, et le pas du réseau d = √(π/κ) ℓ_P qui donnerait le G de Newton.
- **Q3 (Ca)** : énergie du vide à l'ordre zéro par unité de volume, comparée à ε_Λ = B²/4πG ≈ 6e-10 J/m³ quand d est fixé par Q2.
- **Q4 (I)** : ce que le signe et la valeur de κ disent de la lecture « G = raideur des rotors » ; dépendance à la prescription.

## Critères (fixés maintenant)
- **C1** : le signe du G induit dans chaque couplage (démontré en A, calculé en B).
- **C2** : OUI si un couplage physiquement motivé donne G_ind > 0 avec κ d'ordre un ; donner κ et d/ℓ_P.
- **C3** : donner le rapport énergie du vide induite / ε_Λ.

## V
Agent indépendant, code propre ; ne lit jamais E/.
