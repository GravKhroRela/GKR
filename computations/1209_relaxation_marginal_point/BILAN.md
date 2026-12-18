# 1209 — BILAN : relaxation vers le point marginal — CONDITIONNEL, défavorable sous la forme actuelle

18 décembre 2026. E : E/ANALYTIQUE.md, e1209.py. V : V/V_1209.md et quatre scripts (code propre, n'a pas lu E). V confirme la structure et corrige trois points importants.

## Résultats
| Question | Retenu | Contenu |
|---|---|---|
| Cadre | **[D, N] (E = V)** | G(y) = c³ − (c² + y²)^{3/2} + |y|³ ; F''(0) = 0 ; W_t = z³ − (45/8)z⁴. Hypothèse cachée (V) : à fort champ, la loi de phase active tend vers g_N = ζa − a0 (décalage constant), valable seulement en phase active. |
| Q1 seuil | **[D, N] ; V corrige E** | ζ < 1 : champ spontané a_sp ≈ |ε|a0, énergie du vide −|ε|³a0²/(24πG). ζ > 1 : loi linéaire a ≈ g_N/ε ; écart à Milgrom de 10 % à g_N ≈ 22ε²a0, 50 % à 0,44ε²a0. **Le seuil n'est pas fixé par G seul** : avec une courbure f des rotors, ζ_c = 1 − 2f/(1 + f). Il est fixé par G **et** par la marginalité des rotors (F''(0) = 0). |
| Q2 thermostat | **NON (E = V) ; V corrige E** | T* = d/(6 ln 2) (E avait un facteur 2 de trop). Au vrai T*, la loi devient a ∝ g_N^{1/3} sous a ≈ 1,4 d·a0 (la température rend F quartique et supprime |y|³). **T* n'est pas un attracteur** : une polarisation statique ne libère qu'une énergie finie alors que l'expansion refroidit sans fin. Milgrom n'est sauvé que si d ≲ 1e-3. |
| Q3 relaxation | **[N] modèle OUI ; [D] physique CONDITIONNEL (V)** | Point fixe unique et stable pour ζ_∞ ∈ [0 ; 0,99] (200 conditions initiales) ; résidu ε* = −√(γd/(κa0²)), toujours du côté polarisé. **Hypothèse cachée majeure : ∂E/∂ζ = a²/2 > 0 ; une évolution de ζ qui fait baisser l'énergie donne κ < 0 (la polarisation éloigne ζ du seuil). κ > 0 exige une dynamique hors équilibre avec une source d'énergie continue.** Avec un temps de relaxation fini : oscillations amorties ; avec un retard : bifurcation de Hopf (cycle autour du seuil), retard toléré ≈ π/(4γ√(κd)). Domaines : sans terme de gradient, tout champ |a| = a_sp est un vide ; plis entre domaines ~137|ε| M☉/pc² [I]. |
| Q4 signature | **[Ca] (E = V)** | Champ extérieur universel indépendant de l'isolement. Lentilles : RAR fiable jusqu'à g_bar ≈ 1e-14 m/s² (Mistele et al. 2024) ; |ε*| ≲ 2e-3 (critère 10 %) à 1,4e-2 (50 %) ; κa0²/γ ≳ 1e3–1e5 pour d ~ 0,5. |
| Q5 ingrédient | **[D, N] (E = V)** | Changer l'amplitude globale (ζ, ou densité de rotors λ) préserve la pente 0,5, mais via λ, a0 dérive comme a0(2 − λ)³/λ (V). Changer le spectre des petits écarts casse la loi (gap ou température : g_N^{1/3} ; spectre ∝ Δ^s : pente 1/(1 + s)). Le modèle actuel ne contient aucun κ. |

## Verdict
**CONDITIONNEL, défavorable sous la forme actuelle.** Une relaxation peut amener la somme des termes linéaires (ζ − 1 et la contribution des rotors) près de zéro, ce qui est la vraie condition de la loi de Milgrom ; elle ne dérive pas l'égalité exacte, laisse un résidu du côté polarisé, et exige un raidissement par la polarisation (κ > 0) qui va contre la minimisation de l'énergie : il faut une source d'énergie hors équilibre. Le thermostat est exclu.

## Rétractations (E)
- « Le seuil est fixé par G seul, pas par les rotors » : faux ; il dépend aussi de la marginalité F''(0) = 0 des rotors.
- T* = d/(3 ln 2) : facteur 2 de trop.
- Implicite dans E : que κ > 0 soit naturel ; c'est l'inverse à l'équilibre.

## Précédents (V)
Criticalité auto-organisée par rétroaction : Sornette, J. Phys. I 2, 2065 (1992) ; Bonachela & Muñoz, J. Stat. Mech. P09009 (2009) ; Buendía et al., arXiv:2006.03020 (oscillation autour du point critique sans séparation d'échelles). Relaxation d'une constante : Abbott, PLB 150, 427 (1985) ; Graham, Kaplan & Rajendran, PRL 115, 221801 (2015), PRD 100, 015048 (2019) (arrêt sur une petite valeur négative). Weinberg, RMP 61, 1 (1989) (cité de mémoire).

## Ce que le dossier ne doit pas affirmer
1. Que la relaxation dérive l'égalité exacte U''_pol(0) = 4πG.
2. Que le seuil est fixé par G seul.
3. Que T* = d/(3 ln 2), ou que le thermostat est un attracteur ou préserve Milgrom.
4. Que κ > 0 découle du modèle.
5. Que le résidu est sans conséquence observable.
