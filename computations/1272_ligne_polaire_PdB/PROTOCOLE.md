# 1272 — PROTOCOLE : le vide sur la ligne polaire → PdB, son extrémité à T = 0, et ce que coûte une température du vide

Écrit le 20 décembre 2026, avant tout calcul. V lit ce fichier et V/CONTEXTE.md ; jamais E/.

## Question

La revue `revue_phase_polaire_he3.md` conclut que le postulat U″_pol(0) = 4πG_N place le vide de la GKR sur la ligne de transition polaire → PdB, à son extrémité de température nulle. En hélium 3, cette ligne se traverse continûment en couplage faible, et sa température T_PB est fixée par la brisure de paires des composantes transverses. Ce dossier traduit cette image dans le modèle de couches de la GKR et en tire ce qui est calculable : la ligne θ_PB(ν), les exposants sur la ligne et à son extrémité, le passage de l'une à l'autre, la contrainte observationnelle sur la température du vide dans chacun des deux scénarios, l'absence (ou non) d'un épinglage statique, et la sélection d'une réponse « B » (gap complet) plutôt que « A » (gap à points de nœuds).

## Modèle (fixé ; voir V/CONTEXTE.md)

Couches ξ ∈ [0, 1/3], N(ξ) = 3ξ, couplage ν (ν = 1 : point critique de la v28), température des couches θ (en unités de l'énergie des couches), noyau
K_ν,θ(y) = ν ∫₀^{1/3} N(ξ) tanh(E/θ)/E dξ, E = √(ξ² + y²) (convention « écart linéaire » de l'annexe A de la v28),
loi : g_b = 2B y [1 − K_ν,θ(y)], q = B y K_ν,θ(y), g = g_b + q, B = 6 a₀.
Énergie libre des couches (pour Q5) : F(y) = y²/2 + ν G_θ(y) − y g_b/(2B), avec G_θ la somme des énergies libres des pseudo-spins à deux niveaux d'énergies ±E, ramenée à zéro en y = 0.

## Questions

1. **La ligne [D attendu]** : pour ν > 1, une amplitude spontanée y₀ ≠ 0 (g_b = 0) existe pour θ < θ_PB(ν). Donner θ_PB(ν) exactement ou par un développement contrôlé (ν − 1 petit), et vérifier numériquement. Comparer à la forme de Kopnin–Sonin citée dans la v28 (T_c ∝ ξ_m(ν − 1), facteur ln 2), en précisant la convention.

2. **Exposants à l'extrémité et sur la ligne [D attendu]** : à θ = 0, ν = 1, la v28 donne β = 1, γ = 1, δ = 2. Sur la ligne à θ > 0 (ν = ν_c(θ)), calculer β, γ, δ par développement de K en y à θ fixé (attendu : Ginzburg–Landau, β = 1/2, δ = 3). Donner le coefficient c(θ) du terme en y² de K_ν,θ(y) − K_ν,θ(0) et son comportement quand θ → 0.

3. **Passage [Ca, N]** : sur la ligne (ν = ν_c(θ)), la réponse q(g_b) passe de q ∝ g_b^{1/3} (y ≪ θ) à q ∝ g_b^{1/2} (y ≫ θ). Donner la loi de passage (variable d'échelle y/θ ou g_b/(θ² a₀), à établir) et la pente locale d ln q / d ln g_b en fonction de g_b/a₀ pour θ = 10⁻⁴, 10⁻³, 10⁻².

4. **Contrainte sur la température du vide [N]** : deux scénarios. (a) ν = 1 fixé (extrémité à θ = 0, le vide chaud devient sous-critique) : retrouver la borne de la v28 (garder 99 % du supplément profond jusqu'à g_b = 4×10⁻⁵ a₀ demande θ ≲ 6×10⁻⁴) ; (b) le vide reste sur la ligne (ν = ν_c(θ)) : quelle borne sur θ pour que la pente locale reste dans [0,45 ; 0,55] (et, séparément, que q reste à 1 % de la loi à θ = 0) jusqu'à g_b = 4×10⁻⁵ a₀ ? Dire lequel des deux scénarios est le moins contraint.

5. **Épinglage statique [D attendu]** : montrer si l'énergie libre des couches, prise comme fonction de ν, peut fixer ν = 1. Cas sans matière (g_b = 0, y = 0) et avec matière (g_b > 0). Si ν est une variable libre de minimisation, que donne ∂F/∂ν = 0 ? Conclure sur l'existence d'un épinglage par la seule statique de l'équation d'état.

6. **Couplage faible : réponse B contre réponse A [D ou N]** : au point critique (θ = 0, ν = 1), comparer pour une même norme quadratique moyenne de l'amplitude induite deux fermetures de la ligne de nœuds : B (E² = ξ² + y², gap complet) et A (E² = ξ² + y² s², où s est le sinus d'un angle interne uniforme sur la sphère, gap nul en deux points ; normaliser ⟨s²⟩·y_A² = y_B²). Quelle fermeture abaisse le plus l'énergie des couches au premier ordre non nul (terme cubique) ? En déduire si le modèle de couches en couplage faible sélectionne la réponse B, et ce que donnerait la réponse A pour la pente profonde.

## Critères

- Q1–Q2 : un résultat [D] doit être confirmé numériquement à 10⁻⁶ relatif (ou mieux) en au moins trois points.
- Q4 : les bornes sont données à un facteur 1,2 près ; les écrire comme bornes sur θ et, avec l'échelle E_c des couches, sur k_BT_vide = θ E_c.
- Q6 : le résultat dit « sélection B » si l'énergie B est inférieure à l'énergie A pour toute amplitude petite à norme fixée ; sinon « sélection A » ; « indéterminé » si la comparaison dépend de la normalisation retenue, à expliciter.

## Livrables

E : E/ (dérivations, scripts, sorties). V : V/V_1272.md, scripts V/v1272_*.py, sorties. Statuts [D], [C], [Ca], [N], [P], [I], [O]. Ne rien forcer ; signaler toute erreur du protocole ou du contexte.
