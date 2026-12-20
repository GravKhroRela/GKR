# 1274 — PROTOCOLE : dynamique des pseudo-spins des couches ; mode d'amplitude, son amortissement et l'inertie de la polarisation du vide

Écrit le 20 décembre 2026, avant tout calcul. V lit ce fichier et V/CONTEXTE.md ; jamais E/.

## Question

La GKR n'a pas de dynamique propre de la polarisation du vide (question ouverte « Dynamique du vide ») ; l'écriture de Maxwell de la cohésion donne des modes transverses de période 2π√κ/c ≈ 6 500 ans et la causalité demande que l'inertie des liens soit au moins égale à la cohésion. La revue de la phase polaire montre qu'aucun travail ne traite les modes d'amplitude de la phase polaire ni de la PdB faiblement distordue. Or l'énergie des couches de la GKR est exactement celle de pseudo-spins BCS : leur dynamique (équations d'Anderson) est donc déterminée, à l'échelle d'énergie E_c des couches près. Ce dossier en tire le mode d'amplitude de l'amplitude transverse y, son amortissement par le continuum, et l'inertie effective de la polarisation.

## Modèle (fixé ; voir V/CONTEXTE.md)

Pseudo-spins de couche σ_ξ (spin 1/2, ou vecteur classique de norme 1/2 dans l'état fondamental), champ effectif b_ξ = (y(t), 0, ξ) en unités de l'énergie des couches, dσ_ξ/dt = 2 b_ξ × σ_ξ (temps en unités de ħ/E_c), autocohérence y(t) = g_b/(2B) + ν ∫₀^{1/3} N(ξ) σ_ξ^x(t) dξ / (1/2) avec la normalisation qui redonne à l'équilibre y = g_b/(2B) + ν y K(y), K(y) = ∫N/√(ξ²+y²). N(ξ) = 3ξ, ν = 1, θ = 0. La source g_b est statique, ou modulée faiblement pour la réponse.

## Questions

1. **Équilibre [D]** : vérifier que l'état stationnaire (σ_ξ aligné ou anti-aligné sur b_ξ selon la convention de signe, à préciser) redonne exactement l'équation de gap et la loi de la v28 avec cette normalisation.
2. **Réponse linéaire [D attendu]** : linéariser autour de l'équilibre (y₀ > 0, fixé par g_b) et calculer la réponse χ(ω) = δy/δ(g_b/2B) (ou celle du champ de la charge q). Donner sa forme fermée si possible (intégrales sur ξ de N(ξ)/[E(4E² − ω²)] et analogues), sa limite statique (qui doit redonner dy/dg_b de la loi) et le seuil du continuum (attendu 2y₀).
3. **Mode d'amplitude [D/N]** : existe-t-il un pôle de χ(ω) sous le continuum (mode lié), au seuil (comme le Higgs BCS à 2Δ), ou seulement une résonance amortie ? Donner sa fréquence et son amortissement en fonction de y₀ (donc de g_b), et la comparaison au cas d'un gap constant (BCS ordinaire, mode à 2Δ). Rôle de la criticité (ν = 1) : la masse du mode s'annule-t-elle quand g_b → 0, et comment (loi de puissance) ?
4. **Inertie [D/N]** : développer χ(ω)⁻¹ = χ(0)⁻¹[1 − ω²/Ω²(y₀) + …] à basse fréquence et donner Ω(y₀). En déduire un terme cinétique effectif de la polarisation, M_pol |∂_t P|², en unités de la v28 (avec l'échelle E_c, laissée libre), et le temps de réponse local τ(g_b) = 1/Ω.
5. **Échelles [N, I]** : pour E_c = mc² = 3 eV (hypothèse de la v28), et pour E_c libre, donner τ aux champs galactiques (g_b/a₀ = 10⁻⁴ à 10) ; comparer à la période des modes transverses de Maxwell (≈ 6 500 ans), aux temps dynamiques galactiques (10⁸ ans), et à la condition de causalité « inertie des liens ≥ cohésion » : l'inertie dérivée la satisfait-elle, et pour quel E_c ?

## Critères

- Q1–Q2 : forme fermée confirmée par intégration directe des équations de pseudo-spin (petite modulation, transformée de Fourier) à 10⁻³ relatif en au moins trois fréquences.
- Q3 : préciser si le mode est un pôle réel, un pôle complexe (largeur donnée) ou un seuil sans pôle.
- Q5 : dire franchement si l'inertie dérivée est pertinente (temps de réponse comparables à des temps galactiques) ou négligeable (polarisation instantanée en pratique), et ce que cela implique pour l'Étage II « sans dynamique propre ».

## Livrables

E : E/. V : V/V_1274.md, scripts V/v1274_*.py, sorties. Statuts [D], [C], [Ca], [N], [P], [I], [O]. Ne rien forcer ; signaler toute erreur du protocole (normalisations comprises).
