# 1266 — BILAN : d'où vient le « 2 » ? Origine géométrique de la densité d'états linéaire du vide

20 décembre 2026. Mode à temps limité : le rapport de V (V/V_1266.md ; v1_mesure_distributions, v2_robustesse, v3_terme_log, v4_born_noeuds et sorties) tient lieu d'analyse. E l'a relu et a contrôlé : |n·m| uniforme sur [0,1] pour deux directions isotropes (Archimède, histogramme à 0,2 % près) ; densité normalisée d'un cône de Dirac à coupure circulaire W = 1/3 : 2ξ/W² = 18ξ ; 5/8 = 1/2 + 1/8.

## Résultats
1. **Mesure des couches [D]** : N(ξ) = ξ·ρ(ξ) avec ρ = 3 uniforme. Le facteur ξ est la longueur du pseudo-spin d'une couche. La tangence des rotors (rayon = hauteur du centre) rend chaque couche critique à elle seule (∫N/ξ = ∫ρ = 1 n'est que la normalisation) et donne ce poids ξ. Posés [P] : la tangence ; Δ linéaire en |n·m| (avec (n·m)², la réponse serait en g_b^{2/3}) ; isotropie et indépendance ; coupure 1/3 = 1/d.
2. **Le « 2 » = 1 + 1 [D]** : une puissance vient de l'**équateur de nœuds** n ⊥ m, qui donne ρ(0) fini en toute dimension ; l'autre vient de la **longueur du spin**. La dimension 2 de S² n'explique pas la linéarité : elle rend seulement ρ plate (Archimède), d'où a_sat = a_prof, le 5/8 et un 72 rationnel. Règle générale : N ∝ ξ^{k/s} (codimension k des nœuds, ordre d'annulation s). La projection d'une direction sur un plan échoue (g_b^{1/3}).
3. **Graphène et ³He** : normalisée, N/∫N = 18ξ est **exactement** la densité d'un cône de Dirac à coupure circulaire (modèle de Kopnin–Sonin à μ = 0) ; c'est aussi la loi de Lambert. Le « plan du graphène » est celui des directions internes, non un plan de l'espace. Phase polaire de ³He : identité exacte au niveau des nœuds (gap Δ₀|cos θ|, Δ₀ = 1/3), pas pour la densité d'états (facteur π/2 et queue en ln).
4. **Le 72 [D sachant P, N, I]** : au couplage critique, N_Λ = 8/ξ_m² = 72 ; en dimension d : 19,7 (d = 2), 72 (d = 3), 177,7 (d = 4) ; seul d = 3 tombe dans la fenêtre 45–100. Lien largeur de bande ↔ Λ : seulement par le postulat ε_Λ = B²/4πG [P] ; aucun argument naturel trouvé [O].
5. **Robustesse [N]** : exposant ½ et criticité robustes ; déplacer la coupure ne change que l'échelle ; déformations de forme < 0,034 dex (dispersion observée de la RAR < 0,13 dex). Mais une déformation non renormalisée brise la criticité : ε_G ≈ −ε/3, d'où |ε| ≲ 4×10⁻⁴.
6. **Correction à la v27 [D, N, accord 10⁻⁵]** : le coefficient 5/8 exige ρ′(0) = 0 ; sinon un terme −(r₁/16r₀²) g_b ln(1/g_b) apparaît et la formule (iv) de l'annexe Dirac perd son sens. Les projections isotropes en sont exemptes.

## Pépites
- **5/8 = ½ (point de Dirac) + ⅛ (bord net de la bande)** [D].
- **a_sat = a_prof** est la signature d'un cône pur à bord net [D].
- **Lecture de Born** : la probabilité |⟨n|m⟩|² d'un qubit est exactement uniforme et redonne N = 3ξ [D pour la distribution, I pour la physique] ; pour des spineurs à 4 états, elle ne l'est pas (a_sat/a_prof = 3/2).
- Le 72 n'apparaît naturellement qu'en dimension 3 [N, I].

## Propositions (non appliquées)
Paragraphe LaTeX « D'où vient la densité d'états linéaire » et deux corrections ponctuelles (puce « Mesure » de app:rotors ; domaine de validité de la formule (iv) de app:dirac), dans V/V_1266.md.

## Références
Vérifiées : Kopnin–Sonin ; Kamppinen et al. (ligne de nœuds de ³He) ; Kuperberg ; Coll–Dodd–Harrison ; Lelli et al. 2017. De mémoire : paramètres de Planck 2018.
