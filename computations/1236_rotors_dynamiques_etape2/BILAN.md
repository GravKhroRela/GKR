# 1236 — BILAN : rendre le modèle dynamique (2) — dynamique inertielle et covariante des rotors à l'Étage I

19 décembre 2026. Protocole écrit avant calcul ; V indépendant (`V/V_1236.md`, scripts v2–v5), relu par E. Aucun dossier E/ lu par V.

## Verdict : une action dynamique des rotors satisfait tous les critères, sous une forme « de Maxwell » [D, N, Ca]
- **Forme retenue** : 𝐗 comme 1-forme tangente aux tranches, 𝓛_rot = −(κ/2)4πG{λ_tot[½F_{μν}F^{μν} + (∇^μX_μ)²] − ∂_μλ_tot(X^ν∇_νX^μ − X^μ∇_νX^ν)} − U_u(|𝐗|) − 𝐏_vac·𝐠_T + contraintes (obstacle, Gauss par étiquette, lissage), F = dX. LaTeX complet : `V/V_1236.md`, Q8.
- **Critères** : fronts tous exactement à c (graviton TT, horloge, u, 𝐗) ; énergie bornée inférieurement, aucun mode négatif ; limite statique identique à la v27 (avec le terme de paroi ; contact issu de (∇·X)²) ; ε_G(ω) ≡ 0 à toute fréquence (la partie qui compense l'autogravité est liée à la charge par la contrainte de Gauss, instantanée, non retardée) ; aucune contrainte observationnelle dégradée (principe d'équivalence η ≈ 2×10⁻¹¹, inertie compressive 10⁻¹²–7×10⁻⁹, barres ≤ 10⁻⁹, pulsars ≤ 10⁻¹⁶).
- **Ce qui vibre** : seuls les 2 modes transverses de 𝐏_vac, gap c/√κ ≈ 3,1×10⁻¹¹ s⁻¹ (~6 500 ans) ; Dirac : 8 contraintes de seconde classe, 8 degrés de liberté au total pour une galaxie isolée. Obstacle : n_vac ≡ 0 à chaque instant dans un domaine borné (pas de choc, pas de dissipation, pas de frein).
- **Exigences de la question ouverte « Rotors dynamiques »** : (a) énergie positive avec la bonne densité gravitationnelle, (b) inertie portée par la même déformation que la cohésion, (c) couplage au courant, à la métrique, à l'horloge et stabilité : satisfaites [D, N], en limite newtonienne et sur les secteurs calculés.
- **Contrôles** : la forme non covariante redonne v/c = 1,0003–1,0026 (dont le 1,0006 de la v27), exclue ; la forme de travail de 1235 (|∇X|² projeté) fait sortir le graviton du cône de ≤ κλp²/c⁴ ≤ 1,5×10⁻¹⁶, comme le c₁₃ d'Einstein–éther, exclue.

## Correction pour la v27
« c_GW = c » : avec la cohésion |D𝐗|² couplée à la métrique (forme actuelle), le graviton sort du cône de ≤ 1,5×10⁻¹⁶ dans les domaines polarisés ; l'écriture de Maxwell (½F² + div²) le rend exact.

## Reste ouvert
Symbole principal complet en ADM ; problème de Cauchy au bord des domaines (coefficient cinétique → 0 quand λ → 0) ; énergie positive en relativité générale complète ; J_b = κ posé ; fusion d'étiquettes en dynamique. La paroi n'est pas tenue (lemme de signe intact, aucune poussée venue des rotors).

## Étape 3
En symétrie sphérique 𝐏_vac ≡ 0 : l'Étage II de la v27 avec u en Klein–Gordon est exact à 10⁻⁵ près. L'étape 3 ne pourrait tester que des effets de flux, déjà fermés en 1231 (front de flamme) ; E recommande de ne pas la lancer comme test de paroi.
