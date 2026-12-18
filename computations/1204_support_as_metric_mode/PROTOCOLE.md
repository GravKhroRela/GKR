# 1204 — PROTOCOLE : le soutien comme mode de la métrique (voie A)

Écrit le 18 décembre 2026, avant tout calcul. Demande de l'auteur : « la voie A ». Contexte : 1200 (δ = 0 exige « raideur du soutien = G ») ; 1201–1203 (cette égalité ne sort ni du hamiltonien des rotors ni de la mer de l'octet) ; V_1203 : en RG statique, l'énergie s'écrit (1/8πG)∫[0·(∇φ)² + 2∇φ·∇ψ − (∇ψ)²], le terme en ψψ ayant le coefficient 1/8πG et le mauvais signe. Idée : la RG contient peut-être déjà un « soutien » de raideur exactement 1/8πG, que la charge pourrait occuper. Statuts : [D], [C], [Ca], [N], [P], [I], [O].

## Ce que la v26 exige (rappel)
Énergie de la charge en présence des baryons : E0[q] = (4πG)⁻¹ ∫ [𝒱(|q|) − g_b·q], avec 𝒱 = 𝒰₁ − q²/2 qui commence en q³/(3a0). Trois propriétés au second ordre :
(i) interaction charge–baryons newtonienne normale (masse active de la charge = sa densité ρ_c, coefficient 1) ;
(ii) énergie propre quadratique de la charge nulle (le soutien compense exactement −q²/8πG) : on note δ le coefficient résiduel, δ = 0 exigé (SPARC |δ| ≲ 0,03) ;
(iii) la charge tombe comme tout corps : masse inerte = masse grave (principe d'équivalence de la charge, dossier 1061).
Plus une exigence d'observation : la masse que la charge présente aux lentilles doit être celle qu'elle présente à la dynamique (γ = 1 de la v26 ; RAR des lentilles faibles compatible avec la RAR dynamique).

## Cadre
Champ faible statique, jauge newtonienne : ds² = −(1 + 2φ)dt² + (1 − 2ψ)dx². Action d'Einstein–Hilbert au second ordre ; couplage de la matière ½ h_μν T^μν (densité d'énergie ρ couplée à φ, pression isotrope p couplée à ψ par 3pψ). Variante khronométrique (forme relativiste de la GKR : khronon de Blanchet–Skordis, β = λ = 0) : terme α a_μ a^μ /(16πG), a_i = ∂_i φ en statique.

## Questions
- **Q1 (D)** : énergie statique sur la solution en RG avec ρ et p. Montrer ou réfuter : E = −(1/8πG)∫(∇φ)² + (1/8πG)∫(∇(φ − ψ))². Le glissement σ = φ − ψ porte-t-il une énergie positive de coefficient exactement 1/8πG ?
- **Q2 (D)** : une composante « charge » couplée par ∫ρ_c(a φ + b ψ) (a : densité d'énergie, b = 3p/ρ_c), plus des baryons (a = 1, b = 0), et le terme khronométrique α. Calculer, en fonction de (a, b, α) : la constante de Newton effective G_N ; le coefficient d'interaction charge–baryons ; le coefficient d'énergie propre de la charge (δ). Trouver toutes les solutions de (i) et (ii).
- **Q3 (D)** : pour ces solutions, masse inerte (ρ + p) rapportée à la masse active ; masse vue par les lentilles (φ + ψ) rapportée à la masse dynamique (φ). Conclure sur (iii) et sur γ.
- **Q4 (D/I)** : théorème de Tolman–Laue : un système statique isolé à T^μν conservé peut-il porter la contrainte exigée ? Que change une paroi qui tient la contrainte (domaine borné de la v26) ? Conséquence pour le champ lointain.
- **Q5 (Ca)** : avec le terme khronométrique, δ = 0 se ramène-t-il à une condition sur un nombre pur ? Laquelle, et est-elle compatible avec les bornes post-newtoniennes sur α ?
- **Q6 (I)** : comparaison avec ce que mesurent les lentilles faibles autour des galaxies isolées (RAR des lentilles).

## Critères (fixés maintenant)
- **C1** : OUI si la RG fournit une énergie positive de coefficient exactement 1/8πG (Q1).
- **C2** : OUI si une charge peut l'occuper avec (i) et (ii) ; donner les conditions.
- **C3** : OUI si ces conditions respectent (iii), γ = 1 et Tolman–Laue.
- **C4** : dans la variante khronométrique, δ = 0 ⇔ condition sur un nombre pur d'ordre un, compatible avec les bornes ? (OUI / NON / PARTIEL)
- **Verdict** : la voie A dérive-t-elle δ = 0 ? OUI seulement si C1, C2, C3 sont OUI.

## V
Agent indépendant, code propre (sympy), ne lit jamais E/. Écrit dans V/ seulement.
