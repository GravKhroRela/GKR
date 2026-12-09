# Dossier 1092 — Une cohésion qui durcit sous sa propre tension

Écrit le 9 décembre 2026, avant tout calcul. Idée de l'auteur : « la cohésion est un fil légèrement élastique dont l'élasticité durcit » ; choix de l'auteur : « le fil se raidit selon sa propre tension » (forme locale, sans règle ajoutée).

## Hypothèse
La raideur de la cohésion suit la raideur des rotors au point considéré : κ_eff(q) = κ0 [𝒰1''(q)]^n, avec 𝒰1''(q) = 1/s + 1/s³ − 1, s = √(1 − q/a0) (≈ 1 en champ faible, → ∞ à saturation). n = 0 : cohésion constante (1087) ; **n = 1** : fil aussi raide que le milieu ; **n = 2** : cohésion portée par le gradient du champ conjugué g = 𝒰1'(q) (|∇g|² = 𝒰1''²|∇q|²). Aucune constante nouvelle (κ0 seul, comme en 1087) ; statut P.

## Analytique (D)
Fonctionnelle radiale J[q] = ∫ r² {𝒱(q) − g_b q + (κ(q)/2)[q'² + 2q²/r²]} dr, 𝒱 = 𝒰1 − q²/2. Équation d'Euler–Lagrange ; convexité (unicité) : condition sur κ(q) ; longueur de cohésion ℓ_c en champ faible et en champ fort ; contrôle numérique de l'unicité (plusieurs départs).

## Tests (C), même méthode que le test de robustesse de 1087
SPARC Q < 3, i ≥ 30°, distance, inclinaison et Υ_d libres par galaxie (mêmes a priori), Υ_b = 1,4 Υ_d. κ0 ∈ {0,03 ; 0,1 ; 0,3 ; 1 ; 3} kpc², n ∈ {1, 2} ; référence n = 0 et loi seule (sorties de 1087c).
- T1 : Δχ² global face à la loi seule et face à n = 0 au meilleur κ0 global ; bootstrap sur les galaxies ; par classe.
- T2 (**décisif**) : κ0 préféré par galaxie ; Spearman avec log M_b, avec la même règle de sélection qu'en 1087c (gain > 4 sur la loi seule) et les deux contrôles (gain > 4 et > 9 sur la valeur globale).
- T3 : galaxies à cœur (DDO 154, DDO 168, IC 2574, NGC 3109) et spirales denses.

## Critères (fixés maintenant)
- **OUI** (le fil durcissant explique la tendance) : pour n = 1 ou 2, Spearman |ρ| ≤ 0,2 (ou p > 0,05) sous la règle principale, et Δχ² global au meilleur κ0 ≤ celui de n = 0 (pas de perte).
- **PARTIEL** : la corrélation baisse nettement (|ρ| diminué de moitié) sans disparaître, ou disparaît au prix d'une perte de χ² < 50.
- **NON** : corrélation inchangée (|ρ| > 0,5) ou perte de χ² > 50.

## V
Agent indépendant, son propre solveur, ne lit jamais E/.

## Addendum A (9 décembre 2026, écrit avant le calcul)
Résultat de la grille : E et V concordent (n = 2 : ρ = 0,239, p = 0,042, Δχ² −269/−270 face à n = 0 ; n = 1 : ρ = 0,36/0,40). Verdicts sur la grille : n = 2 PARTIEL, n = 1 NON.
Défaut identifié : grille de 5 valeurs, effets de bord (18 galaxies au sommet, 7 en bas) qui faussent les rangs.
Test A : même ajustement, mais log10 κ0 continu et libre par galaxie (bornes κ0 ∈ [10⁻³, 30] kpc²), avec D, i, Υ_d libres, pour n = 2 et, en témoin, n = 0. Règle de sélection inchangée : galaxies dont le meilleur ajustement bat la loi seule de plus de 4 (loi seule reprise de la grille). Statistique : Spearman entre log κ0 ajusté et log M_b ; galaxies à la borne comptées et signalées.
Critère inchangé : OUI si |ρ| ≤ 0,2 ou p > 0,05, sans perte de χ² ; sinon PARTIEL ou NON comme plus haut. Le témoin n = 0 doit garder une corrélation nette (sinon le test continu n'a pas de puissance).
