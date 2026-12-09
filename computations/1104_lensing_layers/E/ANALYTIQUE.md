# 1104 — E : analyse

Code : cellules de calcul (sorties e1104.csv et e1104_rex.csv), solveur e1103.Fmin_relaxed, K_u = 6,1e12 M⊙(km/s)²/kpc (×0,7, ×1,4 en sensibilité). Halo hérité : relation de Kravtsov+2018 (log M1 = 11,43, log ε = −1,663, α = −1,75, δ = 4,29, γ = 0,595), Dutton–Macciò, charge = 0,84 NFW.

## Q1–Q2 — r_0,9 (rayon où λ passe sous 0,9), à K_u = 6,1e12
Trois profils de charge ont été testés :
| M_b (M⊙) | NFW hérité, bord à 12,55 ρ̄_c | charge de la loi jusqu'à la paroi | charge de la loi tronquée à r_ex (bord net) |
|---|---|---|---|
| 3e9 | 50 kpc | 165 | 90 (r_ex = 250) |
| 1e10 | 74 | 306 | 125 (255) |
| 3e10 | 130 | 471 | 151 (260) |
| 6e10 | 185 | 596 | 253 (400) |
| 1e11 | 256 | 697 | 329 (495) |

λ à 200 kpc pour la troncature à r_ex (le profil le plus fidèle à l'article, où la charge porte la masse fantôme jusqu'à l'épuisement) : 0,10 / 0,26 / 0,48 / 0,99 / 1,00.
Sensibilité : avec K_u ×0,7, r_0,9 = 110–350 kpc ; avec ×1,4, 70–300 kpc.

**r_0,9 < 150 kpc pour M_b ≤ 1e10 M⊙ (troncature à r_ex) et pour M_b ≤ 3e10 M⊙ (NFW hérité).** Seul le profil prolongé jusqu'à la paroi reste au-delà de 150 kpc. Or ce profil est incompatible avec l'épuisement décrit par l'article.

## Q3 — La loi là où λ < 1 (D)
Charge au repos dans un domaine borné : le soutien vaut λ𝒰1'(λp), et l'équilibre s'écrit λ𝒰1'(y) = g_b + y/λ, avec y = λp. Comme 𝒰1'(y) ≈ y + y²/a0, cela donne y²/a0 − y(1/λ² − 1) ≈ g_b/λ. Pour λ < 1, la solution pousse y vers a0, donc p ≈ a0/λ.
- Un soutien partiel ne fait pas disparaître l'équilibre. Il le déplace vers un champ de charge de l'ordre de a0/λ : la charge se contracte jusqu'à ce que son champ atteigne ~a0.
- Là où λ décroît (100–300 kpc pour les galaxies de faible masse), la charge n'est donc plus au profil de la loi. Elle se concentre vers l'intérieur, à masse totale fixée.
- Effet sur la lentille : ΔΣ entre 100 et 300 kpc s'abaisse, puisque la masse est déplacée vers l'intérieur. La vitesse circulaire de lentille à 300 kpc ne garde que la masse enclose.
- Ordre de grandeur : pour M_b = 3e9–1e10, la partie de la charge comprise entre r_0,9 et r_ex (≈ 40–60 % de la charge du domaine) se replie à l'intérieur.

## Q4
Les tranches de faible masse de KiDS (M* ≲ 1e10) perdraient la loi au-delà de ~100 kpc, et non plus seulement au-delà de r_ex. L'accord sous 300 kpc, aujourd'hui à égalité avec la loi, se dégraderait dans ces tranches. Il faudrait refaire la comparaison avec les données de Mistele.

## Verdict E
**NON selon le critère** : r_0,9 < 150 kpc pour au moins une tranche de KiDS, avec les deux profils compatibles avec l'épuisement.
- La valeur de K_u qui gèle les sphéroïdes rend les transitions trop épaisses pour les halos des galaxies de faible masse.
- Les deux exigences (geler les naines de 15 km/s, laisser polarisés les halos de 80–110 km/s sur 300 kpc) entrent en conflit, parce que la couche est indépendante de l'échelle en ln r : épaisseur ≈ 4,4 V_∞/V.
