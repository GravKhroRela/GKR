# 1142 — E : analyse (e1142.py, out_e1142.txt)

## Q1 — Inventaire
| M_b | M200 (Kravtsov ×1) | paroi | r_ex ×1 | r_ex ×2 |
|---|---|---|---|---|
| 3e9 | 1,35e11 | 236 | 107 | 215 |
| 1e10 | 2,27e11 | 283 | 101 | 202 |
| 3e10 | 5,21e11 | 378 | 137 | 274 |
| 6e10 | 9,52e11 | 467 | 180 | 359 |
| 1e11 | 1,72e12 | 575 | 254 | 508 |

- **C1 NON pour r_ex.** Les valeurs de l'article (250–540 kpc, 360 pour la Voie lactée) demandent des halos deux fois plus massifs que Kravtsov 2018. C'est l'écart déjà relevé en 1104.

## Q2 — Lentilles (Mistele et al. 2024, All ; M_b de chaque tranche ajusté sur la loi sous 300 kpc)
| inventaire | χ² ≤ 300 kpc (32 points) : loi / théorie | χ² ≤ 1 Mpc (48 points) : loi / théorie |
|---|---|---|
| ×1 (Kravtsov) | 38,1 / **54,6** | 55,9 / **269** |
| ×2 (celui de l'article) | 38,1 / 38,2 | 55,9 / 94 |

- Ce χ² ajuste M_b sur la loi et ne compte pas le gaz chaud ; il diffère de celui de l'article (73 avec le gaz).
- Avec Kravtsov, la théorie perd Δχ² = +16,5 sous 300 kpc : il n'y a plus « jeu égal », car l'épuisement entre dans la zone 100–260 kpc pour les trois tranches basses. Au-delà, l'écart devient énorme (Δχ² ≈ +210).
- Avec l'inventaire ×2, l'accord sous 300 kpc est retrouvé, mais le déficit au-delà demeure (Δχ² ≈ +38).
- Les couches de K_u (1104) et la compression à paroi libre (1114) ne sont pas incluses. Elles ne feraient qu'aggraver : **ce sont des bornes optimistes**.

## Conclusions E
- **C1 : NON.** r_ex est surestimé d'un facteur 2 par rapport à Kravtsov. « Jeu égal sous 0,3 Mpc » n'est vrai qu'avec des halos deux fois plus massifs que la relation de Kravtsov.
- **C2 : conditionnel.** Même avec ces halos, l'accord sous 300 kpc suppose une paroi tenue (1114) et des couches minces (1104). Sans solution de paroi, il n'y a pas d'équilibre stable à la loi.
- **C3 :** voir le rapport de V sur la note de l'auteur.
- **Pour l'article.** Les paragraphes « Épuisement » et « Lentilles faibles » doivent :
  - donner r_ex ≈ 100–250 kpc (Kravtsov) ;
  - dire que l'accord sous 300 kpc demande un inventaire environ deux fois plus grand ;
  - préciser que tout est conditionnel à la tenue de la paroi.
