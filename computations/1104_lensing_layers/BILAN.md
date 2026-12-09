# 1104 — BILAN : lentilles faibles et couches de transition épaissies par K_u

**Verdict : NON (E et V d'accord).** La valeur de K_u qui gèle les petits sphéroïdes (v26) raccourcit la zone où la loi est réalisée dans les halos des galaxies de faible masse. Contrairement à ce qu'on espérait, la loi est touchée en dessous de 300 kpc.

## r_0,9 (rayon où λ passe sous 0,9), K_u = 6,1e12 M⊙(km/s)²/kpc
| M_b (M⊙) | NFW hérité (E / V) | NFW, M200 ×2 (V) | loi jusqu'à r_ex, bord net (E / V) | loi puis hérité (V) | min(r_ex, 300) |
|---|---|---|---|---|---|
| 3e9 | 50 / 47 | 79 | 90 / 91 | 91 | 250 |
| 1e10 | 74 / 70 | 113 | 125 / 126 | 139 | 255 |
| 3e10 | 130 / 123 | 187 | 151 / 155 | 199 | 260 |
| 6e10 | 185 / 177 | 256 | 253 / 232 | 280 | 300 |
| 1e11 | 256 / 243 | 327 | 329 / 331 | 375 | 300 |

- Avec K_u ×0,7 ou ×1,4, r_0,9 varie d'un facteur 0,8 à 1,25 : le verdict ne change pas.
- La couche de transition est indépendante de l'échelle en ln r (épaisseur ≈ 4,4 V_∞/V). On ne peut donc pas à la fois geler les naines de ~15 km/s et laisser polarisés sur 300 kpc les halos de 80–110 km/s.
- Seul un profil de charge à la loi prolongé jusqu'à la paroi (sans épuisement) repousserait r_0,9 au-delà de 150 kpc. L'épuisement décrit par l'article l'exclut.
- Écart d'inventaire relevé par V : avec la relation de Kravtsov 2018 (M200c), r_ex = 107–254 kpc. Les r_ex de l'article (250–540) demandent des halos environ deux fois plus massifs. À revoir dans l'article.

## Loi à λ partiel (Q3)
- **Forme cohérente avec l'énergie de sélection (V)** : g_b = λ𝒱'(q) − (1−λ)² q. La charge sent la fraction (1−λ)² de sa propre gravité. L'équilibre au repos exige un champ q supérieur au champ fantôme, et donc plus de charge.
  La forme d'E, g_b + q = λ𝒰1'(λq), est une borne pessimiste. La conclusion est la même dans les deux cas.
- **Rayon jusqu'où la loi tient au repos** (état « loi jusqu'à r_ex ») : 103 / 134 / 167 / 243 / 345 kpc pour M_b = 3e9 / 1e10 / 3e10 / 6e10 / 1e11. Pour les tranches de faible masse de KiDS, la zone où la loi est réalisable passe de r_ex à ~0,4–0,65 r_ex.
- **Lentille à 300 kpc** : la vitesse peut tomber 15 à 40 % sous la loi si la charge garde une répartition héritée. Le χ² n'a pas été chiffré, faute des données de Mistele dans le dépôt.

## Q4
Le déficit de 4,6σ au-delà de 300 kpc ne change pas d'ordre de grandeur (V) : λ ne modifie ni l'inventaire ni la paroi. Le vrai dommage est sous 300 kpc, pour M_b ≲ 3e10.

## Lecture
Le mécanisme de v26 (u par domaine, nul au bord, raideur K_u) a un coût observationnel net : la loi est raccourcie dans les halos de faible masse. Il faut soit une autre forme de coût de bord (qui pèse sur les petits domaines sans épaissir les grands), soit renoncer à ce mécanisme pour les naines. Mention à ajouter dans l'article v26.
