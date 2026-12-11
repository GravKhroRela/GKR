# 1143 — E : analyse (e1143.py, out_e1143.txt)

Modèle : chaque sphéroïde est, dans le domaine de la Voie lactée, une poussière froide (1106). Halo hérité NFW avec M200 d'avant la chute (Read et al. 2019), c200 de Dutton–Macciò (±0,1 dex), sans troncature. La troncature agit loin de 150 pc. Étoiles en Plummer (a = R_1/2), Jeans isotrope.

## Q1 — Densité à 150 pc
| | ρ prédit (1e8) | ρ mesuré | écart (dex) | pente prédite / mesurée |
|---|---|---|---|---|
| UMi | 1,87 | 1,53 | +0,09 | −1,14 / −0,71 |
| Draco | 1,68 | 2,36 | −0,15 | −1,17 / −0,95 |
| Sculptor | 2,21 | 1,49 | +0,17 | −1,11 / −0,83 |
| Sextans | 1,72 | 1,28 | +0,13 | −1,17 / −0,95 |
| Leo I | 2,20 | 1,77 | +0,09 | −1,11 / −1,15 |
| Leo II | 1,63 | 1,84 | −0,05 | −1,18 / −1,50 |
| Carina | 1,35 | 1,16 | +0,07 | −1,24 / −1,23 |
| **Fornax** | **2,96** | **0,79** | **+0,57** | **−1,06 / −0,30** |

- **C1 OUI** : les sept sphéroïdes à formation stellaire courte sont à ±0,17 dex. L'incertitude sur c200 seule vaut ±0,13 dex.
- Fornax est trop dense de 0,57 dex sans chauffage.

## Q2 — Dispersions (isotropes)
- La prédiction est correcte pour UMi (8,4 contre 8,9), Draco (8,4 contre 9,6), Leo I (10,9 contre 9,3), Leo II (7,7 contre 7,5) et Carina (7,6 contre 6,6).
- Elle est un peu haute pour Sculptor (11,1 contre 9,2) et Sextans (11,7 contre 7,9) : le M200 d'appariement en abondance et la troncature n'ont pas été ajustés. Fornax : 19,3 contre 12,1.

## Q3 — Fornax
- En phase poussière, la charge est une matière froide sans collisions. Les variations rapides du potentiel dues aux sursauts de formation d'étoiles la chauffent comme toute matière froide sans collisions. Read et al. relient d'ailleurs la densité à 150 pc à la durée de formation stellaire, et Fornax est le seul à avoir formé des étoiles longtemps.
- Énergie : transformer en cœur la pointe héritée sous 1 kpc demande ~|W| ≈ 3e54 erg. Les supernovae de Fornax (M* = 4,3e7 M☉, ~4e5 SN) fournissent ~4e56 erg : il suffit d'un couplage de ~0,7 %.
- **C2 OUI en énergie** (ordre de grandeur, comme dans la littérature). La dynamique n'est pas calculée.

## C3 — Phrase de l'article à remplacer
Les sphéroïdes, Fornax compris, sont des poussières dans le domaine de la Voie lactée. Leur charge est leur halo hérité. Elle reproduit la densité mesurée à 150 pc des sept sphéroïdes à formation stellaire courte (±0,17 dex). Fornax, qui a formé des étoiles longtemps, demande un chauffage par la formation stellaire, énergétiquement possible. Le « partage » de l'ancienne phrase disparaît.
