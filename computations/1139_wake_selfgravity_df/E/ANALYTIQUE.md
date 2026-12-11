# 1139 — E : analyse

## Q1 — Facteur F (A)
- Dans un traitement restreint, le frottement vient de la réponse des particules au seul satellite. La gravité propre du sillage et la réponse globale de l'hôte peuvent l'amplifier (couplage collectif), ou au contraire le réduire, dans un cœur, par l'arrêt du frottement.
- La littérature des comparaisons « traitement restreint contre système autocohérent » donne des facteurs d'ordre unité, au plus ~2. On prend F ∈ [1, 2], avec 3 comme borne d'exploration.

## Q2 — Orbites semi-analytiques (e1139.py, out_e1139.txt), 20 tirages par F
| F | f_dep moyen | 16–84 % | satellites arrivés au centre (sur 13) |
|---|---|---|---|
| 1 | 0,55 | 0,52–0,61 | 4,6 |
| 1,5 | 0,65 | 0,63–0,67 | 8,3 |
| 2 | 0,69 | 0,67–0,71 | 10,2 |
| 3 | 0,72 | 0,72–0,72 | 13 |

- Plafond : f_dep ≤ 0,72. La troncature de Jacobi au départ ôte ~28 % des étoiles, qui ne descendent jamais. Même si tout arrive, il reste moins de 3/4 de la masse accrétée.
- Arrêt automatique (charge enfermée = masse déposée) : r_core ≈ 8 / 12 / 15 / 20 kpc pour f_dep = 0,15 / 0,3 / 0,5 / 0,8.

## Q3 — Calibration et traduction en pente
- **C1 NON.** À F = 1, le modèle semi-analytique dépose 0,55, contre 0,15–0,30 dans la simulation du 1137 (V). C'est un facteur 1,8 à 3,7, avec quatre fois plus de satellites arrivés. Le modèle de Chandrasekhar surestime la descente en valeur absolue, sans doute par le logarithme coulombien et l'absence de l'arrêt du frottement dans un cœur. On n'utilise donc que ses rapports.
- **F = 2 par rapport à F = 1 :** f_dep × 1,25. Appliqué au 1137 : f_dep ≈ 0,19–0,37, Δβ ≈ 0,125, d'où **β ≈ 0,84**.
- **Borne supérieure** (tout arrive, f_dep = 0,72) : avec Δβ proportionnel à la masse déposée (0,33 à 0,67 par unité de f_dep d'après le 1137), Δβ ≤ 0,24–0,48, soit **β ≥ 0,49–0,73**. On n'atteint 0,5 qu'au bord le plus optimiste de la calibration, en supposant que toutes les étoiles accrétées arrivent au centre.
- L'argument de l'arrêt automatique (r_core 12–20 kpc) surestime : dans la simulation, f_dep = 0,15–0,30 ne fait pas un cœur de 8–12 kpc mais β = 0,87.

## Verdicts E
- C1 : NON (le modèle n'est fiable qu'en relatif).
- C2 : NON (β ≈ 0,84 pour F = 2).
- C3 : il faudrait que pratiquement toutes les étoiles accrétées arrivent au centre, et même alors β ≥ 0,49–0,73. Cela demande F ≫ 2, ce qui n'est pas plausible. Le sillage auto-gravitant ne sauve pas le 1137.
