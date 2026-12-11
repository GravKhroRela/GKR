# Bilan 1139 — Le sillage auto-gravitant ne sauve pas le cœur des amas

11 déc. 2026. Semi-analytique (orbites de satellites, frottement de Chandrasekhar × F), sans N-corps. E : E/ANALYTIQUE.md, e1139.py. V : V/RAPPORT_V.md et son propre code. V n'a pas lu E.

## Verdict : NON (E = V sur le fond)
- **Q1, facteur F** (renforcement du frottement par la gravité propre du sillage) : 1,0 à 1,5, valeur la plus probable ~1,2 (V, de mémoire, à vérifier). F = 2 est la borne haute plausible.
- **C1 (calibration)** : désaccord sur la valeur absolue.
  - E : son modèle dépose 0,55 à F = 1, contre 0,15–0,30 dans le 1137 → NON, seuls les rapports sont utilisés.
  - V : 0,17 ± 0,08 → OUI.
  - L'écart vient du logarithme coulombien, dégénéré avec F (V).
- **C2 : NON / PARTIEL au mieux.** À F = 2, la pente de la charge est estimée à 0,84 (E) ou 0,70–0,79 (V), contre 0,50 ± 0,10. À F ≈ 1,2, elle reste vers 0,85.
- **C3** : aucun F plausible n'atteint β = 0,5. Le dépôt sous 20 kpc sature (0,58 chez V, 0,72 chez E) : une partie des étoiles est perdue à l'entrée et une autre arrachée entre 20 et 80 kpc. Il faudrait ~1,1e12 M☉ déposés au centre, plus que toute la masse accrétée (1,05e12).
- **Variantes (V)** :
  - orbites plus excentriques : dépôt un peu plus fort (0,24 à F = 1) ;
  - entrée étalée dans le temps : dépôt divisé par deux ;
  - sans la charge de la loi : dépôt 2 à 4 fois plus faible.

## Lecture
- Le frottement dynamique pendant l'assemblage de la galaxie centrale aplatit la charge figée (0,97 → ~0,85), mais le budget de masse accrétée ne permet pas d'atteindre 0,5, même avec un frottement doublé.
- Le cœur des amas reste un échec de la construction actuelle. Les voies explorées (1127–1139) sont toutes fermées ou insuffisantes.
- Ce qui reste demande une décision de l'auteur : un cœur polarisé sans plafond pour la charge, ou un thermostat physique.
