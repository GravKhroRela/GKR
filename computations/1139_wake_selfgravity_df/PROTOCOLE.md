# Dossier 1139 — Le sillage auto-gravitant peut-il rendre le frottement assez fort pour le cœur des amas ? (suite du 1137)

Écrit le 11 déc. 2026, avant tout calcul. Analytique et semi-analytique d'abord, sans simulation N-corps. E = Claude, V = vérificateur indépendant (ne lit jamais E/).

## Contexte
- 1137 (V, retenu) : le frottement dynamique pendant l'assemblage de la galaxie centrale fait passer la pente de la charge figée de 0,97 à 0,865 ± 0,02, contre 0,50 ± 0,10 observé (Newman+13).
- Seuls 15 à 30 % des étoiles accrétées (f_ex M*) se déposent sous 20 kpc ; les galaxies sont arrachées par la marée avant de descendre.
- La méthode restreinte (monopôle) omet la gravité propre du sillage, d'où un frottement peut-être sous-estimé (facteur F ≲ 2).

## Questions
- **Q1 (A).** Ordre de grandeur, d'après la littérature et l'analyse : par quel facteur F la gravité propre du sillage multiplie-t-elle le frottement d'un satellite dans un hôte de type NFW ? Fourchette F ∈ [1, 2] retenue par défaut.
- **Q2 (semi-analytique).** Orbites de satellites dans le potentiel statique de l'hôte (charge NFW de 1e15 M☉ + graine), avec :
  - le frottement de Chandrasekhar × F ;
  - la troncature de Jacobi monotone ;
  - la charge des satellites selon la loi (M_ch = r² q/G).

  Mêmes conditions de départ que le 1137 : 13 satellites, f_ex = 0,7, M* = 1,5e12, départ entre 80 et 200 kpc, vitesse tangentielle de 0,5 V_c, 6 Gyr, plusieurs tirages. Mesurer la fraction f_dep des étoiles accrétées déposées sous 20 kpc pour F = 1 ; 1,5 ; 2 ; 3.
- **Q3.** Calibration : vérifier que F = 1 redonne 15–30 % (ordre de grandeur du 1137). Puis traduire f_dep(F) en pente de la charge par l'échelle observée en 1137 (Δβ ≈ 0,10 pour f_dep ≈ 0,15–0,30), en supposant Δβ ∝ masse déposée. Comparer à l'arrêt automatique du frottement, M_charge(<r_core) ≈ masse déposée.

## Critères (fixés)
- C1 : F = 1 reproduit f_dep à un facteur 2 près (sinon le modèle semi-analytique n'est pas fiable).
- C2 : avec F ≤ 2, la pente estimée atteint-elle 0,50 ± 0,17 ? OUI / PARTIEL (≤ 0,67 + 0,17) / NON.
- C3 : quel F faudrait-il pour atteindre β = 0,5 ? Est-il physiquement plausible (≤ 2) ?
