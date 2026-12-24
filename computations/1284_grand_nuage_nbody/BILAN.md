# 1284 — BILAN : Grand Nuage, contact entre modes et simulation à N corps

24 décembre 2026. E : E/e1284_tau_arrachement.py, E/e1284_lmc.c, E/e1284_resultats.txt. V : V/V_1283_1284.md, V/v1284_lmc2.c (binaire indépendant).

## Contact entre modes [D, Ca, C]
- La cohésion ne lit que ρ_s, par P_c : elle n'agit pas entre charge soutenue et charge non soutenue [D].
- Un contact par le vide entre modes donnerait une profondeur optique de 1e15 depuis 50 kpc (section de cohésion) et de 1e10 à 1e16 en contact induit (f = 0,4 à 5, F0s = 0 à 100).
- La pression dynamique arracherait alors tout au-delà de 5,2 kpc (Hernquist a = 20, 6e9 M☉ retenues) à 11,9 kpc (a = 10, 4,1e10 M☉).
- Le réflexe observé exclut donc tout couplage du vide à la charge non soutenue.

## N corps (halo de Hernquist vivant, a = 20 kpc, baryons 3e9, champ de la loi pour 8e10 M☉, frottement de Chandrasekhar sur ρ_s)
- Sans frottement : apocentre de 185 kpc il y a 1,4 Gyr. M liée aujourd'hui : 0,95e11 pour M0 = 1,5e11, et 1,76e11 pour 2,5e11.
- lnΛ = 2 ou 3 : orbite rétrograde encore à 310–600 kpc il y a 2,3 à 4 Gyr (première chute). M liée : 1,00 à 1,04e11 pour 1,5e11, et 1,92e11 pour 2,5e11.
- Convergence : 0,974 / 1,00 / 1,015e11 pour N = 1 500 / 3 000 / 6 000. Le binaire indépendant de V donne 1,006e11.
- Une masse initiale d'environ 1,7e11 suffit pour garder les 1,1e11 requises.

## Défauts relevés par V (à corriger avant toute conclusion forte)
- Pas d'apocentre dans l'orbite rétrograde avec frottement : la première chute vient du choix de T.
- Orbite finale à 52–64 kpc au lieu de 50.
- Conditions initiales hors équilibre : troncature, vitesses gaussiennes, ni potentiel des baryons ni marée.
- Adoucissements incohérents.
- Frottement appliqué uniformément sous 30 kpc.
- Masse liée sans rayon de Jacobi, donc probablement surestimée.
- Robustesse : la masse liée varie de ±5 % (graines, région du frottement).
