# Dossier 1137 — Chauffage de la charge figée des cœurs d'amas par le frottement dynamique pendant l'assemblage de la galaxie centrale

Écrit le 11 déc. 2026, avant tout calcul. E = Claude (E/), V = vérificateur indépendant (V/, ne lit jamais E/). Seul juge : les observations (Newman+13a,b). Aucun critère formulé par rapport à une autre théorie.

## Contexte
- 1127 : au cœur d'un amas, la charge est figée (λ = 0) : matière froide sans collisions, gravité ordinaire, sans soutien ni contact. Pente de la charge à 5–20 kpc ≥ 1,0, contre 0,50 ± 0,10 observé (Newman+13b) ; γ_tot 1,4–1,6 contre 1,16 ± 0,05.
- 1128–1136 : aucune issue interne (domaine central, AGN, isotherme, saturation, m relevé).
- Piste restante sans toucher à l'action : la galaxie centrale (BCG) s'assemble surtout par accrétion de galaxies (fraction accrétée f_ex ≈ 0,7–0,9). Leurs corps stellaires compacts tombent au centre par frottement dynamique. L'énergie orbitale perdue va à la charge figée, qui peut s'aplatir.
- Ce qui est propre à la GKR :
  1. Le frottement dans le cœur figé est celui d'une matière ordinaire sans collisions (pas de facteur 2 de 1108, qui ne vaut qu'en phase polarisée).
  2. Les galaxies qui tombent (V_f ≳ 70 km/s) sont polarisables dans l'hôte figé (1124). Leur charge est donc le fantôme de la loi, limité par la loi d'aire : peu dense au centre et étendue. Elle est arrachée tôt par la marée et n'apporte presque pas de charge dense au centre.

## Modèle (E et V choisissent librement leur méthode numérique)
- Hôte : M200 = 1e15 M☉ (référence) et 0,4e15, z = 0,25 ; charge = (1 − f_b) NFW (c200 de Dutton–Macciò, f_b = 0,156) ; gaz négligé (1127 : sans effet sur les verdicts).
- BCG finale : M* = 1,5e12 M☉, R_e = 30 kpc (référence ; variantes 0,7e12 et 3e12). Graine in situ = (1 − f_ex) M* au départ ; la partie accrétée arrive dans les satellites.
- Satellites : la masse stellaire totale vaut f_ex M* (f_ex = 0,7 en référence, 0,9 en variante), répartie en quelques galaxies de 1e10,5–1e11,5 M☉ (Hernquist, R_e d'une relation taille–masse d'elliptiques). Départ à 60–200 kpc sur des orbites excentriques, sur 3–6 Gyr.
- Charge des satellites selon la GKR : M_ch(<r) = r² q(r)/G, avec 𝒱'(q) = g_b (q est le champ propre de la charge ; g = g_b + q). [Correction du 11 déc., avant tout résultat : la forme « r² q/G − M_* » écrite d'abord était fausse.] Elle est tronquée par la marée au rayon de Jacobi, et la troncature est monotone.
- Variantes de contrôle :
  - (a) satellites sans charge ;
  - (b) satellites dont la charge est figée en pointe (NFW tronqué, cas d'un satellite non polarisable).
- Le matériel arraché (étoiles et charge) reste dans le système, de façon cohérente avec la méthode choisie.
- Contrôle numérique obligatoire : sans satellite, la pente de la charge doit rester stable à ±0,05 sur la durée simulée.

## Mesures (comme 1127/1130)
- β : pente interne d'un ajustement gNFW de la densité de charge sur 3–100 kpc (r_s fixé à celui du NFW) ; aussi la pente locale moyenne sur 5–20 kpc.
- log r_core (ajustement cored NFW).
- γ_tot : pente de la densité totale (charge + étoiles de la BCG finale) sur 0,003–0,03 R200.

## Critères (fixés)
- C1 (charge) : |β − 0,50| ≤ 0,17 → OUI ; ≤ 0,34 → PARTIEL ; sinon NON (cas de référence GKR, charge des satellites selon la loi).
- C2 (total) : |γ_tot − 1,16| ≤ 0,09 → OUI ; ≤ 0,18 → PARTIEL ; sinon NON.
- C3 (cohérence) : la masse accrétée ne dépasse pas f_ex M* de la BCG observée, et les satellites arrivent au centre dans le temps simulé (fraction déposée sous 20 kpc indiquée) ; contrôle numérique respecté.
- C4 (signature GKR) : écart de β entre la charge des satellites selon la loi et les variantes (a) et (b). Indiquer si la loi aide (charge arrachée tôt) ou non.
