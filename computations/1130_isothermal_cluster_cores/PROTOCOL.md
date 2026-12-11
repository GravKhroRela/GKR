# Dossier 1130 — Centre isotherme des amas (piste de l'auteur, 11 déc.)

Écrit le 11 déc. 2026, avant tout calcul. E = Claude (E/), V = vérificateur indépendant (V/, ne lit jamais E/). Seul juge : les observations.

## Hypothèse de l'auteur
Le centre des amas est un domaine polarisé formé tôt, qui a survécu à l'accrétion (bistabilité, 1125). La charge y est tiède et isotherme. Elle forme un cœur, comme au centre des galaxies, et non une cuspide. La même idée doit régler, à terme, les barres (1119), les cœurs des naines (1079) et la force verticale (1116).

## Partie A — Test des données (amas)
- **Modèle de Jeans isotherme** (charge en gravité ordinaire, agitation σ_c uniforme dans la région thermalisée r < r1, distribution de Maxwell) dans le potentiel total = charge + BCG (Hernquist, M_* ∈ {0,7 ; 1,5 ; 3}e12, R_e ∈ {20 ; 40} kpc).
- Au-delà de r1, charge figée NFW (Dutton & Macciò, z = 0,25, h = 0,7, fraction 1 − 0,156), M200 ∈ {0,4 ; 1 ; 2}e15.
- **Raccord en r1 :** densité et masse continues (deux conditions qui fixent ρ0 et r1 pour un σ_c donné).
- **Deux règles pour σ_c :**
  - (a) σ_c libre, balayé de 200 à 500 km/s ; on rapporte le meilleur et la plage qui passe ;
  - (b) sans paramètre, σ_c = dispersion des étoiles de la BCG, moyennée en luminosité dans R_e (Jeans isotrope dans le potentiel BCG + NFW). C'est le test de l'idée « la charge prend la température des baryons du centre ».
- Grandeurs : pente totale γ_tot (ajustement log–log sur 0,003–0,03 r200) ; ajustements de la densité de la charge sur 3–100 kpc, r_s fixé, gNFW → β et cNFW → r_core.
- **Observations (Newman+13a,b) :** γ_tot = 1,16 ± 0,05 +0,05/−0,07 ; β = 0,50 ± 0,10 +0,14/−0,13 ; log r_core = 1,14 ± 0,13 +0,14/−0,22.
- **Critères (fixés) :**
  - C2 β : ≤ 0,17 d'écart → OUI ; ≤ 0,34 → PARTIEL ; au-delà → NON ;
  - C3 log r_core : ≤ 0,22 → OUI ; ≤ 0,44 → PARTIEL ; au-delà → NON ;
  - C4 γ_tot : ≤ 0,09 → OUI ; ≤ 0,18 → PARTIEL ; au-delà → NON.
  
  Verdict A(a) : le plus défavorable, au meilleur σ_c, avec la plage de σ_c qui passe. Verdict A(b) : moyenne sur la grille. C5 (plausibilité) : r1 ≤ 200 kpc et ρ0 fini.

## Partie B — Cohérence avec la théorie (analytique)
- B1. Degré de dégénérescence D = n λ_T³ = ρ h³ / [(2π)^{3/2} m⁴ σ³] au centre des amas (ρ ~ 1e7–1e8 M☉/kpc³, σ = 300–450 km/s) et au centre des galaxies (Voie lactée à la corotation, naines). Masse m au-dessus de laquelle D < 2,612 (pas de condensation). Comparaison à la fenêtre de l'article (2e-20 ≲ mc² ≲ 1,8 eV).
- B2. Collisions : temps de collision dans un domaine polarisé (λ = 1) et en phase figée (λ = 0) ; nombre de collisions sur un temps de Hubble au centre des amas. Le régime (fluide, faiblement collisionnel, sans collisions) est-il compatible avec un cœur isotherme stable sur 10 Gyr ?
- B3. Ce qui, dans l'action, pourrait fixer σ_c sur les baryons (thermostat). Inventaire des voies déjà fermées (1116, 1117, 1122, 1123) et de ce qui resterait ouvert.
- Verdict B : la charge tiède est-elle compatible avec la v26 telle quelle (OUI / NON), et sinon quel verrou précis bloque.

## Verdict global
A(b) (sans paramètre) est le test décisif côté données ; B dit ce que la construction doit changer.

## Ajout (11 déc., avant tout résultat, à la demande de l'auteur : « le halo central est polarisé »)
- C6 : dans un domaine polarisé, la loi d'aire impose q = G M_c(<r)/r² < a0. Pour chaque solution (a, meilleure ; b), on rapporte le maximum de q/a0 sur r < r1. La lecture « polarisé » n'est permise que si q < a0 partout dans la région isotherme.
- Ordre de grandeur : pour un cœur uniforme de rayon r, q < a0 impose ρ0 < 3a0/(4πG r), soit ≈ 1,3e7 M☉/kpc³ à 15 kpc.
