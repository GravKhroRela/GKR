# 1099 — E : analyse

Calculs : e1099.csv (au péricentre) et e1099_orbit.csv (moyenne sur l'orbite radiale dans le potentiel isotherme de l'hôte). 8 sphéroïdes, V_c = 150 / 200 / 250 km/s. σ/m pris à m = 4e-3 eV (le cas le moins collisionnel de la fenêtre) ; σ/m croît comme m⁵.

Q0 — Le condensat de l'hôte a une vitesse du son c_s = √(4πGκρ_h) = 0,6–1,8 km/s au péricentre, contre V_p = 175–520 km/s. L'écoulement est donc très supersonique et la vitesse critique de Landau est dépassée de deux ordres de grandeur : le passage dissipe.

Q1 — Opacité du satellite à r_1/2 (m = 4e-3 eV) : τ = 5–20, et croît comme m⁵, donc le satellite est opaque. Libre parcours d'un quantum de l'hôte dans l'hôte : ℓ_h = 6–51 kpc ≫ r_1/2 à m = 4e-3 eV. Comme ℓ_h ∝ m⁻⁵, il tombe à ~0,1 kpc vers 1e-2 eV.
- Pour m ≲ 1e-2 eV, la charge de l'hôte arrive comme un faisceau, sans onde de choc devant le satellite, et elle est absorbée dans la couche externe du satellite.
- Pour m ≳ 1e-2 eV, l'hôte se comporte en fluide : il y a une onde de choc et un écoulement autour du satellite.

Q2 — Rayon de décapage par pression dynamique, r_d/r_1/2 :
- V_c = 150 : 1,2–2,9, au-dessus de r_1/2 pour les 8.
- V_c = 200 : 0,65–1,7. Draco 1,66, UMi 1,07, Leo II 1,11 restent au-dessus ; Carina 0,93, Fornax 0,95, Sculptor 0,84, Leo I 0,68, Sextans 0,65 passent en dessous.
- V_c = 250 : 0,42–1,06.
Aucun cas n'est sous r_1/2/2 pour V_c ≤ 200 ; deux le sont pour V_c = 250 (Sextans 0,42, Leo I 0,44).

Q3 — Temps de perte de M(<r_1/2) par Kelvin–Helmholtz (Ṁ = π r_1/2² ρ_h V), moyenné sur l'orbite :
- V_c = 150 : 3,8–15 Gyr.
- V_c = 200 : 1,6–6,5 Gyr.
- V_c = 250 : 0,8–3,3 Gyr.
Au péricentre seul, il vaut 0,2–1,3 Gyr. Les périodes radiales sont de 1,4 à 6,9 Gyr.

Q4 — Énergie : le flux d'énergie incident sur la section π r_1/2², moyenné sur l'orbite, vaut 6–310 fois l'énergie de liaison M V_s² par Gyr (23–103 fois pour V_c = 200).
- Pour m ≲ 1e-2 eV (régime de faisceau), ce flux est déposé dans la charge du satellite. L'action n'a pas de canal de perte d'énergie (1095), donc la charge sous r_1/2 serait chauffée et dispersée en ≪ 1 Gyr.
- Pour m ≳ 1e-2 eV (régime de fluide), l'essentiel de l'énergie reste dans l'hôte choqué, et c'est le Kelvin–Helmholtz de Q3 qui compte.

Q5 — Les dispersions observées mesurent M(<r_1/2). Ces masses existent aujourd'hui alors que les sphéroïdes ont fait plusieurs orbites (1 à 7 passages au péricentre en 10 Gyr).

Verdict E :
- Selon les critères écrits, **PARTIEL** : r_d ≈ r_1/2 (au-dessus pour la majorité à V_c = 150, pour 3/8 à V_c = 200), et un temps de Kelvin–Helmholtz entre 1 et 10 Gyr pour V_c = 150–200.
- Mais le chauffage (Q4), hors critères, est défavorable : dans le régime de faisceau (m ≲ 1e-2 eV), il viderait la charge sous r_1/2 en moins d'un Gyr.
- La tension est réelle : les collisions qui refroidissent la charge (1096) érodent aussi les halos de charge des sphéroïdes.
- Les seuls points de sortie seraient un m assez grand (régime de fluide, avec un temps de Kelvin–Helmholtz de quelques Gyr qui reste tendu), ou un rappel de la charge du satellite plus fort que la gravité observée (à examiner avec le « soutien » de la phase polarisable).
