# 1098 — E : analyse

Code : cellule de calcul (sortie e1098_margins.csv, 57 lignes : 8 sphéroïdes + Grand Nuage à 3 rayons, × péricentre/distance actuelle, × V_c = 150/200/250 km/s).
Hypothèses prudentes (elles augmentent le coût) : q = champ interne total (baryons compris) + champ de l'hôte, alignés ; densité du satellite = densité dynamique de Wolf dans r_1/2. Grand Nuage : V_c = 92 km/s, montée linéaire jusqu'à 4 kpc, puis plate ; distance 50 kpc (ordres de grandeur, van der Marel & Kallivayalil 2014).

Q1 — Halo isotherme de l'hôte : la densité de charge vaut 12,55 ρ̄_c à 1000–1660 kpc (V_c = 150–250 km/s). À l'apocentre le plus lointain (Leo I, 401 kpc), elle vaut 78–215 ρ̄_c. L'épuisement (450–540 kpc) et la paroi (500–750 kpc) sont au-delà de toutes les orbites. OUI.

Q2 — Marge M = ρσ*²/(𝒰1(q)+B_q+D), au minimum sur les trois V_c et les deux rayons :
Fornax 49 ; Sextans 67 ; Sculptor 78 ; Leo I 82 ; Ursa Minor 93 ; Draco 125 ; Carina 135 ; Leo II 181.
Grand Nuage : 13,5 à 2 kpc ; 4,5 à 5 kpc ; 3,3 à 8,7 kpc (pire cas V_c = 250 km/s ; q atteint 0,84 a0 à 5 kpc).
Ce qui domine : le coût de la charge (q = 0,2–0,5 a0 pour les sphéroïdes), pas la pénalité (D/ρσ*² ~ 1e-5).

Q3 — M > 1 ⇔ Δ < −B_q ⇔ A < 0 : l'état non polarisable est instable (bascule spontanée, pas besoin de paroi). L'état polarisable ne pourrait revenir que si A > 2B_q, soit Δ > B_q : impossible ici. Aucune fenêtre d'hystérésis pour un satellite. D.

Q4 — Pas polarisé seulement là où q → a0 (𝒰1 diverge) : cœurs d'amas (65 kpc à 1e14, 455 kpc à 1e15 M⊙) et groupes > 2,5e13 M⊙. Une galaxie qui y entre perd ses collisions avec sa polarisation. (Le bord du Grand Nuage s'en approche avec V_c = 250 km/s mais reste à 0,84 a0 au plus.)

Q5 — λ est un champ du point : charge du satellite et charge de l'hôte au même endroit lisent le même λ = 1. Le contact g = 4πGκλ³m² agit donc entre elles : le décapage par collisions est actif tout le long de l'orbite. Tension : la sélection force Draco, Ursa Minor, Sextans et Leo II à être polarisables, alors que les observations les décrivent mieux non polarisables (question ouverte de l'article, inchangée).

Verdict E : sphéroïdes OUI (marge ≥ 49) ; Grand Nuage polarisé mais marge 3–14 (< 10) → PARTIEL au sens strict du protocole, à cause du seul Grand Nuage hors de 2 kpc.
