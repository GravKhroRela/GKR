# 1198 — PROTOCOLE : un péage de la charge à la paroi peut-il diluer l'excès ?

Écrit le 17 décembre 2026, avant tout calcul. Idée de l'auteur : « la polarisation touche la charge et pas les baryons, qui sont insensibles à la polarisation ». Avec la chute libre stricte de la charge, 1195 a démontré que le seul terme propre à la charge permis est une constante δμ par unité de masse de charge, différente d'une phase à l'autre (un saut à la paroi). La v26 en a un : la chaleur latente, δμ = −σ*² (gain, σ* = 248 km/s, statut A). Question : un δμ > 0 (péage, la charge paie pour être dans la phase polarisée) peut-il diluer la charge en excès (h > p) des galaxies et des elliptiques, ce qui remplirait les conditions 1 et 2 ? Seul juge : les observations. Statuts : [D], [C], [Ca], [P], [I], [O].

## Cadre
Réduction de l'annexe I (brouillon v26.2.5), unités a0, énergie en a0²/4πG : ε = −½(b + X)² + u₁(X) − u₁(h), X = max(h, p) en phase ouverte, X = h en phase fermée ; p = p⋆(b), v′(p) = b. Gain des rotors à l'ouverture : G_ouv = b(p − h) − [v(p) − v(h)] pour h < p, 0 sinon (1197, Q1 [D]). Énergie de phase par unité de volume (convention : ouverture si négative) :
Δ = −G_ouv a0²/4πG + ρ_c δμ − ε_v + Π,
avec δμ la constante par unité de masse de charge (péage si > 0), ε_v un éventuel gain par unité de volume (porte nouvelle, cas le plus favorable), Π la pénalité d'expansion. Seuils v26 transposés (horloge relâchée dans un domaine) : Π s'exprime par les densités de naissance, coexistence et retour 25,1 / 12,6 / 6,3 ρ̄_c, au sens Π_x = ρ_x σ*² ; ρ̄_c = 0,26 ρ_crit, ρ_crit = 136 M☉/kpc³.

## Questions
- **Q1 (D) — Le moteur de phase.** Classer les moteurs admissibles avec la chute libre stricte et des baryons insensibles à la polarisation : (a) constante par masse de charge (δμ < 0, chaleur latente) ; (b) gain des rotors G_ouv ; (c) gain par unité de volume ε_v ; (d) tout autre terme. Pour chacun : le fond cosmique reste-t-il non polarisé ? les régions en excès (h ≥ p) peuvent-elles être ouvertes alors que δμ > 0 ? Donner, dans le cas le plus favorable (c), le plus grand péage compatible avec un fond non polarisé et une région en excès ouverte, δμ_max(ρ_c).
- **Q2 (Ca) — Ce que vaut ce péage.** Pour des halos M200 = 1e10–1e13 (charge NFW × 0,843, Dutton & Macciò, étoiles Moster ; gaz chaud selon 1197 au-delà de M500 = 3e12) et pour les elliptiques X de M500 = 2–5e12 : dans les régions où h > p, ρ_c, δμ_max, et la dilution qu'il donnerait (charge agitée : facteur exp(−δμ/σ²), σ = V_c/√2 ; condensat avec contact g = 4πGκm², κ = 0,1 kpc² : Δn = δμ/g). Comparer à la dilution demandée (facteur h/p pour revenir à la loi).
- **Q3 (D) — Entrée et paroi.** Avec δμ > 0 : énergie de la charge qui entre (refroidissement ou réflexion), comparée au chauffage par la marche de la v26 (1071) ; sens de la force δμ ∇λ dans la couche de paroi ; signe de la contribution du péage à la pression de bord (1114).
- **Q4 (D, Ca) — Où va la charge chassée.** Avec le moteur (b), dans une galaxie dont le cœur est en excès (fermé) et l'enveloppe en déficit (ouverte) : saut de densité à la paroi intérieure à l'équilibre (charge agitée), et effet sur l'excès central.

## Critères (fixés maintenant)
- **C1** : OUI s'il existe un moteur admissible qui garde le fond non polarisé, ouvre les régions en excès, et permet un péage qui ramène h/p ≤ 1,05 dans les régions en excès des galaxies de 1e10–1e12 et des elliptiques de 2–5e12. NON sinon, en disant pourquoi.
- **C2** : dire si l'entrée refroidit (Q3) et si le péage aide la paroi à tenir.
- **C3** : dire si la charge chassée aggrave l'excès central (Q4).
- Si C1 est OUI : tests SPARC, elliptiques, groupes, X-COP avec la règle obtenue. Si C1 est NON, pas de test observationnel.

## V
Agent indépendant, code propre ; ne lit jamais E/.

## Amendement A (17 décembre, avant le calcul de Q2)
En préparant Q2, E remarque qu'avec la chute libre stricte la charge est sans collisions ; l'équilibre « exp(−δμ/σ²) » suppose une charge thermalisée de part et d'autre de la paroi. On ajoute donc :
- **Q2bis (D, Ca)** : pour une charge sans collisions, montrer quelles orbites un péage constant peut affecter (celles qui atteignent la paroi), et borner la masse qu'il peut retirer d'une région r < R : fraction de la charge à r < R dont l'énergie permet d'atteindre la paroi R_w (borne E ≥ Φ(R_w), distribution d'Eddington isotrope d'une NFW), pour R_w = R500, R200 et 2,4 R200, dans des halos de M200 = 1e11, 1e12 et 3,2e12 (elliptique). Comparer à la fraction à retirer, 1 − p/h, à 0,1 R500 et à R500.
- **Q1bis (D)** : examiner aussi un moteur qui dépend du champ total g = b + h (permis par la chute libre stricte, puisque l'énergie peut dépendre de ρ_b + ρ_c) : peut-il ouvrir les régions en excès avec un péage sensible tout en gardant le fond fermé ?
Les critères ne changent pas ; C1 tient compte de Q2bis.
