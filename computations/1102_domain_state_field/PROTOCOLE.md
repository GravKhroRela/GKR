# 1102 — Satellites non polarisés : champ d'état par domaine et taille critique par K_u

Écrit avant tout calcul, le 9 décembre 2026, en autonomie (« va y en toute autonomie »).

## Idée
- (a) Chaque domaine k porte son propre champ d'état u_k (décision de l'auteur du 11 nov.), qui vaut 0 au bord de sa charge (raccord à la nappe non polarisable). Le domaine polarisé de l'hôte ne peut donc pas imposer u = 1 à un satellite.
- (b) Le terme de gradient déjà présent dans l'action, ℒ_u = −(K_u/2)(∂u)², rend la polarisation d'un petit domaine coûteuse. Pour ce terme, l'article donne K_u « petit », régulateur de statut P, qu'aucun observable chiffré ne lit tant que les parois sont minces.
- (c) Un satellite est tronqué par les marées, ce qui fixe le bord de son domaine au rayon de Jacobi. Une naine isolée s'étend, elle, jusqu'à sa paroi.
Question : existe-t-il une valeur de K_u qui laisse les sphéroïdes satellites non polarisés, sans abîmer les galaxies qui suivent la loi ?

## Énergie utilisée (v25, sans modification sauf u_k par domaine)
F[u] = ∫ 4πr² [ K_u/2 u'² + A(r) λ(u) − B_q(r) λ(u)² ] dr, avec u(R_bord) = 0, λ = sin²(πu/2), A = 𝒰1(q) + B_q − ρσ*² + D, B_q = q²/8πG, D = 25,1 ρ̄_c σ*².
Les deux phases sont lues sur le minimum de F :
- **spontanée** : instabilité linéaire de u = 0 ;
- **globale** : F_min < 0.

## Questions
- Q1 (D). Halo de charge isotherme (ρ = V²/4πGr²), coûts négligés : montrer que le seuil d'instabilité de u = 0 ne dépend pas de l'échelle, sous la forme d'une vitesse V_th(K_u). En déduire le rôle d'un cœur et d'une troncature finie.
- Q2 (Ca). Calcul numérique de K_crit (spontané et global) pour chaque objet :
  - **8 sphéroïdes** (`dsph_847.csv`) : charge isotherme à cœur, V² = 3σ², r_c = r_h, bord au rayon de Jacobi au péricentre dans un hôte isotherme à 200 km/s ;
  - **13 naines isolées** (`isolated_855.csv`) : même profil, bord à la paroi (ρ = 12,55 ρ̄_c) ;
  - **galaxies SPARC** de qualité 1–2 : charge déduite de la loi, M_c(<r) = r(V_obs² − V_bar²)/G (Υ_d = 0,5, Υ_b = 0,7), prolongée en isotherme à V_f au-delà du dernier point, bord à ρ = 12,55 ρ̄_c.
- Q3 (Ca). Peut-on choisir un seul K_u qui place :
  - les sphéroïdes satellites en non polarisé (Fornax et Leo I peuvent aller des deux côtés, puisqu'ils sont ambigus dans les dossiers 717–744) ;
  - les 6 isolées « non polarisées » de 855 (Antlia B, Aquarius, Cetus, Leo T, Phoenix, Tucana) en non polarisé, et les 7 autres en polarisé ;
  - les galaxies SPARC en polarisé ?
  Pour le K_u retenu, on calcule le profil u(r) des galaxies SPARC et la fraction des rayons observés où λ ≥ 0,9.
- Q4 (D). Dynamique d'un satellite non polarisé (u_s = 0) dans un hôte polarisé, avec u par domaine :
  - soutien nul et autogravité ordinaire, donc retenue comme un sous-halo ;
  - terme croisé de cohésion ∝ λ_s λ_h = 0, donc pas de collisions avec la charge de l'hôte ;
  - cas du Grand Nuage (V ~ 90 km/s).
- Q5. Largeur des couches de transition et des parois pour ce K_u (régulateur encore « mince » ?), et conséquences pour les lentilles au-delà de 300 kpc.

## Critères
- OUI : il existe un K_u qui donne les 8 sphéroïdes non polarisés (Fornax et Leo I libres), au moins 10/13 isolées dans leur classe de 855, et au moins 95 % des galaxies SPARC avec λ ≥ 0,9 sur au moins 90 % des rayons observés.
- PARTIEL : le tri fonctionne, mais les galaxies SPARC sont dégradées au-delà de 5 %, ou bien les isolées tombent sous 10/13.
- NON : aucun K_u ne sépare les sphéroïdes des galaxies SPARC.

K_u est une constante qui figure déjà dans l'action ; on la calibre (statut A). On n'ajoute aucune autre constante.
