# Dossier 1124 — Rapport du vérificateur V (aveugle, E/ non lu)

Scripts et sorties dans `V/` : `common.py` (constantes, U1, NFW Dutton–Macciò), `q1.py` → `q1_out.txt`, `q1_sens.py` → `q1_sens_out.txt`, `q2.py` → `q2_out.txt`, `q345.py` → `q345_out.txt`, `conv.py` → `conv_out.txt`.

Conventions : G = 4,30091e-6, a0 = 3493 (km/s)²/kpc, σ* = 248 km/s, K_u = 6,1e12 M☉(km/s)²/kpc (V_∞ = 16,48 km/s, vérifié), h = 0,7, ρ_crit = 136,0 M☉/kpc³, ρ̄_c = 0,26 ρ_crit = 35,4 M☉/kpc³. La charge est la fraction cosmique du NFW total : f_c = Ω_c/Ω_m = 0,26/0,31 = 0,839 (sensibilité à Ω_m donnée plus bas). c200(M) : Dutton & Macciò 2014, NFW, z = 0, log c = 0,905 − 0,101 log(M h/1e12). Pour passer de M500 à M200, je cherche le M200 dont le NFW (c_DM14) contient M500 dans R500 (500 ρ_crit). Cela donne 5e12 → 6,58e12, 1,2e13 → 1,60e13 et 2,5e13 → 3,37e13.

## Q1 — Halo NFW hérité
Δ(r) = 𝒰1(q)/4πG − ρ_c σ*² + pen, avec q = f_c G M(<r)/r² et ρ_c = f_c ρ_NFW.

| M500 (M☉) | Δ<0 à la coexistence (12,6) | naissance (25,1) | retour (6,3) | article |
|---|---|---|---|---|
| 5e12 | 0 → 518 kpc = **1,99 R500** | 1,53 R500 | 2,65 R500 | 1,9 R500 |
| 1,2e13 | **4,8 → 75 kpc = 0,014–0,215 R500** | 0,215 | 0,216 | 0,24 R500 |
| 2,5e13 | **nulle part** (seuil M500 = 2,2e13) | idem | idem | nulle part au-delà de ~2,5e13 |

- À 5e12, le bord est fixé par la pénalité (ρ = 12,6 ρ̄_c). À 1,2e13, il est fixé par le coût de la charge et ne dépend presque pas de la pénalité. Dans ce cas q(0) = 1,08 a0 : le centre (r < 4,8 kpc) est forcé non polarisable, et la zone polarisable est un anneau. L'article ne signale pas ce trou central.
- Si l'on lit ces masses comme des M200, on obtient 2,38 R500, 0,40 R500 et un seuil à 3,0e13. Les chiffres de l'article correspondent donc à des **M500**.
- Rayon où q = a0 : **71 kpc pour M200 = 1e14, 475 kpc pour 1e15** (article : 65 et 455, soit +9 % et +4 %). En lisant ces masses comme des M500, on trouve 96 et 622 kpc. **L'article utilise donc M200 ici.** La question Q1 du protocole mélange les deux conventions : elle écrit « M » sans préciser.
- Sensibilité à f_c (`q1_sens_out.txt`). Avec Ω_m = 0,30 ; 0,31 ; 0,315 ; 0,32, on obtient respectivement :
  - à 1,2e13 : 0,188 / 0,215 / 0,230 / 0,244 R500 ;
  - seuil : 2,0 / 2,2 / 2,35 / 2,5e13 ;
  - rayon où q = a0 : 77/498 → 65/453 kpc.
  
  Ω_m ≈ 0,32 (f_c ≈ 0,81) reproduit 0,24 R500, 2,5e13, 65 et 455 kpc, mais donne alors 2,06 R500 à 5e12. Le cas à 1,2e13 dépend de f_c à ±13 %.
- **C3 : OUI.** Tous les écarts restent dans ±20 % : +5 %, −10 %, seuil −11 %, +9 %, +4 %.

## Q2 — Sélection d'un membre dans un hôte figé (λ_h = 0)

**Quel champ entre dans le coût ?** Le texte (§ Champ d'état) dit que « le soutien et la cohésion d'un domaine ne lisent que sa propre charge, pondérée par λ_k ». L'annexe « Charge d'un satellite polarisable » ajoute que « le soutien est propre à chaque domaine ». L'argument du potentiel est donc X = P_vac + Σ_k λ_k P_c,k. Avec λ_h = 0, le terme de l'hôte disparaît : X = P_vac + λ_s P_c,s. Dans un domaine borné, n_vac ≡ 0 et P_vac est transverse, donc il ne contribue pas au coût longitudinal. Le coût est 𝒰_λ(λ_s q_s), qui ne contient que **le champ propre q_s du membre**. Le gain, lui, est −σ*²ρ_W Λ avec Λ = λ_s et ρ_W **totale**, soit ρ_s + ρ_cl(R).

**Incohérence de l'article.** L'éq. (L2) écrit X = P_vac + λ(u) P_c, avec un seul λ et un seul P_c tiré de |Ψ|² total. La décomposition par domaine n'existe que dans la prose [P]. Il faut réécrire (L2) avec Σ_k λ_k P_c,k et définir la charge d'un domaine (« la charge qu'il retient », bord au rayon de Jacobi).

**Remarque sur le protocole.** E2 utilise Δ_s. Or, d'après l'annexe Sélection, l'état u = 0 est instable si A = Δ + q²/8πG < 0 : c'est le coefficient linéaire de E(λ). J'ai calculé les deux. L'écart sur V_min est ≤ 0,2 %, car q_s²/8πG ≪ ρσ*² : la remarque est formelle.

**Méthode.** Avec w = r u, on obtient E2 = 4π∫[(K_u/2)w'² + (π²/4)D w²] dr, avec u(r_J) = 0. La discrétisation est en ln r, sur 4000 points (convergence vérifiée de 2000 à 8000 : 41,033 km/s). Le signe est donné par l'inertie de Sylvester (pivots LDLᵀ). Profil du membre : ρ_s = V²/4πG(r² + r_c²) et M_s = (V²/G)(r − r_c atan(r/r_c)). Rayon de Jacobi : r_J³ (GM/R³)(3 − γ) = G M_s(r_J), avec γ = dlnM/dlnR du NFW total. Les baryons du membre sont négligés dans r_J, ce qui surestime légèrement V_min.

**Contrôles isolés** (ρ_cl = 0) :
- Bord dur à R, sans pénalité. Le seuil vaut 35,43 / 28,14 / 24,17 / 22,10 / 20,68 km/s pour R/r_c = 10 / 30 / 100 / 300 / 1000. Le facteur de l'article [1 + 4π²/(ln(R/r_c) + 1,4)²]^½ · V_∞ donne 32,46 / 27,14 / 23,85 / 22,00 / 20,66. **Le facteur sous-estime donc le seuil de 9 % à R/r_c = 10, de 4 % à 30 et de ≤ 1,3 % au-delà de 100.** Pour les membres (r_J/r_c ≈ 3–30), l'écart monte jusqu'à −15 %.
- Sans troncature, avec la pénalité comme bord mou :

  | r_c | coexistence | naissance | retour |
  |---|---|---|---|
  | 1 kpc | 22,3 km/s | 22,9 km/s | 21,8 km/s |
  | 3 kpc | 24,5 km/s | 25,4 km/s | 23,7 km/s |

  Le facteur de l'article, avec R = rayon où ρ = pen, donne 23,1 et 25,4 km/s : bon à 3–4 %. Le seuil reste au-dessus de V_∞ = 16,5, comme l'exige l'inégalité de Hardy.

**V_min des membres** (pénalité de coexistence ; en km/s ; r_J au seuil) :

| M200 | R/R200 | r_c | ρ_cl(R) M☉/kpc³ | √(2K_u/ρ_clσ*²) | V_min (Δ, ρ_W total) | r_J | V_min (A) | V_min sans ρ_cl |
|---|---|---|---|---|---|---|---|---|
| 1e14 | 0,2 | 1 | 2,5e5 | 28 kpc | 37,9 | 7,3 | 37,9 | 38,7 |
| 1e14 | 0,2 | 3 | | | 53,9 | 8,8 | 54,0 | 55,5 |
| 1e14 | 0,5 | 1 | 3,2e4 | 79 | 32,2 | 14,2 | 32,2 | 32,4 |
| 1e14 | 0,5 | 3 | | | 41,7 | 16,8 | 41,7 | 42,3 |
| 1e14 | 1,0 | 1 | 5,4e3 | 200 | 28,6 | 26,2 | 28,7 | 28,8 |
| 1e14 | 1,0 | 3 | | | 35,0 | 30,5 | 35,0 | 35,2 |
| 1e15 | 0,2 | 1 | 2,3e5 | 29 | 36,9 | 7,8 | 37,0 | 37,7 |
| 1e15 | 0,2 | 3 | | | 51,8 | 9,4 | 51,8 | 53,4 |
| 1e15 | 0,5 | 1 | 3,3e4 | 78 | 31,8 | 14,7 | 31,8 | 32,2 |
| 1e15 | 0,5 | 3 | | | 41,0 | 17,5 | 41,1 | 41,7 |
| 1e15 | 1,0 | 1 | 5,9e3 | 190 | 28,6 | 26,6 | 28,6 | 28,7 |
| 1e15 | 1,0 | 3 | | | 34,8 | 30,9 | 34,9 | 35,1 |

Ce que montre le tableau :
- **V_min ≈ 29–54 km/s.** Il ne dépend presque pas de M200 (≤ 4 % entre 1e14 et 1e15). Il est fixé par r_J/r_c : la troncature relève le seuil de 1,2 à 2,3 fois par rapport à la naine isolée (22–25 km/s).
- Le gain apporté par la charge de l'amas (ρ_W total) ne change V_min que de ≤ 3 %, car r_J ≪ √(2K_u/ρ_clσ*²).
- Lecture alternative, rejetée par le texte : le coût lu sur le champ total |q_s + q_ext|. Hors du cœur, V_min ne monte que de 3 à 8 % (par exemple 1e15, 0,5 R200 : 38,3 et 55,8 km/s). Mais là où f_c g_cl ≥ a0 (r < 475 kpc pour 1e15, ce qui inclut 0,2 R200), aucun membre ne pourrait se polariser. La lecture ne compte donc que dans le cœur des amas massifs.
- Les membres de V ≳ 30–55 km/s sont polarisables dans un amas figé : toutes les galaxies géantes et une partie des naines. V_min est le seuil d'instabilité de u = 0, c'est-à-dire de naissance. Un membre déjà polarisé avant sa chute est retenu en dessous de ce seuil (hystérésis, état polarisé métastable). V_min est donc une borne haute pour la rétention.

**C1 : OUI, conditionnel.** Avec la règle [P] du soutien par domaine et le bord au rayon de Jacobi, deux règles déjà présentes dans l'article, l'action fixe l'état sans règle nouvelle : polarisable si V > V_min. En revanche, l'équation écrite (L2) ne contient pas cette règle et doit être corrigée. Point resté ouvert : la charge de l'amas qui traverse un membre polarisé compte dans le gain mais pas dans le coût, et elle sent la marche σ*² à la paroi du membre.

## Q3 — Effet d'un champ extérieur uniforme sur un membre polarisé

**Démonstration.** Passons dans le repère en chute libre du membre, d'accélération g_ext (baryons de l'amas plus charge figée, qui n'agissent que par la gravitation, car λ_h = 0).
1. Étoiles, gaz et charge du membre ont m_i = m_g. La force d'inertie −m g_ext annule donc exactement le poids extérieur uniforme de chaque composante.
2. Le soutien est une force par unité de masse, 𝒰1'(q_s) opposée à q_s. q_s = 4πG P_c,s ne dépend que de la densité propre (Δφ_c,s = ρ_s), donc pas de g_ext.
3. Dans le domaine borné, n_vac = −D·P_v ≡ 0 et P_v·n = 0 à la paroi (P_v = 0 dehors). On a alors ∫P_v·g_T dV = −c²∫Ξ D·P_v dV = 0 : P_v ne se couple pas au gradient g_T, même quand celui-ci contient g_ext. Il ne minimise que U_u(|P_v + λ_s P_c,s|), qui ne dépend pas de g_ext.
4. La sélection ne lit pas les vitesses. Le seul terme extérieur, ρ_cl dans ρ_W, modifie l'état (≤ 3 % sur V_min), pas la loi.

Les équations internes sont donc celles du membre isolé : **pas d'effet de champ extérieur**. Cette conclusion repose sur n_vac ≡ 0 : une partie longitudinale de P_v lirait g_T total et donnerait l'EFE de MOND.

**Résidu de marée** (membre à 0,5 R200 = 1031 kpc d'un amas de 1e15 ; γ = 1,02 ; Ω² = 2,11 (km/s/kpc)²) :
- À R_e = 3 kpc, la marée vaut +6,2 (km/s)²/kpc en radial et −6,3 en transverse. C'est 1,8e-3 a0 et 2,9e-3 g_ext (g_ext = 0,62 a0, dont 0,52 a0 pour la charge).
- Par rapport au champ interne, cela fait 2,3 / 1,0 / 0,6 % pour σ = 20 / 30 / 40 km/s, et 1,4 % (M_b = 1e8) à 0,35 % (1e9) du champ de la loi à R_e.
- C'est une marée newtonienne ordinaire : elle n'entre pas dans la non-linéarité de la loi.

**C2 : OUI.** Le champ uniforme s'annule exactement, et le résidu de marée est ≤ 1–2 % à R_e.

## Q4 — Galaxie centrale d'un hôte figé
1. **Dans l'action.** La centrale n'a pas de rayon de Jacobi. Par le théorème de Gauss, en symétrie sphérique, le champ de « sa » charge (la charge de l'hôte intérieure à son domaine) est égal à q_cl(r) dans tout le domaine. Sa sélection est donc celle de Q1 :
   - q_cl(0) = 0,98 / 1,22 / 1,56 / 2,51 a0 pour M200 = 1e13 / 3e13 / 1e14 / 1e15 ;
   - q ≥ a0 jusqu'à 0 / 17,5 / 71 / 475 kpc.
   
   Au-delà de M200 ≈ 3e13 (M500 ≈ 2,2e13), la centrale est non polarisable : newtonienne avec la charge de l'amas, comme dans ΛCDM. Pour un groupe polarisé (≤ 1e13), la centrale et le groupe forment un seul domaine, et la loi est **sourcée par les seuls baryons** (galaxie et gaz) ; la charge porte le champ fantôme.
2. **Si l'on traitait la centrale comme un domaine propre dans un hôte figé.** Le champ de la charge de l'amas n'y est pas uniforme : il est radial et vaut q_cl(0) au centre. Il ne s'élimine pas par la chute libre et entrerait dans la loi comme une source newtonienne extérieure, au même titre que les baryons.
3. **Rayon r_x où le champ de la charge de l'amas égale le champ baryonique de la centrale.** Hypothèses : SMHM de Moster+2013, Hernquist avec a = R_e/1,815, R_e de Shen+2003 (types précoces).

| M200 | M* | R_e | r_x |
|---|---|---|---|
| 1e13 | 9,7e10 | 4,1 kpc | **9,8 kpc (2,4 R_e)** |
| 3e13 | 1,5e11 | 5,2 kpc | 10,2 kpc (1,9 R_e) |
| 1e14 | 2,4e11 | 6,8 kpc | 10,6 kpc (1,55 R_e) |
| 1e15 | 5,9e11 | 11,3 kpc | **11,1 kpc (1,0 R_e)** |

   Variantes : avec M* ∝ M^0,3, r_x = 10,0 → 9,2 kpc ; avec R_e fixé à 5 kpc, r_x = 9,3 → 14,7 kpc. Si l'on ajoute le gaz de l'hôte, r_x diminue de 10 % environ.

**C4 : CONDITIONNEL.** En kpc, r_x est plat, de 9 à 15 kpc selon les hypothèses : sa pente n'est pas décroissante de façon robuste. En unités de R_e, il décroît nettement (2,4 → 1,0). Le résultat qui compte est la bascule de phase à ~2–3e13 : au-dessus, la centrale est newtonienne de toute façon.

## Q5 — UDG de Coma (M200 = 1–2e15)
- **Champ extérieur.** Le champ de la charge de Coma vaut 1,3–1,8 a0 à 300 kpc, 0,74–1,09 a0 à 700 kpc et 0,35–0,56 a0 à 1,5 Mpc. Avec le soutien par domaine, ce champ ne compte pas (Q3).
- **Seuil de polarisation.** V_min (r_c = 1–3 kpc) vaut 39–59 km/s à 300 kpc, 34–48 à 700 kpc et 30–39 à 1,5 Mpc. Avec V ≈ √2 σ, cela correspond à σ_min ≈ 21–42 km/s.
- **État.** Avec σ = 20–40 km/s, soit V ≈ 28–57 km/s, **les UDG chevauchent le seuil**. Les plus chaudes et les plus extérieures sont polarisables ; les plus froides, surtout dans le cœur, sont non polarisables.
- **UDG polarisées.** Elles suivent la loi isolée avec leurs seuls baryons : σ⁴ = G M_b a0/4 donne σ = 25 / 33 / 44 km/s pour M_b = 1e8 / 3e8 / 1e9, c'est-à-dire la plage observée. Elles n'ont pas d'EFE. Sans charge, avec leurs seuls baryons, une galaxie de M_b = 1e8–1e9 n'aurait que σ ≈ 7–22 km/s.
- **UDG non polarisées.** Elles sont newtoniennes avec leur charge héritée, tronquée à r_J ≈ 6–24 kpc (sous-halo de type ΛCDM). Elles peuvent aussi avoir σ ≈ 20–40 km/s si elles ont gardé leur charge.
- **Prédiction testable.** σ ne dépend pas de l'accélération extérieure. Seul l'état peut varier avec la distance au centre, à travers r_J et donc V_min.
- **Données publiées** (de mémoire, sans accès au web, à vérifier) : Freundlich et al. 2022 trouvent que les UDG de Coma sont au-dessus de la RAR, que MOND isolé est compatible et que MOND avec EFE est défavorisé.

**C5 : OUI (qualitatif).** Aucun des deux états n'a d'EFE.

## Verdict
C1 OUI (à condition d'écrire Σ_k λ_k P_c,k dans (L2)), C2 OUI, C3 OUI, C4 CONDITIONNEL, C5 OUI. **Verdict du protocole : PARTIEL**, à cause de C4.

**La phrase [I] est à remplacer.** Le calcul ne confirme pas « une galaxie qui entre dans un amas massif y redevient newtonienne avec sa propre charge ». Proposition :
> Dans un amas figé, un membre garde son propre état. Il est polarisable, et suit alors la loi avec ses seuls baryons, sans effet du champ extérieur uniforme, si sa vitesse de charge dépasse V_min ≈ 30–55 km/s (r_c = 1–3 kpc, R = 0,2–1 R200, presque indépendant de M200). Sinon, sa charge est une poussière newtonienne tronquée à son rayon de Jacobi. La galaxie centrale d'un groupe de plus de ~2–3e13 M☉ est non polarisable.

## Erreurs et incohérences relevées
1. **Article, éq. (L2) :** X = P_v + λ P_c, avec un seul λ et un seul P_c, contredit la règle en prose du soutien par domaine. Il faut écrire Σ_k λ_k P_c,k et définir la charge d'un domaine.
2. **Article, Q1 :** à M500 = 1,2e13, le centre (< 4,8 kpc) est forcé non polarisable (q(0) = 1,08 a0). Le seuil « 2,5e13 » donne 2,2e13 avec Ω_m = 0,31 ; il demande f_c ≈ 0,81. Les rayons où q = a0 (65 et 455 kpc) sont en M200, alors que la sélection est donnée en M500 : il faut le préciser.
3. **Article, facteur de domaine fini :** il sous-estime le seuil de 4 à 9 % pour R/r_c = 30–10, et jusqu'à 15 % pour les membres tronqués (r_J/r_c ≈ 3).
4. **Protocole, E2 :** il utilise Δ_s au lieu du coefficient d'instabilité A_s = Δ_s + q_s²/8πG (annexe Sélection). L'effet est négligeable ici (≤ 0,2 %).
5. **Protocole, Q1 :** « M = 1e14, 1e15 » ne précise pas M200 ou M500. C'est M200 qui reproduit l'article.
6. **Point ouvert :** la charge de l'amas qui traverse un membre polarisé entre dans le gain (ρ_W total) et sent la marche σ*² à sa paroi, mais n'entre pas dans le coût. C'est sans effet sur V_min (≤ 3 %), mais le statut de cette charge de passage reste à définir.
