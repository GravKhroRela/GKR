# 1124 — E : analyse

## A. Quel champ entre dans le coût d'un membre (Q2)
- Le coût de polarisation est U_u(|X|), X = P_vac + Σ_k λ_k P_c,k, avec P_c,k = −Dφ_c,k le champ de la charge *étiquetée* au domaine k. Le soutien d'un domaine ne lit que sa propre charge (v26, P).
- Hôte figé : λ_h = 0, donc la charge de l'amas n'entre pas dans X. Dans le domaine du membre (λ_s = 1), on a X = P_vac + P_c,s. Comme le domaine est borné, n_vac ≡ 0. Pour le membre seul, en symétrie sphérique, P_vac = 0 ; ailleurs, sa partie solénoïdale ne fait que baisser le coût (1047).
- **Coût = 𝒰1(q_s)/4πG, où q_s est le champ de la charge propre du membre.** Le champ de la charge de l'amas n'y entre pas. Au cœur de l'amas, « là où le champ de la charge atteint a0 » concerne l'amas lui-même, pas un membre.
- **Gain = σ*²ρ_W, avec ρ_W = ρ_s + ρ_amas (P1).** La densité de la charge de l'amas qui traverse le membre *augmente* le gain.
- Comparaison avec 1106 (hôte polarisé) : là, prendre les rotors coûtait à l'hôte un gradient doublé et ne rapportait que la différence des coûts. Ici, l'hôte n'a aucun rotor actif : il n'y a ni compétition ni gradient doublé. Le membre se comporte comme une galaxie isolée, tronquée à son rayon de Jacobi, avec un gain légèrement augmenté.
- Conclusion D : un membre est polarisable dès que u = 0 est instable dans son domaine [0, r_J]. Le seuil V_min est celui de Hardy, relevé par la troncature et un peu abaissé par ρ_amas.

## B. Loi d'un membre polarisé dans le champ de l'amas (Q3)
- Équilibre de la charge du membre dans le référentiel en chute libre du membre. Avec m_i = m_g, le champ uniforme de l'amas g_ext (baryons + charge figée) disparaît pour les étoiles comme pour la charge.
- Les forces qui restent sur la charge sont :
  - la gravité propre q_s ;
  - les baryons du membre g_b ;
  - la marée de l'amas T·r ;
  - le soutien −𝒰1'(q_s) q̂_s, qui ne dépend que de q_s : grandeur relative, insensible au référentiel.
- Équilibre : 𝒰1'(q_s) q̂_s = q_s + g_b + T·r, d'où **𝒱'(q_s) q̂_s = g_b + T·r** (car 𝒰1' = p + 𝒱').
- Le champ du vide n'apporte rien : n_vac ≡ 0. Une polarisation P_vac solénoïdale à flux nul vérifie ∫P_vac dV = 0, donc ∫P_vac·g_ext dV = 0.
- **Pas d'effet de champ extérieur.** Il ne reste que la marée, en (r/R)·q_amas/g_b.
- Contraste : si le soutien lisait le champ de toute la charge (soutien commun), on aurait 𝒱'(q_tot) = g_b + g_b,amas, et la charge du membre ne serait pas entraînée (1100). La v26 a exclu cette lecture.

## C. Galaxie centrale (Q4)
- La galaxie centrale est au centre du puits : la charge de l'amas n'y est pas uniforme. Le champ q_amas(r) est radial, de même centre.
- L'équilibre de sa charge donne **𝒱'(q_s) = g_b(r) + q_amas(r)**. La charge figée de l'amas agit comme une source supplémentaire de la loi, et elle s'ajoute aussi directement au champ total : g = g_b + q_amas + q_s.
- Au centre (g_b ≫ q_amas), la loi est celle de la galaxie isolée. Au-delà du rayon r_× où q_amas = g_b, l'amas domine.
- Sens de variation : plus le groupe est massif, plus q_amas est fort à r donné, donc plus r_× est petit, à galaxie centrale donnée. Comme M_* de la galaxie centrale croît lentement avec M_halo, on attend r_× décroissant avec la masse. À chiffrer.

## D. Sélection de l'amas lui-même (Q1)
- Coût par unité de masse : V_c,c²/(2n), avec n = dln M_c/dln r.
- Pour un NFW de 1e14–1e15 M☉ : V_c ~ 700–1500 km/s, donc un rapport coût/gain de ~4 à 18 : non polarisable.
- La pénalité est négligeable au centre et décide en périphérie.

## E. Conséquence immédiate
La phrase [I] de l'article, « une galaxie qui entre dans un amas massif y redevient newtonienne avec sa propre charge », est **fausse dans la v26.2** pour un membre au-dessus de V_min. Elle est vraie seulement sous V_min : sa charge y devient une poussière, qui garde sa masse héritée sans soutien.
