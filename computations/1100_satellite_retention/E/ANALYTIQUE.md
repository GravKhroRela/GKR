# 1100 — E : analyse

## Q1 (D) — Force sur la charge d'un satellite dans un hôte polarisable
Domaine borné : X = P_c, et p = 4πG P_c = −∇φ_c (champ propre de la charge, qui se superpose : p = p_h + p_s). La force par unité de masse sur la charge vaut a = g_b + p − [S]_L, où [S]_L est la partie longitudinale du soutien (∇Λ, avec Δ_hΛ = −D·S) et S = 𝒰1'(|p|) p̂ (sans cohésion).
On linéarise autour de p_h, avec 𝒰1'(p_h) − p_h = 𝒱'(p_h) = g_b,h :
- le long de p_h : δS = 𝒰1''(p_h) p_s∥, soit un coefficient net A∥ = 𝒰1'' − 1 = 𝒱''(p_h) ;
- perpendiculairement : δS = (𝒰1'(p_h)/p_h) p_s⊥, soit A⊥ = 𝒰1'/p − 1 = g_b,h/p_h.
- la cohésion ajoute κk² aux deux coefficients.

L'équilibre de la charge du satellite est l'équation de Poisson anisotrope ∇·(A∇φ_s) = 4πGρ_b,s. C'est la réponse « champ extérieur » de type MOND, ici pour la seule charge.

Un excès de charge héritée δp au-delà de l'équilibre subit a = −(A + κk²)·δp, dirigé vers l'extérieur. Il est donc expulsé (et non retenu) en un temps de l'ordre de √(r/(A δp)), c'est-à-dire un temps dynamique, ~10–100 Myr. La charge d'un satellite ne retient que la quantité d'équilibre, fixée par ses baryons et amplifiée par 1/A : de 1/√(A⊥A∥) dans le plan à 1/A⊥ le long du champ de l'hôte.

V (1099) avait vu juste sur le fond, la rétention par les seuls baryons, mais il manquait l'amplification : la charge d'équilibre n'est pas nulle, c'est le phantom « avec champ extérieur ».

## Q2–Q4 (Ca) — σ prédit pour les 8 sphéroïdes, estimation EFE 1D
Méthode :
- p_s = 𝒱'⁻¹(|g_b,h + g_b,s|) − p_h, en prenant les cas aligné, perpendiculaire et leur moyenne ;
- étoiles en Plummer (a = r_h), M* = 10^logMs · Υ/2 ;
- g_b,h = G M_b,MW / d_GC² ;
- cohésion : réponse réduite par le facteur A/(A + κ/r_1/2²).
Balayage global : Υ = 1–3, M_b,MW = 5–7e10 M⊙, κ = 0, 0,01, 0,03, 0,1 kpc², et les trois orientations.

Résultats :
- **Meilleur jeu global : 5/8** (Υ = 3, κ = 0, moyenne ; ou Υ = 2,5, perpendiculaire). Passent : Carina, Leo I, Leo II, Sculptor, Fornax. Échouent : Draco (−0,37 dex), Ursa Minor (−0,40), Sextans (−0,48).
- **κ calibré (0,1 kpc²)** : 1/8. À l'échelle d'un sphéroïde (r_1/2 ~ 0,3 kpc), κ/r² ~ 1 domine A, et la cohésion efface presque toute la charge du satellite. Il faut κ ≲ 0,01 kpc² à cette échelle.
- **Isolé (sans hôte)**, au mieux : 5/8, avec les mêmes trois échecs (−0,22 à −0,26 dex).
- m n'intervient nulle part (D) : ni la loi, ni le soutien, ni la cohésion ne contiennent m.
- Le cas non polarisable (newtonien avec halo hérité) passe par construction, puisque c'est la masse de Wolf.

## Q5 — Réglages qui pourraient changer la conclusion
- **κ dépendant de l'échelle ou de la densité** (faible pour les naines). C'est cohérent avec 1087 (κ croît avec M_b) et nécessaire ici. Ce réglage est permis, et il ramène de 1/8 à 5/8.
- **Draco, Ursa Minor, Sextans** demandent 2,5 à 3 fois plus de masse que le meilleur cas polarisable, même sans hôte. C'est le « noyau dur » connu depuis les dossiers 226–228, et MOND bute au même endroit. Aucun paramètre global admis (Υ ≤ 3, a0 fixé, m sans effet) ne le comble.
- **Seule sortie :** que ces trois-là soient non polarisables, avec leur halo hérité. La règle de sélection l'interdit (1098), et l'expulsion de Q1 l'empêcherait de toute façon en phase polarisable.

## Verdict E
**PARTIEL (5/8 au mieux, avec κ ≲ 0,01 kpc² à l'échelle des naines).** Rétention : la charge d'équilibre est retenue, l'excès hérité est expulsé.
