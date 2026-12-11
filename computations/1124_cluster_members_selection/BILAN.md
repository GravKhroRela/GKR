# BILAN 1124 — Sélection v26 dans les amas et état des galaxies membres

11 déc. 2026. Le protocole a été écrit avant calcul. E (E/ANALYTIQUE.md, E/e1124.py, E/out_e1124.txt) et V (V/RAPPORT_V.md, scripts q1–q345) ont travaillé indépendamment ; V n'a pas lu E.

**Verdict : PARTIEL** (C1, C2, C3 et C5 favorables ; C4 conditionnel). La phrase [I] de l'article, « une galaxie qui entre dans un amas massif y redevient newtonienne avec sa propre charge », **n'est pas confirmée par la v26.2** et doit être remplacée.

## Q1 — Sélection des groupes et des amas (C3 : OUI ; E = V)
| | E | V | Article |
|---|---|---|---|
| zone polarisable, M500 = 5e12 | ≤ 1,98 R500 | ≤ 1,99 R500 | 1,9 R500 |
| zone polarisable, M500 = 1,2e13 | 0,015–0,21 R500 | 4,8 kpc–0,215 R500 | 0,24 R500 |
| zone polarisable, M500 = 2,5e13 | nulle part | nulle part (seuil 2,2e13) | nulle part |
| champ de la charge = a0, M200 = 1e14 | 72 kpc | 71 kpc | 65 kpc |
| champ de la charge = a0, M200 = 1e15 | 479 kpc | 475 kpc | 455 kpc |

- Les chiffres de sélection sont donnés en M500 et ceux du rayon a0 en M200. Les chiffres de l'article sont reproduits avec Ω_m ≈ 0,32 (V).
- À 1,2e13, le centre est forcé non polarisable (q(0) ≈ 1,08 a0) : on a un petit trou central, absent du texte.

## Q2 — Sélection d'un membre dans un hôte figé (C1 : OUI ; E = V)
- **Coût.** Seul le champ propre q_s du membre compte, car le soutien d'un domaine ne lit que sa charge et λ_h = 0 retire l'hôte de X. **Gain** : ρ_W totale (charge du membre + charge de l'amas qui le traverse).
- Il n'y a ni compétition ni gradient doublé, contrairement au satellite d'un hôte polarisé (1106). Le membre se comporte comme une galaxie isolée tronquée à son rayon de Jacobi.
- **Seuil de polarisation V_min (km/s),** pour un membre à charge isotherme de cœur r_c, tronqué à r_J :

| M200 | r_c | 0,2 R200 | 0,5 R200 | 1 R200 |
|---|---|---|---|---|
| 1e14 | 1 kpc | 37,9 (V 37,9) | 32,1 (32,2) | 28,6 (28,6) |
| 1e14 | 3 kpc | 53,9 (53,9) | 41,7 (41,7) | 35,0 (35,0) |
| 1e15 | 1 kpc | 36,9 (36,9) | 31,8 (31,8) | 28,6 (28,6) |
| 1e15 | 3 kpc | 51,8 (51,8) | 41,0 (41,0) | 34,8 (34,8) |

  À 0,1 R200, V_min vaut 41–66 km/s (E). V_min ne dépend presque pas de M200 : il est fixé par r_J/r_c. La charge de l'amas ne l'abaisse que de 3 % au plus.
- V_min est un seuil de naissance. Pour un membre déjà polarisé, c'est une borne haute, à cause de l'hystérésis.
- Si le coût lisait le champ total (lecture rejetée par le texte de la v26), aucun membre ne pourrait se polariser là où la charge de l'amas dépasse a0 (r < 475 kpc pour 1e15) : on retrouverait la phrase [I].

## Q3 — Champ extérieur (C2 : OUI ; E = V)
- Dans le référentiel en chute libre du membre, le champ uniforme de l'amas (baryons + charge figée) s'annule pour trois raisons :
  - m_i = m_g ;
  - le soutien ne lit que q_s ;
  - n_vac ≡ 0, de sorte que ∫P_vac·g_ext dV = 0.
- La charge obéit à 𝒱'(q_s)q̂_s = g_b + T·r : **pas d'effet de champ extérieur**. Il ne reste que la marée, newtonienne :
  - 0,7 à 1,8 % du champ interne à R_e, pour une UDG à 0,3–0,5 R200 de 1e15 ;
  - 8 à 18 % du seul champ baryonique.
- Cette conclusion repose sur n_vac ≡ 0 dans un domaine borné (V).

## Q4 — Galaxie centrale (C4 : conditionnel)
- **E.** La charge propre de la centrale est distincte de celle de l'amas, et la loi de sa charge a pour source g_b + q_amas(r). La charge de l'amas domine au-delà de r_× :
  - 17 kpc (1,8 R_e) à 1e13 ;
  - 14 kpc (0,8 R_e) à 1e14 ;
  - 8 kpc (0,2 R_e) à 1e15.
  
  r_× **décroît** avec la masse.
- **V.** Par le théorème de Gauss, la charge concentrique de l'amas est indiscernable de la charge propre de la centrale. Sa sélection est alors celle de l'amas : non polarisable au-dessus de M200 ≈ 3e13. Avec ses hypothèses, r_× vaut 9,8–11,1 kpc, plat en kpc et décroissant en R_e (2,4 → 1,0).
- **Point non tranché par l'action :** l'étiquetage de la charge au centre d'un amas (quelle charge « appartient » au domaine de la centrale). C'est le postulat d'étiquetage déjà signalé en 1106. Le sens « décroissant avec la masse » est obtenu dans les deux lectures en unités de R_e, et en kpc dans celle de E seulement.

## Q5 — Exposition aux observations (C5 : OUI qualitativement)
- **UDG de Coma.** La loi isolée donne V_f = 35–62 km/s pour M_b = 1e8–1e9 M☉ (σ⁴ = GM_b a0/4 : 25–44 km/s). Avec le seuil de 30–60 km/s, les UDG sont à cheval :
  - les plus massives et les plus externes sont polarisées et suivent la loi isolée, sans effet de champ extérieur ;
  - les autres portent une charge-poussière tronquée à r_J, comme un sous-halo.
  
  **Dans les deux états, le champ extérieur de l'amas n'agit pas.**
- Ce que disent les données : Freundlich et al. 2022 (A&A 658, A26) trouvent les 11 UDG de Coma sur la RAR, en accord avec la loi isolée, et nettement dégradées si l'on ajoute l'effet du champ extérieur de l'amas. Nagesh et al. 2024 montrent que les marées ne compensent pas cet effet. La prédiction v26 va dans le sens des données. Le test quantitatif, galaxie par galaxie avec le seuil, reste à faire (1126).

## Corrections à porter dans l'article
1. Remplacer la phrase [I] (section « Galaxies, groupes et amas ») par le résultat de 1124.
2. Équation (L2) : X ≡ P_vac + Σ_k λ_k P_c,k (somme par domaine, cohérente avec « le soutien d'un domaine ne lit que sa propre charge ») (V).
3. Retirer la phrase de comparaison « le problème des cœurs d'amas de MOND n'apparaît pas » (consigne de l'auteur du 11 déc.).
4. Facteur de domaine fini : il sous-estime le seuil de 4 à 15 % pour les petits domaines (V). Rester qualitatif.

## Réserves
- Charge de l'amas qui traverse un membre polarisé : elle compte dans le gain et sent la marche σ*² à la paroi, mais pas dans le coût. Son statut reste à définir (sans effet sur V_min).
- Les parois libres sont instables (1114) : c'est une réserve commune à tous les domaines.
- Le devenir d'une charge-poussière privée de soutien (effondrement, ouvert depuis 1107) conditionne la cinématique des membres sous V_min.
- Profils de charge des membres idéalisés (isotherme à cœur).

## Suite
1125 (X-COP et groupes X), 1126 (membres : UDG de Coma galaxie par galaxie avec le seuil, Virgo, DF2/DF4).
