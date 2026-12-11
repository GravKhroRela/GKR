# Dossier 1131 — Rapport du vérificateur V

11 déc. 2026. V n'a pas lu E/. Sources lues : PROTOCOLE.md ; article_v26_2/gkr_v26_2.tex (action (L2), §2.3 rotors et 𝒰1, §4.3 sélection, « Une seule polarisation par milieu », annexes rotors, sélection, charge/contact) ; BILAN 1106, 1124, 1126, 1128, 1130 ; code V de 1124 (conventions reprises) ; données 1126/data (Freundlich+22) et SPARC rotmod.

Scripts (python3 -I, numpy/scipy, dans V/) :
- `common.py` : constantes (a0 = 3493 (km/s)²/kpc, σ* = 248, K_u = 6,1e12, κ = 0,1 kpc², h = 0,7, Ω_c = 0,26, Ω_m = 0,31, charge = (Ω_c/Ω_m)·NFW, Dutton & Macciò z = 0), 𝒰1, 𝒰1', loi exacte, sélection v26.2 et S ;
- `q1.py` → `q1_out.txt` (rotors, 𝒰1'(a0), partage par minimisation, contre-polarisation) ;
- `q2.py` → `q2_out.txt` (ρ_sat, r_p, groupes 1124, seuil, domaine avec K_u) ;
- `q3.py` → `q3_out.txt` (SPARC, UDG de Coma) ;
- `q4.py` → `q4_out.txt` (collisions, dégénérescence, chute, capture, régime fluide).

Contrôles : les chiffres v26.2 de 1124 sont retrouvés à l'identique (zone polarisable ≤ 1,99 R500 à 5e12 ; 4,77 kpc–0,215 R500 à 1,2e13 ; nulle part à 2,5e13 ; seuil 2,22e13 ; r(q = a0) = 71 et 475 kpc pour M200 = 1e14 et 1e15). 𝒰1(a0) = 13a0²/6 exact, et 𝒰1'(ψ_ph(g)) = g à 1e-6 près.

## Verdicts

| Critère | Verdict V | Raison principale |
|---|---|---|
| **C1** (S dans l'action sans règle) | **NON** | Les rotors donnent la barrière, pas un plafond ; un partage soutenue/libre minimisé en énergie donne « tout libre » ; 𝒰1'(a0) = ∞ ; il faut une règle ou un champ nouveau. |
| **C2** (non-régression) | **OUI** sur les quatre points fixés | SPARC 0 % (modèle) ; seuil groupes/amas déplacé de 0 % ; UDG 11/11 hors du domaine ; X-COP inchangé (Gauss). |
| **C3** (r_p > 10 kpc pour M200 ≥ 4e14) | **OUI** | r_p = 28,5 / 35,5 / 41,8 kpc pour 4e14 / 1e15 / 2e15. |
| **C4** (signe de Q4(i)) | **CREUSE** (m ≳ 1,5e-3 eV, dont toute la fenêtre thermodynamique de l'article) ; sans effet pour m ≲ 1e-3 eV | La charge libre se condense, n'est pas soutenue et tombe en ~15–60 Myr dans une boule de rayon π√κ ≈ 1 kpc. |

**Verdict global : NON ADMISSIBLE en l'état (C1 = NON), mais pas REJETÉE (C2 rempli).** Même si l'on acceptait S comme règle posée, la proposition ne serait pas PROMETTEUSE : C4 aggrave la pente. Hors de la liste C2, Q4(i) donne en outre une régression observationnelle forte au centre des amas (voir Q4), qui exclut S avec le contact actif dans la fenêtre de m.

---

## Q1 — Forme (C1 : NON)

1. **Les rotors saturent, et c'est ce qui crée la barrière.** La polarisation d'une couche est d(y) = D_2L(y) = −G_2L'(y), qui tend vers 1/6 (soit p = a0) seulement quand y → ∞. Valeurs : p/a0 = 0,974 / 0,99972 / 0,9999972 pour y = 1 / 10 / 100, c'est-à-dire g/a0 = 11 / 119 / 1199. « Toutes les couches alignées » correspond donc à un champ infini.
   - 𝒰1 est la transformée de Legendre de 𝓕 : 𝒰1 = +∞ au-delà de a0 dit que les rotors ne peuvent pas fournir plus de a0.
   - Dans la forme primale (énergie en fonction du champ), un champ au-delà de la saturation est permis : il est newtonien (y²/2). Mais la GKR identifie la polarisation de la charge à celle des rotors (X = P_vac + Σλ_k P_c,k, la « forme commune », seule à redonner la loi d'après l'annexe). Un excès de la charge sur a0 n'est donc pas une polarisation des rotors : il faut l'extraire de X, ce qui revient à redéfinir X.
   - Le modèle des rotors ne donne pas S. Il donne la barrière.
2. **Le soutien d'une partie saturée est infini.** 𝒰1'(p) ≈ 2a0/s quand s = √(1 − p/a0) → 0 : 𝒰1'/a0 = 18,8 / 62 / 631 pour p/a0 = 0,99 / 0,999 / 0,99999. Le « soutien 𝒰1'(p_s) » du protocole, pris en p_s = a0, est donc infini : une partie soutenue au plafond n'est jamais en équilibre.
   - La seule version finie est p_s = ψ_ph(g) < a0 : le générateur −g p + 𝒰1(p) de l'article est minimal en p_s/a0 = 0,72 / 0,906 / 0,991 pour g/a0 = 2 / 5 / 20. Le coût est alors 𝒰1(ψ_ph(g)) < 13a0²/6, et non le plafond du protocole.
3. **Partage par minimisation d'énergie : NON.**
   - À charge fixée, l'énergie gravitationnelle (−g·q) ne dépend pas de l'étiquette soutenue/libre. Seul reste le coût 𝒰1(p_s), minimal en p_s = 0 (q1_out : p_s/a0 ≈ 1e-9 pour q/a0 = 1 ; 1,5 ; 3).
   - Si le partage était une variable de l'Étage II, le minimum serait donc « tout libre » partout, et pas seulement au-delà de a0. Il n'y aurait plus de soutien, donc plus de loi, et le coût serait nul, si bien que toute région au-dessus du seuil de naissance deviendrait polarisable.
   - Pour retrouver S, il faut une règle de soutien maximal (complémentarité : p_s = min(q, a0) ou min(q, ψ_ph(g))). Ce n'est pas une conséquence de l'action.
4. **Écritures internes essayées, toutes refusées :**
   - (a) **Contre-polarisation du vide** P_vac = −(1 − a0/q)P_c, qui plafonnerait |X| à a0. On a alors n_vac = a0/(2πG r) − ρ_c, négatif pour r < 290 kpc à 1e15, ce que μ_vac (n_vac ≥ 0) interdit. La masse de vide enclose vaudrait −(q − a0)r²/G, soit −2,4e12 M☉ à 50 kpc pour une charge de 4,5e12 : les masses changeraient.
   - (b) **Coût plat** 𝒰_S(|X|) = 𝒰1(min(|X|, a0)). C'est bien une fonction de |X| dans l'action, et a0 y est déjà. Mais ce n'est pas S : le soutien est nul pour toute la charge au-delà de a0 et infini juste en dessous ; la fonction n'est pas convexe et ne vient pas des rotors. Au mieux, c'est une variante PARTIELLE, distincte de S.
   - (c) **Deux populations** (soutenue et libre) au même point. Ψ est un seul champ, et l'équation (gp) n'a qu'un potentiel Λ_ρ̄ par point. Il faudrait un champ ou un état interne nouveau.
5. **Principe d'équivalence.** Il reste intact si le soutien est une force par unité de masse, la même pour toute la charge en un point : m_i = m_g, la partie libre ne sentant que la gravitation. Mais dans cette lecture, la « partie libre » n'est qu'un soutien moyen réduit, pas une population distincte. La version à deux populations demande le champ nouveau du point 4c.

## Q2 — Sélection, amas et groupes

- ρ_sat = 13a0²/(24πGσ*²) = **7,95e6 M☉/kpc³** (7,95e-3 M☉/pc³). La pénalité de coexistence (12,6 ρ̄_c σ*²) n'ajoute que 5,6e-5 relatif.
- La naissance spontanée depuis l'état figé (Δ_S < −B_q, avec B_q = a0²/8πG) demande 1,23 ρ_sat = 9,79e6.
- Pour q ≥ a0, le domaine central est la région où ρ_c > ρ_sat. Une cuspide NFW donne donc toujours un domaine central.

| M200 | c | q(0)/a0 | r(q = a0) [kpc] | **r_p** (coex.) | r_p (naiss. spont.) | r_p avec K_u (λ = ½) | r_p/R500 | charge dans r_p | capacité soutenue a0 r_p²/G |
|---|---|---|---|---|---|---|---|---|---|
| 1e13 | 6,60 | 0,98 | — | zone v26 [0, 199 kpc] inchangée | — | — | 0,67 | — | — |
| 3e13 | 5,91 | 1,22 | 17,5 | **15,3** | 12,9 | 13,9 | 0,036 | 1,9e11 | 1,9e11 |
| 1e14 | 5,23 | 1,56 | 70,9 | **20,5** | 17,2 | 19,0 | 0,032 | 4,6e11 | 3,4e11 |
| 4e14 | 4,55 | 2,07 | 236 | **28,5** | 23,8 | 27,2 | 0,029 | 1,23e12 | 6,6e11 |
| 1e15 | 4,15 | 2,51 | 475 | **35,5** | 29,5 | 34,2 | 0,026 | 2,34e12 | 1,02e12 |
| 2e15 | 3,87 | 2,90 | 785 | **41,8** | 34,6 | 40,3 | 0,025 | 3,79e12 | 1,42e12 |

- En v26.2, aucun de ces amas (M200 ≥ 3e13) n'a de zone polarisable.
- Le domaine central ne dépend presque pas de la pénalité (naissance, coexistence ou retour : écart < 0,05 kpc).
- K_u réduit r_p de 1 à 1,5 kpc (minimisation radiale de ∫[K_u u'²/2 + e(λ)]).
- Coma, c = 4 : r_p = 37,4 kpc pour 1,3e15.
- **Trou figé du groupe M500 = 1,2e13 (1124) : il disparaît.** En v26.2, la zone polarisable va de 4,77 kpc à 74,9 kpc (0,215 R500) ; sous S, elle va de 0 à 74,9 kpc, d'un seul tenant, quelle que soit la pénalité.

## Q3 — Non-régression (C2 : OUI)

**(a) SPARC** (175 galaxies, 3391 points, Υ_d = 0,5, Υ_b = 0,7)
- Modèle : le champ de la charge à l'équilibre est ψ_ph(g) < a0 strictement (au plus 0,9991 a0), donc **0 point touché**. La loi est inchangée partout.
- Données brutes : q_obs = g_obs − g_bar ≥ a0 sur 9,55 % des points (7,0 % à 1σ, 5,1 % à 2σ ; 36 galaxies). Ce n'est que du bruit :
  - ces points sont dans le régime g_bar ≳ a0, où la loi prédit déjà 0,76–0,99 a0 et où l'erreur sur g_obs vaut 0,13–1,8 a0 ;
  - pour g_bar ≥ 10 a0, la médiane de q_obs est 0,24 a0, sous la loi ;
  - avec g_bar < a0 et un écart à 2σ, il ne reste que 33 points (0,97 %).
- Réserve : S lève la borne stricte de la loi d'aire (q < a0) pour la charge totale. La loi d'aire ne vaut plus que pour la partie soutenue.

**(b) Seuil groupes/amas (1124)**
- La zone polarisable hors du centre (q < a0) est rigoureusement inchangée, puisque le coût n'y change pas.
- Le seuil reste M500 = 2,22e13 sous S comme en v26.2 (**décalage 0 %**) pour les trois pénalités.
- Zones polarisables :
  - 5e12 : [0, 1,99 R500], identique ;
  - 1,2e13 : le trou central disparaît ;
  - 2,5e13 : un domaine central nouveau de 15,7 kpc (0,035 R500).
- Changement qualitatif : tout groupe ou amas au-dessus du seuil a désormais un petit domaine central (≈ 0,025–0,036 R500).

**(c) UDG de Coma** (M200 = 1,3e15)
- r_p = 37,7 kpc (DM14) ou 37,4 kpc (c = 4).
- Distances projetées : 188–1809 kpc, soit 5,0 r_p au minimum. Distances 3D moyennes : 868–2336 kpc, soit 23 r_p au minimum.
- **11/11 hors du domaine central** dans les deux cas. La règle de 1106 ne s'applique pas : la sélection et la loi isolée de 1124/1126 sont inchangées.

**(d) X-COP**
- La quantité de charge ne change pas, et n_vac ≡ 0 dans un domaine borné. Par Gauss, M(<r) est inchangée pour r > r_p ≤ 42 kpc, bien en deçà des rayons X-COP (≳ 0,1 R500). Les masses sont **inchangées en statique**.
- Avec la dynamique de Q4(i), la capture de charge déplace au plus +0,11 à +0,14 % de M(<R500). C'est négligeable pour X-COP, mais pas à l'intérieur (voir Q4).

## Q4 — Devenir thermique de la charge libre (λ = 1, contact actif)

Conditions au centre, NFW sans BCG, σ de Jeans isotrope :
- 1e15 : ρ_c = 3,1e7 M☉/kpc³ et σ_1D = 504 km/s à 10 kpc ; 8e6 et 723 km/s à r_p.
- 4e14 : 2,5e7 et 425 km/s à 10 kpc.

Contact : a = Gκm³/ħ², σ_s = 8πa², donc σ_s/m = 1,5e5 cm²/g × (m/1e-2 eV)⁵ ; ka ≤ 4e-2 jusqu'à 30 eV, donc onde s valable.

**(i) Régime dégénéré (m ≤ 1,8 eV)**
- **Thermalisation.** t_coll à 10 kpc :

  | m [eV] | t_coll | profondeur optique à travers r_p |
  |---|---|---|
  | 1e-3 | 1,2–1,7e8 ans | 0,15–0,19 |
  | 2e-3 | 4–5e6 ans | ≈ 5 |
  | 6e-3 | 2e4 ans | ≈ 1,2–1,5e3 |
  | 1e-2 | 1,2–1,7e3 ans | ≈ 1,5–1,9e4 |

  τ = 1 vers m ≈ 1,4–1,5e-3 eV, sans amplification de Bose, qui abaisserait ce seuil. **Au-dessus, le domaine central est opaque** : toute charge qui le traverse y est thermalisée et captée.
- **Condensation.**
  - D = nλ_T³ = 3e12 (1e-2 eV), 3e4 (1 eV), 2,9–3,9e3 (1,8 eV) à 10 kpc.
  - La charge cesse d'être dégénérée seulement au-dessus de 5,6–7 eV (r_p), 10–11 eV (10 kpc) et 24–25 eV (2 kpc), en accord avec 1130 (9–33 eV).
  - À énergie fixée (gaz de Bose idéal), la fraction normale est f_n ≈ 2e-5 (1e-2 eV), 3–4e-2 (1 eV) et 8–9e-2 (1,8 eV). Les quanta normaux ont v ≈ σ/√f_n ≈ 1e5 km/s (1e-2 eV) et 2,4–2,7e3 km/s (1 eV).
  - La vitesse d'évasion de l'amas est de 3,2–4,3e3 km/s. **La fraction normale quitte l'amas pour m ≲ 0,5 eV** : c'est un vrai radiateur. Ce n'était pas le cas en 1128, où la charge évaporée revenait.
- **Chute dissipative.**
  - Le condensat est au repos, mais au-delà du plafond il n'est pas soutenu. Il tombe en un temps de chute libre : 15–60 Myr de 2 kpc à r_p.
  - Même sans évasion, la dégénérescence découple la masse (condensat froid) de l'énergie (fraction normale) : la chute a lieu.
  - Seule reste la pression de contact P = 2πGκρ² (polytrope n = 1). L'état final est une boule de rayon **π√κ ≈ 0,99 kpc**, indépendant de la masse.
  - Excès libre initial : 5,7e11 M☉ (4e14) et 1,3e12 M☉ (1e15). On aurait √(GM/R) ≈ 1,6–2,4e3 km/s à 1 kpc et Σ ≈ 1,8–4,2e5 M☉/pc², contre σ ≈ 250–350 km/s pour les BCG.
  - Ce n'est pas un état stationnaire : à mesure que la charge tombe, q dépasse a0 sur un rayon plus grand, et l'excès grandit.
- **Alimentation.** La charge des orbites dont le péricentre est sous r_p (Monte-Carlo, NFW isotrope) représente **8,3e12 (4e14) et 1,6e13 M☉ (1e15), soit 12–15 fois l'excès initial**, ordre de grandeur de 1128 (16–37 fois).
  - Une fois captée et effondrée : M(<100 kpc) augmente de 39 à 65 %, M(<300 kpc) de 4 à 6 % et M(<R500) de 0,1 %.
- **Signe (C4) : CREUSE**, fortement, pour 1,5e-3 ≲ m ≤ 1,8 eV. Cela couvre toute la fenêtre thermodynamique de l'article (6e-3–1,2e-2 eV).
  - Pour m ≲ 1e-3 eV, les collisions sont inefficaces (τ < 1, t_coll ≳ 1e8 ans). La charge libre reste une poussière comme en v26.2 : **sans effet**.
  - L'issue observationnelle (un objet sombre de 1e12–1e13 M☉ dans ~1 kpc au centre des BCG) est exclue par la cinématique des BCG et les lentilles fortes.

**(ii) Régime fluide non dégénéré** (m au-dessus de 6–25 eV selon le rayon, hors de la fenêtre ; indicatif)
- Un équilibre de Jeans isotrope est exactement un équilibre hydrostatique avec P = ρσ². Une thermalisation locale et adiabatique de la cuspide NFW la laisse donc **inchangée : pas de cœur**.
- L'entropie K = σ²ρ^(−2/3) croît vers l'extérieur (d ln K/d ln r ≈ 1,35 ; K(1 kpc)/K(r_p) ≈ 0,01). La stratification est donc stable à la convection.
- La conduction est trop lente (1130 : 35 Gyr à > 1e14 Gyr). L'entropie apportée par l'accrétion se dépose au bord et y reste.
- Bornes hautes, en supposant un mélange complet dans r_p (même masse, même pression au bord) :
  - fluide isentrope : ρ0 = 1,5e7 M☉/kpc³, pente −0,06 à −0,09 à 10 kpc ;
  - fluide isotherme : ρ0 = 1,8e7, pente −0,12 à −0,18.
  - Dans les deux cas, le cœur couvre tout r_p (r(ρ0/2) > r_p ≈ 30–35 kpc), avec un saut de densité de ×1,3–1,4 au bord.
- **Ordre de grandeur : de 0 (cas physique, entropie conservée) à ~r_p ≈ 30–40 kpc (mélange total, qu'aucun mécanisme identifié ne produit).** L'analogie avec le gaz intra-amas ne tient pas : le cœur entropique du gaz sans refroidissement vient d'un échange d'énergie avec la matière sombre pendant les fusions, alors qu'ici la charge est la composante dominante.
- De mémoire, non vérifié (pas de web) : les simulations de matière sombre « fluide » (Moore et al. 2000 ; Yoshida et al. 2000) ne donnent pas de cœur.

## Réserves
- NFW sans BCG ni contraction adiabatique : la BCG augmente ρ_c et q au centre. Elle agrandirait r_p de peu, et la chute de Q4(i) d'autant.
- La capture est estimée par une dispersion gaussienne isotrope (et non par la fonction de distribution d'Eddington), dans un amas statique.
- La fraction normale est celle d'un gaz de Bose idéal homogène à énergie fixée, sans dynamique d'évaporation.
- Parois libres instables (1114) : r_p est un rayon de sélection locale.
- Q4(ii) est indicatif, comme le demande le protocole.
