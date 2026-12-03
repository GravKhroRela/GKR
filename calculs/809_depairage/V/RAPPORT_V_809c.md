# Rapport V — dossier 809c : σ observé, un seuil σ* sépare-t-il les galaxies SPARC souples des groupes et des amas figés ?

Vérificateur indépendant V. Le protocole appliqué est `PROTOCOLE_809c.md`, et tout a été redérivé. Le répertoire E n'a pas été lu.

Fichiers produits :
- `V/calc_809_c.py` : calcul complet ;
- `V/info_809_c.py` : contrôles d'information ;
- `V/resultats_V_809_c.txt`, `V/info_809_c.txt` : sorties ;
- `V/valeurs_V_809_c.npz` : valeurs numériques ;
- `V/sigma_J_809V_c.png` : figure.

Exécution : `python3 -I -B`, numpy et scipy, matplotlib pour la figure seulement.

## 1. Données et conventions

**SPARC (175 galaxies).**
- Le MRT est lu en séparant par espaces, V_flat au champ d'index 15.
- Contrôle de lecture : NGC2403 donne V_flat = 131,2 km/s, valeur attendue.
- On pose σ_S = V_flat/√2.
- **40 galaxies ont V_flat = 0.** Pour elles, σ_S = max(V_obs)/√2 tiré du fichier rotmod (cas prévu par le protocole et déclaré ici). Liste : CamB, D512-2, D564-8, ESO444-G084, F563-V1, F565-V2, F567-2, F568-1, F568-3, F574-2, F583-4, NGC2955, NGC4068, NGC4389, NGC6789, NGC7793, UGC00191, UGC00634, UGC00891, UGC02023, UGC02455, UGC04483, UGC05414, UGC05750, UGC05764, UGC05829, UGC05918, UGC05999, UGC07089, UGC07232, UGC07323, UGC07559, UGC07577, UGC07608, UGC07866, UGC08837, UGC11557, UGC11820, UGC12732, UGCA281.
- Le plus grand σ_S de ce sous-groupe vaut 195,2 km/s.

**Groupes Gastaldello 07, tableau 4 (16 lignes, données non fiables).**
- NFW de paramètres c_Δ et r_Δ (r_s = r_Δ/c_Δ), normalisé pour que M_NFW(<r_Δ) = M_Δ. r_Δ est pris tel quel (H0 = 70, sans conversion).
- f_gas,Δ est lu en colonne 7, dans l'ordre du fichier.
- Contrôle de cohérence interne (information) : Δ·ρ_c(H0 = 70)·(4/3)π r_Δ³ / M_Δ est compris entre 0,925 et 0,996. Les triplets (Δ, r_Δ, M_Δ) sont donc cohérents entre eux.

**Amas X-COP (12).** NFW avec M200 = MHSE200, c200 et R200 tirés du fichier, comme en 809b-V. La Jeans est évaluée sur [10 kpc ; R500].

**Loi.**
- On inverse g_N = 2B(y − D) par recherche de racine (brentq), puis g = B(2y − D), avec D = y/(√(1+9y²) + 3y), B = 6 a0 et a0 = 1,132e-10 m/s².
- Contrôle des régimes :
  - pour g_N = 1e-12, on obtient g = 1,127e-11, soit ≈ √(a0 g_N) à 6 % près (régime profond) ;
  - pour g_N = 1e-8, on obtient g − g_N = 1,131e-10 ≈ a0.

**Jeans.**
- Calcul isotrope, avec le NFW total à la fois comme traceur et comme potentiel.
- σ² = (1/ρ) ∫_r^{100 r_Δ} ρ G M / r'² dr'. Le NFW est prolongé sans troncature et le bord est fixé à 100 r_Δ, avec r_Δ = R200 pour les amas.
- Changer la borne de 100 r_Δ à 10⁴ r_Δ ne modifie pas σ_J(10 kpc) de NGC2563 à 10⁻³ km/s près.

## 2. Contrôle « figé requis » (groupes)

Méthode :
- M_b = f_gas,Δ M_Δ + 1,0 L_K ;
- g = glaw(G M_b / r_Δ²) ;
- M_MOND = g r_Δ² / G ;
- le groupe exige le figé si M_MOND/M_Δ < 0,8.

| groupe | Δ | M_Δ [1e13] | M_b [1e13] | g_N/a0 | M_MOND [1e13] | M_MOND/M_Δ | figé requis |
|---|---|---|---|---|---|---|---|
| NGC5044 | 1250 | 1,85 | 0,149 | 0,021 | 1,120 | 0,605 | oui |
| NGC1550 | 2500 | 1,42 | 0,123 | 0,033 | 0,758 | 0,534 | oui |
| NGC2563 | 2500 | 0,92 | 0,058 | 0,021 | 0,438 | 0,476 | oui |
| A262 | 2500 | 3,59 | 0,300 | 0,043 | 1,630 | 0,454 | oui |
| NGC533 | 1250 | 1,30 | 0,148 | 0,027 | 1,004 | 0,772 | oui |
| MKW4 | 1250 | 3,21 | 0,354 | 0,035 | 2,117 | 0,660 | oui |
| IC1860 | 1250 | 2,36 | 0,200 | 0,024 | 1,410 | 0,597 | oui |
| **NGC5129** | 1250 | 0,84 | 0,108 | 0,026 | 0,737 | **0,877** | **non → exclu** |
| NGC4325 | 2500 | 1,32 | 0,089 | 0,025 | 0,616 | 0,467 | oui |
| ESO5520200 | 1250 | 5,51 | 0,418 | 0,029 | 2,723 | 0,494 | oui |
| AWM4 | 1250 | 7,38 | 0,555 | 0,032 | 3,471 | 0,470 | oui |
| ESO3060170 | 2500 | 5,97 | 0,416 | 0,044 | 2,256 | 0,378 | oui |
| **RGH80** | 500 | 1,85 | 0,338 | 0,026 | 2,294 | **1,240** | **non → exclu** |
| MS0116 | 1250 | 4,92 | 0,255 | 0,019 | 2,002 | 0,407 | oui |
| A2717 | 500 | 10,68 | 1,186 | 0,029 | 7,718 | 0,723 | oui |
| RXJ1159 | 500 | 6,13 | 0,612 | 0,022 | 4,502 | 0,734 | oui |

**F_g compte 14 groupes ; NGC5129 et RGH80 sont exclus.**

RGH80 a f_gas = 0,154, une valeur atypique. Elle vient peut-être de la lecture des colonnes dans l'ordre, mentionnée comme non fiable.

## 3. σ_J(r) des objets figés (NFW seul) et σ*_F

Minimum de σ_J(r) sur [10 kpc ; R], en km/s :

| groupe (R = r_Δ) | σ_J(10 kpc) | min (r_min) | σ_J(R) |
|---|---|---|---|
| NGC5044 | 293,7 | 293,7 (10) | 302,1 |
| NGC1550 | 333,9 | 305,7 (r_Δ = 215) | 305,7 |
| **NGC2563** | 255,0 | **255,0 (10)** | 282,2 |
| A262 | 351,8 | 351,8 (10) | 451,0 |
| NGC533 | 307,0 | 259,2 (r_Δ = 262) | 259,2 |
| MKW4 | 354,4 | 354,4 (10) | 360,0 |
| IC1860 | 298,7 | 298,7 (10) | 333,5 |
| NGC4325 | 291,5 | 291,5 (10) | 313,2 |
| ESO5520200 | 346,0 | 346,0 (10) | 455,0 |
| AWM4 | 392,9 | 392,9 (10) | 491,7 |
| ESO3060170 | 402,2 | 402,2 (10) | 536,7 |
| MS0116 | 317,7 | 317,7 (10) | 451,2 |
| A2717 | 341,8 | 341,8 (10) | 478,7 |
| RXJ1159 | 375,2 | 375,2 (10) | 379,1 |

Pour les amas, le minimum est toujours atteint à 10 kpc :

| amas | A1644 | A1795 | A2029 | A2142 | A2255 | A2319 | A3158 | A3266 | A644 | A85 | RXC1825 | ZW1215 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| σ_J(10 kpc) | 320,8 | 483,9 | 541,2 | 493,0 | 349,0 | 550,5 | 402,6 | 425,7 | 550,8 | 449,0 | 420,6 | 419,0 |

- **σ*_F = 254,96 km/s**, atteint par NGC2563 à r = 10 kpc.
- Les objets figés les plus bas sont NGC2563 (255,0), NGC533 (259,2), NGC4325 (291,5), NGC5044 (293,7), IC1860 (298,7) et NGC1550 (305,7).
- L'amas le plus bas est A1644 (320,8).

## 4. Critère et verdict

- Seuil de comparaison : σ*_F × 10^(−0,02) = 243,48 km/s.
- **N_S,ok = 175 / 175, donc ≥ 158 : le point 3 est rempli.**
- Les 6 plus grands σ_S, ceux qui fixent la marge, sont :
  - UGC02487 : 234,76 ;
  - ESO563-G021 : 222,46 ;
  - NGC5985 : 207,61 ;
  - UGC02885 : 204,71 ;
  - UGC11914 : 203,72 ;
  - NGC2841 : 201,38.
- Écart entre σ*_F et le plus grand σ_S : log10(254,96/234,76) = 0,036 dex, contre 0,020 dex exigé.

Le protocole ne demande les grandeurs suivantes que si le point 3 échoue ; elles sont données pour information.
- Le 158ᵉ σ_S est celui d'UGC09133 (160,37 km/s), d'où σ* = 167,93 km/s.
- Galaxies des rangs 156 à 161 : NGC0801 (155,63), NGC3953 (156,13), UGC09133 (160,37), UGC12506 (165,46), NGC7331 (169,00), NGC3992 (170,41).
- Rayons r_s (plus grand r de ]0 ; R] où σ_J < σ*) :
  - groupes : de 0,68 à 1,97 kpc (NGC2563 : 1,97) ;
  - amas : de 0,38 à 1,82 kpc (A1644 : 1,82).
- On obtient donc N_a = 0 et N_g = 0.

### **VERDICT (convention principale, NFW seul) : PASSE**

Tous les objets figés restent au-dessus du seuil en dehors du cœur de 10 kpc. Les 175 galaxies SPARC sont sous σ*_F × 10^(−0,02).

**Fragilité (information).** La marge est faible, 0,016 dex au-delà de l'exigence. Elle repose sur un seul groupe, NGC2563, évalué à la borne de 10 kpc, et sur une seule galaxie, UGC02487.

Le groupe exclu NGC5129 aurait min σ_J = 226,8 km/s s'il était inclus. Comme 226,8 × 10^(−0,02) = 216,6 km/s, UGC02487 et ESO563-G021 passeraient au-dessus du seuil. On aurait alors N_S,ok = 173, ce qui reste ≥ 158 : le verdict ne change pas.

## 5. Variante (information) : galaxie centrale

- Modèle : Hernquist de masse M* = 1,0 L_K et de paramètre a = 5 kpc, ajouté au potentiel. Le traceur reste le NFW.
- σ_J(10 kpc) augmente de 30 à 100 km/s.
- σ*_F devient 264,1 km/s (NGC533, à r = r_Δ). Le minimum de NGC2563 monte à 285,1 km/s.
- N_S,ok = 175 et N_g = 0, avec des r_s ≤ 0,24 kpc.
- **Variante : PASSE.**
- Les amas sont gardés en NFW seul (voir l'écart 3 ci-dessous).

## 6. Écarts déclarés « hors protocole » et interprétations

1. **Bord de la Jeans.** « Prolongé sans troncature jusqu'à 100 r_Δ » est lu comme σ(100 r_Δ) = 0, avec r_Δ = R200 pour les amas. L'effet est nul au regard du calcul jusqu'à l'infini.
2. **Recherche de r_s.** Elle porte sur ]0,01 kpc ; R]. Ces valeurs sont données pour information, puisque le point 3 est rempli.
3. **Variante galaxie centrale.** Le fichier X-COP ne donne pas L_K pour les galaxies centrales des amas. La variante est donc appliquée aux seuls groupes, et son σ*_F combine des groupes avec Hernquist et des amas en NFW seul. Aucune masse n'a été inventée.
4. **« Les 6 galaxies qui fixent les seuils ».** La consigne est ambiguë. J'ai donné à la fois les 6 plus grands σ_S, qui fixent la marge sur σ*_F, et les rangs 156 à 161, autour du 158ᵉ qui fixe σ*.
5. **Correction en cours de travail.** Dans une première exécution, un conflit de nom d'attribut (`rs`) écrasait le rayon d'échelle NFW après le calcul de r_s. σ*_F et N_S,ok n'étaient pas touchés, puisqu'ils sont calculés avant, mais la variante et la figure étaient fausses. Le défaut est corrigé et tous les résultats ci-dessus viennent de l'exécution corrigée.
6. **Constantes.** G = 6,67430e-11, M☉ = 1,98892e30 kg, kpc = 3,085677581e19 m.

## 7. Figure

`V/sigma_J_809V_c.png` :
- **panneau gauche :** σ_J(r) des 14 groupes de F_g (bleu, NFW seul en trait plein, variante en pointillé) et des 12 amas (orange). Les points marquent le minimum sur [10 kpc ; R]. La zone grisée correspond au cœur < 10 kpc. On y trace aussi σ*_F (tirets) et σ* (pointillés) ;
- **panneau droit :** histogramme des 175 σ_S, avec les mêmes axes.

## Résumé court

- **Contrôle « figé requis » :** 14 groupes sur 16 exigent le figé ; NGC5129 (0,88) et RGH80 (1,24) sont exclus.
- **σ*_F = 255,0 km/s**, fixé par NGC2563 à 10 kpc. Le plus bas des amas est A1644, à 320,8 km/s.
- **N_S,ok = 175 ≥ 158, verdict PASSE.** La marge est de 0,036 dex face aux 0,020 exigés, et repose sur UGC02487 (σ_S = 234,8 km/s).
- **Variante galaxie centrale :** σ*_F = 264,1 km/s, PASSE.
- La conclusion reste fragile : elle tient à un seul groupe pris à la borne de 10 kpc et à des données de groupes non fiables.
