# Rapport V — dossier 809b : Q(r) au cœur des amas et des groupes

Vérificateur indépendant V, 1er décembre 2026. J'applique `PROTOCOL_809b.md`, avec les conventions de l'étape 1 de 809 (`PROTOCOL_809.md` et mon script `e1_809.py`). Je n'ai pas lu `809_depairing/E/`. Tout a été dérivé à nouveau dans un script autonome.

## Fichiers

Tous les fichiers sont dans `computations/809_depairing/V/`.

| Fichier | Contenu |
|---|---|
| `calc_809_b.py` | Calcul complet : Q*, r_s, verdict, 4 variantes, figure (`python3 -I -B calc_809_b.py`, environ 3 s) |
| `results_V_809_b.txt` | Sortie brute |
| `values_V_809_b.npz` | Q*, Q(R_last) des galaxies, r_s,gal, r_s des amas et des groupes (4 conventions) |
| `Q_r_809V_b.png` | Figure Q(r) : galaxies (5 exemples et enveloppe des 175), amas, groupes, Q* et Q*_bas |
| `info_809_b.py` | Information seulement (hors protocole) : σ de Jeans comparé au σ adopté |

## 1. Conventions appliquées

Q(r) = ρ̄_c(<r)/σ³, en M☉ kpc⁻³ (km/s)⁻³. Constantes : G = 6,67430·10⁻¹¹ SI, h = 0,674, f_c = 0,84, ρ_crit = 3H₀²/8πG (z = 0).

**Galaxies (175 SPARC).** Conventions 807/809-V, inchangées :
- M* = 0,5 L[3,6] ;
- M200 par Moster 2013 ;
- c par Dutton–Macciò 2014 ;
- σ = V_max,NFW/√2, sur le NFW de masse M200 totale, sans f_c ;
- ρ̄_c(<r) = f_c ρ̄_NFW(<r). C'est la convention principale de 809 ; Q* reproduit exactement la valeur de l'étape 1.

**Amas X-COP (12).**
- NFW avec M200 = MHSE200 et c = c200, pris dans le fichier. R200 est aussi pris dans le fichier (`R200_Mpc`), comme pour σ en 809.
- ρ̄_c = (1 − f_b) ρ̄_NFW(<r), avec f_b = f_gas200 + 0,010.
- σ = √(G M200/2R200).
- r ∈ [5 kpc ; R500].
- Contrôle de cohérence : M_NFW(<R500)/MHSE500 vaut entre 0,993 et 1,003 pour les 12 amas. Le NFW du fichier reproduit donc la masse en R500.

**Groupes (9).** NGC 3992 (Ursa Major) est exclu, comme en 809 (σ_MOND ≥ σ_obs).
- M_b = M*/(1 − f_gas), lecture A.
- La condition (1 − f_b) M_NFW(<R_proj) = M_dyn − M_b, avec f_b = M_b/M_NFW(<R_proj), se réduit exactement à **M_NFW(<R_proj) = M_dyn**. On la résout en M200, avec c(M200) de Dutton–Macciò (h = 0,674) et R200 tiré de ρ_crit(z = 0).
- f_b = M_b/M_dyn est constant sur tout le profil.
- σ = σ_obs.
- r ∈ [5 kpc ; R_proj].

**Calcul de r_s.** Q(r) est évalué sur 2000 points logarithmiques (600 pour la variante 3). On prend le dernier point où Q ≥ Q*, puis on affine par brentq. On pose r_s = 0 si Q < Q* partout. Dans la convention principale et dans la variante 2, Q(r) est strictement décroissant, donc r_s est unique.

## 2. Seuil Q*

| Convention | Q* | Galaxie qui le fixe |
|---|---|---|
| Principale : ρ̄_c(<R_last), σ = V_max/√2 | **1,7188·10⁻²** | UGC02487 |
| Variante 1 : Q*_bas = Q* × 10⁻⁰·⁰² | 1,6415·10⁻² | — |
| Variante 2 : densité locale ρ_c(R_last) | 9,128·10⁻³ | UGC02487 |
| Variante 3 : σ de Jeans en R_last | 2,251·10⁻² | UGC02487 |

Les galaxies suivantes dans l'ordre croissant de Q sont les mêmes pour les trois conventions : UGC09133, UGC02885, NGC0801.

## 3. r_s par amas et par groupe (kpc)

### Amas X-COP

| Amas | c200 | f_b | σ (km/s) | R500 | Q(5 kpc) | Q(R500) | **r_s principal** | Var. 1 (Q*_bas) | Var. 2 (ρ local) | Var. 3 (σ de Jeans) |
|---|---|---|---|---|---|---|---|---|---|---|
| A1644 | 1,46 | 0,136 | 900 | 1054 | 4,14e-2 | 8,4e-5 | **12,0** | 12,5 | 14,9 | 45,0 |
| A1795 | 4,55 | 0,154 | 895 | 1153 | 1,36e-1 | 8,5e-5 | **35,8** | 37,3 | 41,3 | 48,8 |
| A2029 | 4,26 | 0,162 | 1101 | 1423 | 8,19e-2 | 4,5e-5 | **22,8** | 23,8 | 27,3 | 41,8 |
| A2142 | 3,14 | 0,178 | 1149 | 1424 | 5,27e-2 | 4,0e-5 | **15,0** | 15,7 | 18,4 | 39,8 |
| A2255 | 1,37 | 0,156 | 1045 | 1196 | 2,89e-2 | 5,4e-5 | **8,4** | 8,8 | 10,5 | 40,7 |
| A2319 | 4,86 | 0,247 | 1036 | 1346 | 9,79e-2 | 4,8e-5 | **26,7** | 27,8 | 31,4 | 41,3 |
| A3158 | 2,88 | 0,165 | 899 | 1123 | 7,81e-2 | 8,3e-5 | **21,9** | 22,9 | 26,5 | 46,6 |
| A3266 | 2,04 | 0,118 | 1183 | 1430 | 3,34e-2 | 3,8e-5 | **9,7** | 10,1 | 12,0 | 39,8 |
| A644 | 5,58 | 0,149 | 945 | 1230 | 1,59e-1 | 7,3e-5 | **40,5** | 42,2 | 45,8 | 47,8 |
| A85 | 3,31 | 0,169 | 976 | 1235 | 7,69e-2 | 6,4e-5 | **21,6** | 22,5 | 26,0 | 44,5 |
| RXC1825 | 3,35 | 0,165 | 877 | 1105 | 9,73e-2 | 9,0e-5 | **26,8** | 28,0 | 31,9 | 48,0 |
| ZW1215 | 2,11 | 0,102 | 1129 | 1358 | 3,89e-2 | 4,6e-5 | **11,2** | 11,8 | 13,9 | 41,4 |

Bilan de la convention principale :
- 10 amas sur 12 ont r_s > 10 kpc ; seuls A2255 (8,4) et A3266 (9,7) restent sous 10 kpc ;
- r_s,max(amas) = 40,5 kpc (A644) ;
- r_s/R500 va de 0,007 à 0,033.

### Groupes

| Groupe | Alias | M200 (M☉) | c | R200 (kpc) | f_b | σ_obs | R_proj | Q(5 kpc) | Q(R_proj) | **r_s principal** | Var. 1 | Var. 2 | Var. 3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NGC 4472 | Virgo B/M49 | 2,32e14 | 4,82 | 1300 | 0,022 | 291 | 696 | 3,16 | 3,9e-3 | **320,6** | 329,0 | 282,4 | 70,0 |
| NGC 3311 | Hydra I | 6,87e14 | 4,32 | 1867 | 0,019 | 426 | 520 | 1,28 | 4,2e-3 | **217,3** | 224,3 | 212,8 | 52,6 |
| NGC 4696 | Centaurus | 2,27e14 | 4,83 | 1291 | 0,026 | 303 | 690 | 2,78 | 3,4e-3 | **296,5** | 304,4 | 263,5 | 70,3 |
| NGC 1316 | Fornax | 2,22e14 | 4,85 | 1281 | 0,025 | 244 | 454 | 5,30 | 1,49e-2 | **421,4** | 431,8 | 358,0 | 70,8 |
| NGC 4261 | — | 1,36e14 | 5,09 | 1088 | 0,021 | 276 | 358 | 3,31 | 1,22e-2 | **297,3** | 304,8 | 256,8 | 81,8 |
| NGC 5846 | — | 9,21e13 | 5,30 | 955 | 0,016 | 228 | 395 | 5,42 | 1,41e-2 | **356,8** | 365,2 | 295,2 | 92,2 |
| NGC 5371 | — | 8,91e13 | 5,31 | 945 | 0,025 | 195 | 455 | 8,52 | 1,63e-2 | **443,8** | 453,8 | 356,9 | 92,6 |
| NGC 3223 | Antlia | 2,03e15 | 3,87 | 2679 | 0,007 | 404 | 368 | 1,92 | 1,47e-2 | **331,1** | 341,7 | 326,1 | 41,3 |
| NGC 5044 | — | 9,17e13 | 5,30 | 954 | 0,019 | 245 | 480 | 4,35 | 7,6e-3 | **318,4** | 326,1 | 267,0 | 92,1 |

Bilan de la convention principale :
- les 9 groupes ont r_s entre 217 et 444 kpc, soit 42 % à 98 % de R_proj ;
- r_s,max(groupes) = 443,8 kpc (NGC 5371) ;
- N_g,30 = 9.

Q(5 kpc) vaut entre 1,3 et 8,5 pour les groupes. C'est 75 à 500 fois Q*.

## 4. Verdict (convention principale)

| Quantité | Valeur | Condition PASSE | Condition PARTIEL |
|---|---|---|---|
| r_s,max(amas) | **40,5 kpc** | ≤ 10 kpc : non | ≤ 10 kpc : non |
| r_s,max(groupes) | **444 kpc** | ≤ 10 kpc : non | — |
| N_g,30 | **9** | — | ≤ 2 : non |

**Verdict : ÉCHOUE.** La condition PARTIEL échoue sur ses deux clauses : les amas dépassent 10 kpc (10 sur 12) et les 9 groupes dépassent 30 kpc. Pour les groupes, le cœur souple prédit couvre l'essentiel du rayon observé, bien au-delà de la galaxie centrale.

## 5. Variantes (information, le verdict ne change pas)

| Variante | Q* | r_s,max(amas) | r_s,max(groupes) | N_g,30 | Verdict que donnerait la table |
|---|---|---|---|---|---|
| 1. Q*_bas | 1,64e-2 | 42,2 | 453,8 | 9 | ÉCHOUE |
| 2. Densité locale ρ_c(r) | 9,13e-3 | 45,8 | 358,0 | 9 | ÉCHOUE |
| 3. σ(r) de Jeans isotrope NFW | 2,25e-2 | 48,8 | 92,6 | 9 | ÉCHOUE |

Précisions sur la variante 3 :
- la densité reste la moyenne ρ̄_c(<r), seul σ change ;
- σ(r) est la dispersion radiale isotrope d'un NFW non tronqué, intégrée jusqu'à l'infini ;
- pour les galaxies, c'est le NFW de M200 total, sans f_c, comme pour σ principal ;
- pour les groupes, c'est le NFW de M200 résolu au § 1.

Effet de la variante 3 :
- **Amas.** σ_J est bas au centre (250 à 440 km/s à 5 kpc), ce qui élève Q et fait monter les r_s à 40–49 kpc.
- **Groupes.** σ_J(R_proj) = 410 à 1220 km/s, soit environ 1,7 à 3 fois σ_obs. Q baisse et r_s tombe à 41–93 kpc, mais reste au-dessus de 30 kpc pour les 9 groupes.
- **Galaxies.** σ_J(R_last)/(V_max/√2) vaut entre 0,78 et 0,93.

**Variante 4 : rayon souple des galaxies, r_s,gal tel que Q(r_s,gal) = Q*.** Le Q principal est appliqué aux 175 galaxies, avec le NFW prolongé sans troncature au-delà de R200.

| Quantile | 0 | 10 % | 25 % | 50 % | 75 % | 90 % | 100 % |
|---|---|---|---|---|---|---|---|
| r_s,gal (kpc) | 80,4 | 156 | 189 | 206 | 209 | 211 | 213 |
| r_s,gal/R_last | 1,00 | 3,3 | 7,5 | 17,5 | 31,8 | 54,7 | 299 |
| r_s,gal/R200 | 0,08 | 0,38 | 0,88 | 1,90 | 2,37 | 3,02 | 4,50 |

Lecture de ces quantiles :
- 172 galaxies sur 175 ont r_s,gal > 100 kpc ;
- 126 galaxies ont r_s,gal > R200, donc dans la zone où le NFW est extrapolé ;
- la plus petite valeur est UGC02487, où r_s,gal = R_last par construction ;
- les naines saturent vers 213 kpc.

La saturation des naines s'explique simplement. Loin de r_s, ρ̄(<r) ≈ M200/r³ à un facteur logarithmique près, et σ³ ∝ V200³ ∝ M200. Q(r) y devient presque indépendant de la masse, et le seuil Q* fixe un rayon quasi universel d'environ 200 kpc.

**La prédiction de taille des domaines souples est donc de 100 à 200 kpc**, pour la plupart au-delà de R200. Ce n'est pas une taille liée au disque.

## 6. Choix, écarts et points à signaler

1. **Aucun écart au protocole dans le calcul principal.** `info_809_b.py` est hors protocole : il compare σ_J au σ adopté, pour information seulement.
2. **R200 des amas.** J'ai pris la valeur du fichier, pas celle recalculée par ρ_crit(z) avec mes constantes. Le recalcul donne des R200 plus grands de 2 à 2,5 %. M_NFW(<R500) reproduit MHSE500 à mieux que 1 %.
3. **Groupes : M200 très élevés.** La condition de lecture A impose M_NFW(<R_proj) = M_dyn. Avec les M_dyn du fichier (G M_dyn/σ²R entre 8 et 15, déjà signalé en 809), on obtient M200 = 0,9 à 20·10¹⁴ M☉. Antlia (NGC 3223) arrive à 2·10¹⁵ M☉, avec R200 = 2,7 Mpc. Ces valeurs viennent de données non fiables prises telles quelles.
4. **f_b des groupes très faible**, entre 0,007 et 0,026. C'est une conséquence de la lecture A (f_gas de 1 à 10 % des baryons). Avec ce f_b, (1 − f_b) ≈ 1 et le verdict n'y est pas sensible.
5. **Robustesse du verdict.** Il ne tient pas à un couple d'objets. Le Q des groupes en R_proj est déjà à peine sous Q* (c'est la marge de 0,022 dex de 809-E1). Comme Q croît vers le centre, la quasi-totalité de chaque groupe passe au-dessus de Q*. Pour les amas, Q(5 kpc) dépasse Q* d'un facteur 1,7 à 9,3.
6. **Interprétation, sans incidence sur le verdict.** Q* correspond à un rayon d'environ 200 kpc pour un halo galactique (variante 4), et les r_s des groupes (217 à 444 kpc) sont du même ordre. Le critère « souple si Q > Q* », appliqué localement, ne distingue donc guère une galaxie d'un groupe à l'intérieur de quelques centaines de kpc. La séparation de 809-E1 tenait au choix du rayon d'évaluation : R_last pour les galaxies, R_proj ou R500 pour les objets figés.

## Résumé court

- Q* = 1,719·10⁻² M☉ kpc⁻³ (km/s)⁻³, fixé par UGC02487 ; Q*_bas = 1,641·10⁻².
- **Amas.** r_s = 8,4 à 40,5 kpc. Seuls A2255 et A3266 restent sous 10 kpc ; r_s,max = 40,5 kpc (A644).
- **Groupes.** r_s = 217 à 444 kpc, soit 42 à 98 % de R_proj ; N_g,30 = 9/9.
- **Verdict : ÉCHOUE.** Les variantes 1 à 3 (Q*_bas, densité locale, σ de Jeans) donneraient aussi ÉCHOUE. La variante 3 ramène les groupes à 41–93 kpc mais pousse les amas à 40–49 kpc.
- Variante 4 : les galaxies seraient souples jusqu'à r_s,gal ≈ 80 à 213 kpc (médiane 206 kpc, soit 1,9 R200).
- Q est un critère qui suit surtout l'échelle de rayon. Appliqué en profil, il laisse les cœurs des groupes souples sur des centaines de kpc.
