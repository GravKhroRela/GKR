# Rapport V — dossier 843 : bord conservatif R_G (« Gauss »)

V, 2 déc. 2026. Calcul indépendant à partir de `PROTOCOLE_843.md` et de `PROTOCOLE_838.md`. Je n'ai lu aucun fichier E/.

**Code** (dans `V/`)
- `v843.py` : passages M_ph = M_réelle, R_G (deux lectures), modèle G, parties B et C.
- `v843_A.py`, `v843_A2.py` : partie A (masses du protocole, balayage, fenêtre sans bord).
- `v843_run.py` : parties B et C (`ext` = lecture principale, `int` = variante).
- `v843_C2.py` : diagnostic des galaxies SPARC sans bord, et variante M_b = 1,3 M_*.
- Modules repris tels quels de mes V/838 et V/839 (seul le chemin change) : `v838.py` (ΔΣ projeté, sphère tronquée à 20 Mpc, deux halos BBKS, biais ST), `vbase.py`, `v837cos.py`.

**Sorties** : `run_A.out`, `run_A2.out`, `run_ext.out`, `run_int.out`, `run_C2.out`. Exécution en `python3 -I -B`, numpy/scipy seulement.

**Contrôle de continuité** : χ²(L) redonne exactement V/838, soit D1 20,70 / 18,61, D2 105,78 / 128,76 et D3 249,30 / 258,82 (b ST / b = 0).

**Définitions**
- M_ph(r) = g_loi(G M_b/r²) r²/G, avec les baryons ponctuels (convention 838).
- M_réelle(r) = M_b + M_NFW(<r). Halo de Moster z = 0 avec M_* = M_b/1,3, c de Dutton–Macciò, R200 sur ρ_c(0).
- D(r) = M_ph − M_réelle.

## 0. Ambiguïté principale : D(r) a en général deux zéros

Près du centre, M_ph − M_b ≈ a0 r²/G, alors que M_NFW ≈ 2π ρ_s r_s r². M_ph dépasse donc légèrement M_réelle aux petits r : le rapport vaut 1,02 à 1,18 à 0,01 R200.

Le profil type comporte trois régions :
1. M_ph > M_réelle au centre ;
2. un **premier zéro descendant** (0,03 à 0,19 R200) ;
3. un creux (minimum vers 0,2 R200), puis un **zéro montant**, au-delà duquel M_ph > M_réelle partout (M_ph ∝ r contre M_NFW ∝ ln r).

Lectures retenues :
- **Lecture principale (`ext`)** : R_G = dernier zéro montant. C'est le bord au-delà duquel la loi créerait de la masse à tout rayon, et le seul zéro qui correspond à l'image du protocole (« la phase souple s'arrête où… »).
- **Variante (`int`)** : R_G = premier zéro depuis le centre, lecture littérale de « le domaine s'arrête au rayon où M_ph = M_réelle ».

**Cas sans bord.** Il y a des masses où M_ph > M_réelle **partout** (aucun zéro), signalées comme le demande le protocole (§1, §3).

## 1. Partie A — R_G/R200 (M_b = 1,3 M_*, lecture `ext`)

| galaxie | log M_b | log M200 | R200 [kpc] | zéros [kpc] | **R_G/R200** (ext) | R_G/R200 (int) |
|---|---|---|---|---|---|---|
| **KiDS moyenne, log M_gal = 10,69** | 10,690 | 12,066 | 222,5 | 17,5 ↓ ; 137,2 ↑ | **0,617** (137 kpc) | 0,079 |
| KiDS −0,2 dex (10,49) | 10,49 | 11,798 | 181,2 | 31,5 ↓ ; 45,3 ↑ | 0,250 | 0,174 |
| KiDS +0,2 dex (10,89) | 10,89 | 12,476 | 304,8 | 10,2 ↓ ; 504 ↑ | 1,653 | 0,034 |
| log M_* = 9 | 9,114 | 10,997 | 98,0 | 3,9 ↓ ; 96,3 ↑ | **0,982** | 0,039 |
| log M_* = 10 | 10,114 | 11,499 | 144,0 | 27,0 ↓ ; 30,5 ↑ | **0,212** | 0,188 |
| log M_* = 10,5 | 10,614 | 11,949 | 203,4 | 21,3 ↓ ; 89,8 ↑ | **0,441** | 0,105 |
| log M_* = 11 | 11,114 | 13,030 | 466,2 | 2285 ↑ (seul zéro ; M_ph < M_réelle à l'intérieur) | **4,90** | 4,90 |

**Balayage** (`run_A.out`, `run_A2.out`). R_G/R200 n'est pas monotone :
- 5,0 à log M_* = 7, puis 0,98 à 9, puis 0,21 à 10,0 ;
- **aucun bord pour log M_* ∈ [10,02 ; 10,36]**. Dans cette fenêtre, M_ph > M_réelle partout, avec un minimum du rapport de 1,000 à 1,021, atteint vers 0,2 R200 : les deux zéros fusionnent puis disparaissent ;
- ensuite 0,29 à 10,4, puis 0,69 à 10,6, 1,87 à 10,8, 4,9 à 11,0 et 60 à 11,6 ;
- enfin, aucun zéro jusqu'à 10⁵ kpc à log M_* = 11,8 (M_ph < M_réelle partout).

**Tranches D3** (ext) :

| tranche (log M_*) | R_G [kpc] | R_G/R200 | remarque |
|---|---|---|---|
| 9,4 | 71 | 0,63 | |
| 10,45 | 69 | 0,36 | |
| 10,7 | 300 | 1,12 | |
| 10,9 | 1176 | 3,06 | trois zéros : 0,5, 6,3 et 1176 kpc |

**Lecture physique.** Le bord n'est pas « émergent et stable ». Il se place entre 0,2 et 5 R200 selon la masse, disparaît dans une fenêtre de 0,35 dex autour de log M_* ≈ 10,2, et sa position est très sensible à la masse (±0,2 dex autour de la galaxie KiDS donne 0,25 à 1,65 R200). Pour la galaxie KiDS moyenne, M_ph/M_réelle reste entre 0,88 et 1,03 jusqu'à R_G : **le modèle G est presque ΛCDM partout**.

## 2. Partie B — lentilles

**Modèle G** : M_ph(r) pour r ≤ R_G, puis M_b + M_NFW(r). La continuité est automatique. La projection, la troncature, le terme à deux halos et les données sont ceux de V/838.

**f_sat** : principal = facteur appliqué au modèle total (1h + 2h) pour R > 0,3 Mpc (convention de mon V/839). Variante : facteur sur le seul terme à un halo.

Notations : G(f), L(f) et Λ(f) sont les χ² avec f_sat = f. N = 15, 15 et 60 pour D1, D2 et D3.

### Lecture principale (`ext`), f_sat sur le total
| jeu | b | G(1) | L(1) | Λ(1) | G(1,3) | L(1,3) | Λ(1,3) | G1−L1 | **G1,3−L1** | **G1,3−L1,3** |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | ST | 20,45 | 20,70 | 20,51 | 16,84 | 27,92 | 16,90 | **−0,25** | −3,86 | −11,08 |
| D1 | 0 | 24,54 | 18,61 | 24,58 | 20,10 | 20,73 | 20,14 | +5,93 | +1,49 | −0,63 |
| D2 | ST | 287,68 | 105,78 | 291,64 | 175,58 | 91,27 | 179,49 | +181,91 | **+69,81** | **+84,31** |
| D2 | 0 | 392,59 | 128,76 | 396,27 | 284,36 | 61,62 | 288,00 | +263,83 | +155,60 | +222,75 |
| D3 | ST | 338,71 | 249,30 | 612,05 | 288,40 | 251,97 | 694,30 | +89,41 | **+39,10** | **+36,43** |
| D3 | 0 | 409,87 | 258,82 | 671,94 | 334,21 | 193,76 | 723,13 | +151,05 | +75,39 | +140,46 |

**Information, restriction R ≤ 0,3 Mpc** (f_sat sans effet ici), G − L en b ST : D2 +1,10, D3 +10,09.

**Variante f_sat sur le seul terme à un halo**, b ST :
- D1 : G1,3 − L1 = −3,55 et G1,3 − L1,3 = −8,67 ;
- D2 : +88,96 et +116,25 ;
- D3 : +40,26 et +60,39.

**Masse de D1 ±0,2 dex**, b ST :
- log M = 10,49 : G − L = +5,57 (f_sat = 1) ;
- log M = 10,89 : G − L = −3,69.

D1 reste ≤ +10 en b ST, mais atteint +11,49 en b = 0 à −0,2 dex.

### Variante `int` (bord au premier zéro)
- G est égal à Λ, à 0,1 près (R_G = 0,5 à 24 kpc, sous tous les points).
- D1 : G − L = −0,19 (b ST, f_sat = 1).
- D2 : +73,7 (f_sat = 1,3 contre L(1)) et +88,2 (contre L(1,3)).
- D3 : +445 et +442.

### Critère B (b ST, χ²(G) − χ²(L) ≤ +10)
- **D1 : tenu** dans toutes les lectures (−0,25 ; −3,86 ; −11,08 ; variante `int` −0,19). En b = 0, +5,93. D1 ne discrimine pas : G, Λ et L y sont à moins de 6.
- **D2, f_sat = 1,3 : violé**, +69,8 contre L(1) et +84,3 contre L(1,3). Il faudrait ≤ +10.
- **D3, f_sat = 1,3 : violé**, +39,1 contre L(1) et +36,4 contre L(1,3).
- Aucune lecture (f_sat sur le 1h, b = 0, `int`) ne rétablit D2 ou D3.

**B n'est tenu que sur D1.** La raison est structurelle : pour la masse KiDS moyenne, G ≈ Λ (χ² 287,7 contre 291,6 sur D2). Le bord conservatif supprime le signal de lentille que la loi produit au-delà de ~140 kpc, alors que KiDS l'exige. Sur D3, G fait mieux que Λ (339 contre 612) seulement parce que R_G est grand pour les deux tranches massives (1,1 et 3,1 R200).

## 3. Partie C — SPARC

**Données**
- 175 galaxies et 3391 points.
- M_* = 0,5 L[3.6] (colonne 8 du mrt), pour le halo de Moster z = 0 avec c de Dutton–Macciò et ρ_c(0).
- M_b = V_bar² R/G au dernier point, avec V_bar² = V_gas|V_gas| + 0,5 V_disk|V_disk| + 0,7 V_bul|V_bul|.

**Lecture `ext`**
- **Galaxies avec bord (116)** : tous leurs points sont à l'intérieur de R_G.
  - Le pire cas est NGC3741 : R_max/R_G = 0,65 (R_G = 10,8 kpc = 0,20 R200).
  - R_G/R200 vaut de 0,20 à 26, médiane 0,82.
- **59 galaxies (1124 points) n'ont pas de bord** : M_ph > M_réelle à tout rayon.
  - Ce sont surtout des galaxies riches en gaz (M_b/M_* de 1,4 à 21), par exemple NGC3198, NGC2403, IC2574, DDO170 et UGC00128.
  - L'excès minimal, sur [1 kpc ; 10 Mpc], va de 0,3 % à 16 % (médiane 4,2 %).

| lecture du cas « sans bord » | fraction des points à l'intérieur de R_G | critère C (≥ 95 %) |
|---|---|---|
| pas de bord = domaine souple illimité (tout compte dedans) | **3391/3391 = 100,0 %** | tenu |
| pas de bord = pas de domaine conservatif (rien ne compte dedans) | 2267/3391 = **66,9 %** | **violé** |

**Autres lectures**
- M_b = max V_bar² R/G au lieu du dernier point : résultats identiques (100 % / 66,9 %).
- Variante `int` : **87,4 %** si l'on compte les galaxies sans bord dedans, 54,3 % sinon. **C est violé** dans les deux cas. 66 galaxies ont des points hors de R_G, par exemple UGC05253 (R_G = 2,5 kpc).
- Information : M_b = 1,3 M_* (convention de la partie A) au lieu de M_b de SPARC donne 7 galaxies sans bord, et 99,88 % / 96,0 % des points dedans.

## 4. Verdict

| critère | lecture principale (`ext`) | autres lectures |
|---|---|---|
| B, D1 | **tenu** (−0,25) | tenu partout en b ST |
| B, D2 et D3 (f_sat = 1,3, b ST) | **violé** (+69,8 / +84,3 ; +39,1 / +36,4) | violé partout |
| C | **100 %** si l'absence de bord vaut domaine illimité ; **66,9 %** sinon | `int` : 87,4 % ou 54,3 % |

Application de la grille :
- **GAUSS-OUI** est exclu, puisque B est violé sur D2 et D3.
- **GAUSS-PARTIEL** demande C tenu et B tenu seulement sur D1 : c'est le cas dans la lecture principale si l'on compte les galaxies sans bord comme intérieures.
- **GAUSS-NON** s'applique si les galaxies sans bord comptent dehors (C = 66,9 %), ou dans la variante `int` (C = 87,4 %).

**Verdict V : GAUSS-PARTIEL dans la lecture principale (R_G = dernier zéro montant, absence de bord = domaine illimité), à la limite de GAUSS-NON.**

- C n'est tenu que grâce à cette lecture du cas sans bord, qui concerne un tiers des points SPARC.
- La lecture stricte (« la loi crée de la masse partout, donc l'hypothèse conservative est violée ») donne **GAUSS-NON**.
- Dans tous les cas, B échoue nettement sur KiDS, parce que le bord rend le modèle presque ΛCDM pour les galaxies de masse KiDS.

## 5. Ambiguïtés et lectures signalées

1. **Choix du zéro** : deux zéros (parfois trois) en général (§0). Le premier zéro, autour de 0,03 à 0,19 R200, n'est qu'un effet du terme a0 r²/G face au cœur NFW en r². Je retiens le dernier zéro montant ; la variante `int` est donnée.
2. **Absence de bord** : pour log M_* ∈ [10,02 ; 10,36] avec M_b = 1,3 M_*, et pour 59 galaxies SPARC, M_ph > M_réelle partout. Le protocole demande de le signaler, mais ne dit pas comment compter ces points en partie C. Le verdict en dépend (PARTIEL ou NON).
3. **Excès central** : même avec un bord, M_ph > M_réelle aux petits rayons (jusqu'à +18 % à 0,01 R200 pour log M_* = 9). L'hypothèse « ne crée pas de masse » n'est donc vérifiée qu'au sens de Gauss au bord, pas rayon par rayon.
4. **Baryons ponctuels** : c'est la convention 838. Avec une distribution étendue, la zone centrale changerait, ainsi que le premier zéro. Le zéro extérieur bougerait peu.
5. **f_sat** : appliqué au total en principal ; la variante sur le seul terme à un halo ne change pas la conclusion. Comparaisons faites contre L(1) et contre L(1,3), les deux sont données.
6. **Sensibilité à la masse** : R_G/R200 passe de 0,25 à 1,65 pour ±0,2 dex autour de la galaxie KiDS moyenne. Un bord « sans constante » est donc extrêmement dépendant de la relation M_*–M_halo et de M_b.
7. **Halo SPARC** : Moster avec M_* = 0,5 L, mais M_b tiré de la courbe de rotation. L'écart M_b/M_* (jusqu'à 21 pour les naines gazeuses) pilote l'absence de bord. Avec M_b = 1,3 M_*, il ne reste que 7 galaxies sans bord.
8. **Croissance (D)** : ΛCDM par construction hors de R_G. Je ne l'ai pas recalculée, puisque le protocole ne la met pas en critère.

## 6. Résumé (10 lignes)

1. D(r) = M_ph − M_réelle a en général deux zéros : un premier descendant à 0,03–0,19 R200, puis un montant. Je prends R_G = le zéro montant extérieur ; la variante `int` (premier zéro) est donnée.
2. A : R_G/R200 = 0,617 (137 kpc) pour la galaxie KiDS moyenne (log M_gal = 10,69). Pour log M_* = 9 / 10 / 10,5 / 11 : 0,98 / 0,21 / 0,44 / 4,90.
3. A : pas de bord (M_ph > M_réelle partout) pour log M_* ∈ [10,02 ; 10,36]. R_G/R200 n'est pas monotone (5 à log M_* = 7, 60 à 11,6) et vaut 0,25 à 1,65 pour ±0,2 dex autour de KiDS.
4. B, D1 (b ST) : G 20,45 contre L 20,70 (−0,25) ; f_sat = 1,3 : 16,84 contre 20,70 / 27,92. Tenu. G ≈ Λ (20,51).
5. B, D2 (b ST, f_sat = 1,3) : G 175,6 contre L 105,8 / 91,3, soit **+69,8 / +84,3**. Violé ; G ≈ Λ (179,5).
6. B, D3 (b ST, f_sat = 1,3) : G 288,4 contre L 249,3 / 252,0, soit **+39,1 / +36,4**. Violé. Aucune lecture (b = 0, f_sat 1h, `int`) ne sauve D2 ou D3.
7. C : 116 galaxies avec bord, tous leurs points à l'intérieur (pire R_max/R_G = 0,65). 59 galaxies riches en gaz (1124 points) n'ont pas de bord.
8. C = 100 % si l'absence de bord vaut domaine illimité, 66,9 % sinon. Variante `int` : 87,4 % ou 54,3 %.
9. Le bord conservatif rend la loi presque ΛCDM pour les masses KiDS : il efface le signal de lentille au-delà de ~140 kpc, que KiDS exige.
10. **Verdict V : GAUSS-PARTIEL** (lecture principale ; B tenu seulement sur D1, C tenu), **à la limite de GAUSS-NON** (lecture stricte du cas sans bord ou variante `int`).
