# Dossier 1139 — Rapport du vérificateur V

Question : la gravité propre du sillage peut-elle renforcer assez le frottement dynamique pour aplatir la charge figée du cœur des amas ? (suite du 1137)

V a travaillé seulement dans `V/`. Il n'a rien lu de `E/` (ni 1139, ni 1137). Contexte lu : `PROTOCOLE.md` (1139 et 1137), `BILAN.md` 1137, `V/RAPPORT_V.md` 1137. Pour les constantes cosmologiques (h = 0,7, Ω_m = 0,3) et la relation de Dutton–Macciò, V a aussi consulté `1137/V/model1130.py`.

Fichiers :
- code : `model.py` (hôte, satellites, frottement), `orbits.py` (intégrateur et mesures), `core.py` (Q3) ;
- contrôles : `check_model.py`, `check_energy.py` ;
- sorties : `runs_out.txt`, `core_out.txt`, `res_*.npz`, `log_*.txt`.

Tout a été lancé avec `python3 -I` depuis `V/`.

## Q1 — Le facteur F d'après la littérature (de mémoire, sans accès au web)

**Ce que F mesure ici.** Dans la méthode du 1137 (V) :
- l'hôte est fait de particules soumises au seul monopôle ;
- les satellites sont rigides et interagissent par paires avec ces particules.

Le sillage local existe donc et freine le satellite, mais il n'a pas de gravité propre : la réponse de l'hôte d'ordre l ≥ 1 n'agit ni sur elle-même ni sur la graine, qui est fixe. F est le rapport entre le frottement d'un calcul auto-cohérent complet et celui de ce calcul restreint. Dans le modèle semi-analytique (Q2), F multiplie Chandrasekhar. La calibration C1 montre que F = 1 y reproduit le calcul restreint du 1137.

**Ce que dit la littérature.** Les références sont citées de mémoire ; les valeurs chiffrées sont à vérifier avant d'être citées.
- **Formule de Chandrasekhar et N-corps complets dans des hôtes à pointe.** Plusieurs études comparent la formule à des N-corps complets : White 1983 ; Hernquist & Weinberg 1989 ; Velázquez & White 1999 ; Colpi, Mayer & Governato 1999 (réponse linéaire avec gravité propre) ; van den Bosch et al. 1999 ; Jiang et al. 2008 ; Boylan-Kolchin, Ma & Quataert 2008 ; Petts, Gualandris & Read 2015–2016.
  - Toutes concluent que Chandrasekhar local, avec un lnΛ physique (b_max ≈ R ou ρ/|∇ρ|, b_min ≈ max(r_h, GM/v²)), reproduit les temps de chute à environ 10–30 % près, et au pire à un facteur ~1,5.
  - L'écart va dans les deux sens. Boylan-Kolchin+08 et Jiang+08 trouvent des temps de fusion N-corps plus longs que Lacey & Cole pour les rapports de masse 1:10–1:30.
  - Si la gravité propre du sillage doublait le frottement de façon générique, ces calibrations auraient trouvé un écart systématique d'un facteur 2. Elles ne l'ont pas trouvé.
- **Effet propre de la gravité de la réponse.**
  - Weinberg (1989) et Hernquist & Weinberg (1989) trouvent qu'elle augmente le couple. L'augmentation est de quelques dizaines de pour cent et peut approcher un facteur ~2 seulement pour des perturbateurs massifs (M_sat/M_hôte(<R) ≳ 0,1), par la réponse dipolaire (l = 1) faiblement amortie.
  - Le même mode l = 1 déplace aussi le centre de l'hôte (mouvement de recul). Cela réduit en partie le couple relatif.
  - Les études récentes du sillage du LMC dans la Voie lactée (Garavito-Camargo et al. 2019–2021 ; Tamfal et al. 2021) vont dans le même sens : la réponse globale compte pour les perturbateurs massifs, avec un effet sur la chute d'ordre unité et non de plusieurs facteurs.
- **Débris arrachés.** Les débris restent près du satellite et ajoutent un frottement « auto-entretenu » (Fujii, Funato & Makino 2006). La chute s'accélère d'un facteur ~1,3–2 pendant la phase de destruction, et seulement tant que les débris restent proches.
- **Cœur et arrêt du frottement.** Près du centre, ou quand M_sat ≳ M_hôte(<R), Chandrasekhar local surestime le frottement : arrêt dans les cœurs, « flottabilité » (Read+06, Goerdt+06, Inoue 2009–2011, Petts+16, Kaur & Sridhar 2018, Banik & van den Bosch 2021–22). Ce régime agit sous ~10 kpc et pousse F en dessous de 1.

**Cas présent.** À R = 50 kpc, un satellite de 2e11 M☉ d'étoiles a M_lié/M_hôte(<R) ≈ 3,5e11/5,3e12 ≈ 0,07. À 20 kpc, ce rapport vaut ≈ 0,15. On est donc dans le régime où la réponse globale compte, sans y être profondément.

**Fourchette retenue par V :**
- **F ≈ 1,0–1,5 relatif au calcul restreint**, valeur la plus probable ≈ 1,2 ;
- **F = 2 comme borne haute plausible**, pour les satellites les plus massifs et la phase des débris ;
- **F ≥ 3 exclu**, car contraire aux calibrations N-corps ;
- incertitude systématique sur la formule elle-même : ±30 % (dégénérée avec lnΛ, voir Q2).

La fourchette [1, 2] du protocole est raisonnable et plutôt généreuse.

## Q2 — Modèle semi-analytique (code propre à V)

**Hôte statique.**
- Charge : (1 − 0,156) NFW, M200 = 1e15 M☉, z = 0,25, c200 = 3,93 (Dutton–Macciò), R200 = 1897 kpc, r_s = 483 kpc.
- Graine : Hernquist de 0,45e12 M☉, R_e = 9,68 kpc (Shen+03), a = R_e/1,8153.

**Frottement.**
- Chandrasekhar × F, somme sur la charge et la graine. Chaque composante a sa maxwellienne locale, avec σ(r) donné par Jeans isotrope dans le potentiel total.
- σ_charge vaut 466, 624 et 856 km/s à 5, 20 et 100 kpc.
- Logarithme coulombien : lnΛ = ½ ln(1 + (b_max/b_min)²), avec b_max = R et b_min = max(r_½,lié, G m_lié/v²). Il vaut typiquement ≈ 2.

**Satellites.**
- 3 × 2e11 + 4 × 7,5e10 + 6 × 2,5e10 M☉ d'étoiles, soit 1,05e12 = 0,7 × 1,5e12 (facteur d'échelle 1).
- Étoiles en Hernquist ; R_e = 6,15, 3,55 et 1,92 kpc (Shen+03).
- Charge selon la loi : M_ch(<r) = r² q/G, avec 𝒱'(q) = G M*(<r)/r² et 𝒱'(p) = 2p[(1 − p/a0)^(−1/2) − 1], a0 = 3493.
  - Résolution par bisection, exacte à 1,5e-13. Les limites sont retrouvées : q → √(a0 g_b) et q → a0.
  - M_ch/M* vaut 0,08 à 1 kpc, 0,53 à 10 kpc et 1,14 à 20 kpc pour 2e11. C'est cohérent avec le 1137.
- Troncature de Jacobi monotone : r_J³ = m(<r_J) R³ / [M_h(<R)(3 − dlnM_h/dlnR)], et r_t = min(r_t, r_J) à chaque pas.
- La masse liée (étoiles + charge) sert au frottement.
- À l'entrée, 17 % des étoiles sont hors de r_J(R0) et sont perdues dehors. Le 1137 perdait ~20 %.

**Conditions initiales et intégration.**
- R0 uniforme sur 80–200 kpc, vitesse tangentielle 0,5 V_c(R0), orientations aléatoires. L'orientation est sans effet dans un hôte sphérique statique sans interaction entre satellites.
- Tous les satellites partent à t = 0 ; une variante les fait entrer sur 0–3 Gyr.
- Intégrateur KDK, dt = 1e-4 kpc/(km/s) ≈ 0,1 Myr, durée 6 Gyr.
- Mêmes conditions initiales pour tous les F d'un même tirage. 24 tirages par jeu ; deux jeux indépendants (graines 1 et 2).

**Mesures** (masse stellaire, normalisée par f_ex M* = 1,05e12) :
- **f_A** (définition du protocole) : étoiles arrachées pendant que R < 20 kpc, plus étoiles encore liées à la fin si R < 20 kpc.
- **f_B** (proche de la mesure N-corps du 1137) : chaque parcelle arrachée est pondérée par la fraction du temps que son orbite (E, L) passe à r < 20 kpc.
- **f_C** : masse stellaire encore liée au premier passage sous 20 kpc.

**Contrôles.**
- Avec F = 0, l'énergie se conserve à < 1e-6 sur 6 Gyr, y compris pour des orbites qui descendent à 0,3 kpc (`check_energy.py`).
- Aucun dépôt avec F = 0 : les péricentres initiaux valent ≈ 0,4 R0, soit 32–78 kpc.
- Avec dt × 2, les résultats sont identiques à 0,001 près.

### Résultats (moyenne ± écart-type sur 24 tirages ; [16–84 %])

| F | f_A (graine 1) | f_A (graine 2) | f_B | f_C | satellites arrivés < 20 kpc (sur 13) |
|---|---|---|---|---|---|
| 0 | 0 | — | 0 | 0 | 0 |
| **1** | **0,167 ± 0,081** [0,10 ; 0,25] | 0,172 ± 0,094 | 0,142 | 0,205 | 2,5 |
| **1,5** | **0,321 ± 0,065** | 0,313 ± 0,080 | 0,288 | 0,338 | 4,5 |
| **2** | **0,407 ± 0,040** | 0,401 ± 0,034 | 0,365 | 0,418 | 6,1 |
| **3** | **0,491 ± 0,025** | 0,497 ± 0,032 | 0,451 | 0,497 | 8,5 |
| 4 | 0,530 | | 0,491 | | 10,2 |
| 5 | 0,552 | | 0,512 | | 11,3 |
| 7 | 0,582 | | 0,548 | | 13,0 |

**Saturation.** f_dep plafonne à ≈ 0,58 même quand les 13 satellites arrivent. Il y a deux raisons :
- 17 % des étoiles sont perdues à l'entrée ;
- environ 25 % sont épluchées entre 20 et 80 kpc pendant la descente.

**Variantes** (f_A pour F = 1 / 1,5 / 2 / 3) :

| Variante | F = 1 | F = 1,5 | F = 2 | F = 3 |
|---|---|---|---|---|
| lnΛ = 2 constant | 0,158 | 0,299 | 0,388 | 0,450 |
| lnΛ = 3 constant | 0,299 | 0,395 | 0,450 | 0,521 |
| entrée étalée sur 0–3 Gyr | 0,088 | 0,202 | 0,313 | 0,439 |
| v_t = 0,3 V_c | 0,235 | 0,392 | 0,448 | 0,525 |
| satellites sans charge | 0,044 | 0,127 | 0,205 | 0,347 |

- F et lnΛ sont dégénérés : lnΛ = 3 avec F = 1 équivaut à lnΛ = 2 avec F = 1,5. Le lnΛ variable vaut en pratique ≈ 2.
- La charge de la loi alourdit les satellites et double ou triple le dépôt à F donné.

## Q3 — Traduction en pente de la charge

On convertit la masse déposée M_dep = f_A × 1,05e12 en pente β de deux façons.

**(i) Calibration linéaire du 1137** : β = 0,97 − 0,10 × f/0,225. Entre crochets, la plage obtenue en prenant pour référence f = 0,15 ou f = 0,30.

**(ii) Arrêt du frottement** :
- r_c est fixé par M_ch,NFW(<r_c) = M_dep ;
- on prend un profil coreNFW (Read+16, n = 1 : M = M_NFW tanh(r/r_c)) ;
- on ajuste un gNFW sur 3–100 kpc, avec r_s fixé.

Sans cœur, ce gNFW donne β = 1,00. Le témoin N-corps du 1137 donnait 0,97.

| F | f_A | M_dep | β linéaire | r_c (kpc) | β avec cœur |
|---|---|---|---|---|---|
| 1 | 0,167 | 1,75e11 | 0,90 [0,86 ; 0,91] | 8,9 | 0,85 |
| 1,5 | 0,321 | 3,37e11 | 0,83 [0,76 ; 0,86] | 12,4 | 0,74 |
| 2 | 0,407 | 4,27e11 | 0,79 [0,70 ; 0,83] | 14,0 | 0,70 |
| 3 | 0,491 | 5,16e11 | 0,75 [0,64 ; 0,81] | 15,4 | 0,66 |
| 7 (saturé) | 0,582 | 6,11e11 | 0,71 [0,58 ; 0,78] | 16,8 | 0,63 |

**Pire cas favorable avec F ≤ 2** (lnΛ = 3, F = 2) : β ≈ 0,68 (cœur) à 0,77 (linéaire).

**Recoupement à F = 1.** L'argument d'arrêt du frottement donne β = 0,85–0,87 (f_A ou f_B). C'est exactement le résultat N-corps du 1137 (0,865 ± 0,02). Les deux traductions sont donc cohérentes au point de calibration.

**Ce qu'il faut pour atteindre β = 0,5.**
- La calibration linéaire demande f ≈ 1,06, soit M_dep ≈ 1,1e12.
- L'arrêt du frottement demande r_c ≈ 23 kpc, soit M_dep ≈ 1,13e12.
- Les deux dépassent f_ex M* = 1,05e12, et dépassent encore plus ce qui entre lié (0,87e12) ou le plafond de dépôt (0,61e12).

**Mise en garde : les deux traductions sont optimistes.** Dans le 1137, β ne suivait pas f_dep d'une réalisation à l'autre : 0,846 pour f = 0,15 et 0,886 pour f = 0,30. De plus, f_ex = 0,9 donnait le même β. Le chauffage y saturait déjà, alors que l'hypothèse Δβ ∝ M_dep ne sature pas.

## Verdicts

- **C1 — OUI.**
  - F = 1 donne f_A = 0,17 ± 0,08 (deux jeux de 24 tirages : 0,167 et 0,172) et f_B = 0,14, contre 0,15–0,30 pour le 1137. L'accord est meilleur qu'un facteur 2.
  - Ce résultat est sensible au calendrier d'entrée (0,09 pour une entrée sur 0–3 Gyr, encore dans le facteur 2 de 0,15) et à l'excentricité (0,24 pour v_t = 0,3).
  - Le modèle semi-analytique est donc utilisable, avec une incertitude d'environ un facteur 1,5 sur f_dep à F donné.
- **C2 — PARTIEL au mieux, et seulement à F = 2.**
  - F = 2 donne β ≈ 0,70 (cœur) – 0,79 (linéaire) ; le meilleur cas des variantes est 0,68.
  - Ces valeurs sont sous 0,84, donc PARTIEL, mais au-dessus de 0,67 : pas OUI.
  - F = 1,5 donne 0,74–0,83 (PARTIEL de justesse).
  - Pour la valeur la plus probable selon Q1 (F ≈ 1,2), on a β ≈ 0,80–0,88 : entre PARTIEL et NON.
  - Ces chiffres sont des bornes optimistes (voir la mise en garde de Q3).
- **C3 — Aucun F n'atteint β = 0,5. Ce n'est pas physiquement plausible.**
  - β = 0,5 demande M_dep ≈ 1,1e12 M☉ sous 20 kpc, c'est-à-dire plus que toute la masse stellaire accrétée.
  - f_dep sature à 0,58 même avec F = 7 : β_min ≈ 0,63 (cœur) – 0,71 (linéaire).
  - Même la borne OUI (β ≤ 0,67) demande F ≈ 3 avec la traduction la plus optimiste. C'est hors de la fourchette plausible (≤ 2 ; Q1 ≈ 1–1,5).
  - Le facteur limitant n'est pas la force du frottement mais le budget de masse : seuls ~0,6 f_ex M* peuvent arriver sous 20 kpc, à cause de l'épluchage de marée.

**Conclusion V.** Un sillage auto-gravitant renforce au plus modestement le frottement (F ≈ 1–1,5, au plus 2). Même F = 2 ne fait passer la pente de la charge que de ~0,87 à ~0,70–0,79. La valeur observée de 0,50 ± 0,10 est hors d'atteinte, quel que soit F, parce que la masse stellaire accrétée est trop faible. La piste « frottement plus fort » ne ferme pas l'écart du cœur des amas.
