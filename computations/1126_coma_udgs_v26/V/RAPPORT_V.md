# Dossier 1126 — Rapport du vérificateur V (aveugle, E/ non lu)

Les scripts et les sorties sont dans `V/` :
- `model.py` : constantes, 𝒰1, 𝒱', NFW, Sérsic–Prugniel–Simien, loi, problème propre, Jeans.
- `tests.py` → `tests_out.txt`.
- `c1_state.py` → `c1_out.txt`.
- `c1_sens.py` → `c1_sens_out.txt`.
- `c234.py` → `c234_out.txt`.
- `extra.py` → `extra_out.txt`.

Tout tourne avec `python3 -I`, numpy et scipy.

## Conventions et approximations (choix de V)
- **Constantes** : G = 4,30091e-6 ; a0 = 3493 (km/s)²/kpc ; σ* = 248 km/s ; K_u = 6,1e12 (V_∞ = 16,48 km/s, vérifié) ; h = 0,7 ; ρ_crit = 136,0 M☉/kpc³ ; ρ̄_c = 0,26 ρ_crit.
- **Coma** : NFW avec c = 4. On obtient R200 = 2063, 2251 et 2599 kpc pour M200 = 1,0, 1,3 et 2,0e15.
  - La charge de l'amas vaut ρ_amas = f_c ρ_NFW(R), avec f_c = Ω_c/Ω_m = 0,839 (comme en 1124).
  - g_ext est le champ total du NFW, GM(R)/R².
  - γ = dlnM/dlnR.
- **Baryons** : M_b = (M/L)·L, sans gaz. Sérsic déprojeté par Prugniel–Simien, avec p = 1 − 0,6097/n + 0,05463/n² et b_n exact (Γ⁻¹). La masse est normalisée exactement : M(r) = M_b P(n(3−p), b x^{1/n}). Contrôles : masse projetée à 1e-4 près, R_e projeté à +0,25 %, profil projeté à ≤ 0,024 dex du Sérsic entre 0,05 et 4 R_e.
- **Loi** : q_s est obtenu en inversant 𝒱'(q_s) = g_b. On utilise une table, raffinée par Newton, avec une erreur de 2e-13. ρ_s = (2q/r + q')/4πG est **analytique**, avec q' = g_b'/𝒱''(q). Une dérivée numérique bruitait le problème propre.
- **Rayon de Jacobi** : M_s(r_J)/r_J³ = (3 − γ)M_Coma(R)/R³, avec M_s = M_b + r²q_s/G (charge de la loi, non tronquée).
- **Problème propre** (méthode de 1124 V) :
  - grille en ln r de 1e-4 R_e à r_J, 3000 points ; u(r_J) = 0, Neumann au centre ;
  - Δ_s = 𝒰1(q_s)/4πG − (ρ_s + ρ_amas)σ*² + 12,6 ρ̄_c σ*² ;
  - la plus basse valeur propre λ (norme ∫4πr²(π²/4)u²) est obtenue par bissection sur le compte de Sturm–Sylvester des pivots LDLᵀ de A − λB ;
  - convergence : λ stable à 1e-5 près pour N = 1500 à 6000 et r_min = 1e-3 à 1e-5 R_e ;
  - la diagonalisation directe de B^{-1/2}AB^{-1/2} est mal conditionnée au centre. Je l'ai abandonnée.
- **Marge** : k_thr est le facteur sur M_b (R_e et n fixés, r_J recalculé) qui annule λ. k_thr < 1 signifie un membre polarisé, avec une marge de 1 − k_thr en masse.
- **Jeans** : sphérique, β constant. On a ρσ_r² = r^{-2β}∫_r^∞ r'^{2β} ρ g dr', puis la projection Σσ²_los = 2∫(1 − βR²/r²)ρσ_r² dz, pondérée par la lumière dans l'ouverture circulaire (R_e, ou 0,5 R_e si `central=1`).
  - Contrôle viriel : ∫ρ(σ_r² + 2σ_t²) = ∫ρ g r à 7e-5 près.
  - Contrôle de l'ouverture infinie : σ² = W/3M à 1e-3 près.
  - Contrôle de résolution : N = 1500 → 3000, écart < 0,001 km/s.
- **Modèles cinématiques** :
  - `pol` : loi isolée, g = g_b + q_s, non tronquée ;
  - `pol_trunc` : idem, avec la masse de charge gelée au-delà de r_J ;
  - (a) : charge de la loi tronquée à r_J, gelée en place. Dans l'ouverture, c'est le même champ que `pol_trunc` ;
  - (b) : M_c(r) → M_c(min(2r, r_J)) ;
  - `newt` : baryons seuls.
- **Erreur de M/L** : σ_pred est recalculé à M/L ± 1σ, et la demi-différence est ajoutée en quadrature à l'erreur observée. r_J est recalculé, l'état est gardé.
- **C4, approximation de V** :
  - La loi est prise **algébrique vectorielle** : 𝒱'(|q_tot|) q̂_tot = g_b r̂ + g_ext ẑ. Le champ interne radial est q_int,r = ⟨Q(|w|) w_r/|w|⟩_μ − ⟨q_0 μ⟩ ; le second terme est nul. Ici w = g_b r̂ + g_ext ẑ, Q = 𝒱'⁻¹, q_0 = Q(g_ext), et la moyenne porte sur μ = cos(r̂, ẑ) uniforme, par quadrature de Gauss–Legendre à 64 points.
  - **Approximation de moyenne sphérique** : la composante radiale du champ interne est moyennée sur les directions. Je n'ai pas résolu d'équation de champ, la contrainte de rotationnel est ignorée et la symétrie sphérique est imposée pour Jeans.
  - Dans la limite g_b ≪ g_ext, cette moyenne donne g_b[(2/3)q_0/g_ext + (1/3)Q'(g_ext)].
  - Variante « parallèle » (g_b ∥ g_ext, 1D) : q_int = Q(g_b + g_ext) − Q(g_ext). Elle donne un effet plus fort.
- g_ext/a0 à d_mean (M200 = 1,3e15), dans l'ordre de la table : 0,30 ; 0,36 ; 0,67 ; 0,67 ; 0,66 ; 0,70 ; 0,78 ; 0,86 ; 0,50 ; 0,74 ; 0,50.

## C1 — État des membres
**Référence (M200 = 1,3e15, d_mean) : 11/11 polarisées.** λ est en unités de ρ̄_c σ*².

| UDG | M_b (M☉) | R (kpc) | ρ_amas/ρ̄_c | r_J (kpc) | r_J/R_e | M_c(r_J) | V_c(r_J) | λ | k_thr |
|---|---|---|---|---|---|---|---|---|---|
| DF44 | 3,90e8 | 2336 | 154 | 49,4 | 10,5 | 2,76e10 | 49,4 | −33 776 | 0,128 |
| DFX1 | 2,47e8 | 1995 | 232 | 37,5 | 10,4 | 1,67e10 | 44,1 | −32 771 | 0,187 |
| J125848.94 | 5,02e7 | 1129 | 938 | 14,6 | 9,75 | 2,93e9 | 29,6 | −8 797 | 0,754 |
| J125904.06 | 6,36e7 | 1139 | 920 | 15,7 | 11,2 | 3,53e9 | 31,4 | −20 565 | 0,566 |
| J125904.20 | 6,49e7 | 1154 | 891 | 15,9 | 9,94 | 3,63e9 | 31,6 | −17 007 | 0,602 |
| J125929.89 | 1,37e8 | 1088 | 1022 | 18,2 | 6,28 | 6,00e9 | 38,1 | −23 512 | 0,433 |
| J125937.23 | 5,80e7 | 960 | 1361 | 13,1 | 7,29 | 2,81e9 | 30,6 | −8 435 | 0,794 |
| J130005.40 | 5,99e7 | 868 | 1707 | 12,2 | 6,78 | 2,67e9 | 31,0 | −7 811 | 0,813 |
| J130026.26 | 1,33e8 | 1505 | 471 | 24,3 | 6,58 | 7,95e9 | 37,8 | −13 254 | 0,430 |
| J130028.34 | 5,61e7 | 1024 | 1176 | 13,8 | 6,56 | 2,91e9 | 30,4 | −3 892 | 0,875 |
| J130038.63 | 6,15e7 | 1501 | 474 | 20,0 | 10,5 | 4,45e9 | 31,1 | −10 613 | 0,605 |

λ est dominé par le pic central de ρ_s (∝ r^{−(1+p)/2}). Le signe est robuste, mais la grandeur de λ n'est pas une bonne mesure de marge. **La marge lisible est k_thr.**

**Sensibilité** (nombre de polarisées sur 11) :

| | M200 = 1,0e15 | 1,3e15 | 2,0e15 |
|---|---|---|---|
| d_mean | 11 | 11 | 11 |
| d projetée | 7 | 7 | 7 |

- En distance projetée, les non polarisables sont toujours J125848.94, J125937.23, J130005.40 et J130028.34 (k_thr de 1,07 à 2,0). Le seuil est en r_J/R_e ≈ 5 à 6.
- La masse de Coma ne déplace que les marges : à 2e15 et d_mean, J130028.34 a k_thr = 0,950.
- **M/L à −1σ** (référence) : J130028.34 devient non polarisable (k_thr = 0,875, alors que −1σ correspond à un facteur 0,85). En d projetée, J125904.06 bascule à −1σ et J125848.94 à +1σ.
- **Pénalité** 25,1 / 12,6 / 6,3 et **f_c** (Ω_m = 0,30–0,32, ou même f_c = 0) : aucun changement. La charge de l'amas qui traverse le membre et la pénalité ne pèsent pas ici. Le tri est fixé par le gain de la charge propre (ρ_s) face au coût de gradient sur r_J.

## C2 / C3 — Dispersions et accord
Référence : M200 = 1,3e15, d_mean ; σ en km/s ; l'erreur indiquée est celle propagée de M/L.

| UDG | ouv. | σ_obs | loi β=0 | (a) β=0 | (b) β=0 | Newton β=0 | loi+EFE moy. β=0 | loi+EFE ∥ β=0 | loi β=0,5 | (b) β=0,5 | EFE moy. β=0,5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| DF44 | R_e | 33±3 | 25,4 | 25,4 | 42,1 | 6,9 | 10,2 | 8,6 | 27,6 | 45,2 | 10,9 |
| DFX1 | 0,5R_e | 30±7 | 22,8 | 22,8 | 39,1 | 6,4 | 9,2 | 7,9 | 27,8 | 46,6 | 11,1 |
| J125848.94 | R_e | 18±13 | 15,1±0,5 | 15,1 | 24,9 | 4,4 | 5,7 | 5,0 | 16,5 | 26,7 | 6,1 |
| J125904.06 | R_e | 25±7 | 16,4±1,2 | 16,4 | 27,1 | 5,1 | 6,7 | 5,8 | 17,8 | 29,1 | 7,2 |
| J125904.20 | R_e | 17±10 | 15,7±0,3 | 15,7 | 25,4 | 4,8 | 6,3 | 5,5 | 17,1 | 27,3 | 6,7 |
| J125929.89 | R_e | 21±7 | 19,0±1,1 | 19,0 | 31,0 | 5,2 | 6,7 | 5,9 | 20,7 | 33,3 | 7,1 |
| J125937.23 | R_e | 22±8 | 15,0±0,3 | 15,0 | 23,9 | 4,3 | 5,5 | 4,9 | 16,2 | 25,6 | 5,8 |
| J130005.40 | R_e | 37±6 | 15,7±0,6 | 15,7 | 25,9 | 4,3 | 5,5 | 4,8 | 17,1 | 27,8 | 5,9 |
| J130026.26 | 0,5R_e | 19±5 | 19,1±0,3 | 19,1 | 32,7 | 4,6 | 6,3 | 5,5 | 23,1 | 38,9 | 7,5 |
| J130028.34 | R_e | 23±7 | 15,0±0,6 | 15,0 | 24,4 | 3,9 | 5,0 | 4,4 | 16,4 | 26,2 | 5,3 |
| J130038.63 | 0,5R_e | 27±5 | 15,8±0,3 | 15,8 | 27,0 | 4,4 | 6,0 | 5,2 | 19,2 | 32,1 | 7,1 |

**χ² sur 11 UDG** (erreurs observées + M/L ; entre parenthèses, erreurs observées seules) ; n1σ / n2σ :

| configuration | état prédit, NP→(a), β=0 | état prédit, NP→(b), β=0 | état prédit, NP→(a), β=0,5 | état prédit, NP→(b), β=0,5 |
|---|---|---|---|---|
| **1,3e15, d_mean (réf.)** | **28,67 (28,88) ; 5 / 8** | 28,67 (identique : 11 POL) | 19,71 (19,91) ; 7 / 10 | 19,71 |
| 1,0e15, d_mean | 28,67 ; 5 / 8 | 28,67 | 19,71 | 19,71 |
| 2,0e15, d_mean | 28,67 ; 5 / 8 | 28,67 | 19,71 | 19,71 |
| 1,0e15, d proj. | 28,79 ; 5 / 8 | 18,80 ; 6 / 8 | 19,91 | 11,61 ; 7 / 11 |
| 1,3e15, d proj. | 28,84 ; 5 / 8 | 19,00 ; 6 / 8 | 19,98 | 11,81 ; 7 / 11 |
| 2,0e15, d proj. | 28,93 ; 5 / 8 | 19,40 ; 6 / 8 | 20,12 | 12,20 ; 7 / 10 |

Modèles uniformes (référence) :

| | β = 0 | β = 0,5 |
|---|---|---|
| tout loi (= tout (a), = loi tronquée) | 28,67 ; 5 / 8 | 19,71 ; 7 / 10 |
| tout (b) | 24,78 ; 6 / 9 | 46,21 ; 4 / 8 |
| Newton (baryons seuls) | 173,2 ; 0 / 2 | 164,9 ; 0 / 2 |
| loi + EFE (moyenne angulaire) | 142,2 ; 1 / 2 | 131,9 ; 1 / 3 |
| loi + EFE (parallèle) | 157,1 ; 0 / 2 | 147,6 ; 1 / 2 |

**Écarts normalisés de la loi (β = 0, référence)** :

| UDG | écart |
|---|---|
| DF44 | −2,55 |
| DFX1 | −1,04 |
| J125848.94 | −0,22 |
| J125904.06 | −1,21 |
| J125904.20 | −0,13 |
| J125929.89 | −0,28 |
| J125937.23 | −0,88 |
| J130005.40 | −3,53 |
| J130026.26 | +0,01 |
| J130028.34 | −1,13 |
| J130038.63 | −2,23 |

- **Biais systématique** : la loi sous-prédit presque partout. Le rapport moyen pondéré σ_obs/σ_pred vaut 1,42 à β = 0 et 1,26 à β = 0,5. Le facteur d'échelle optimal est 1,36 à β = 0.
- **Un objet pèse lourd** : J130005.40 (37 ± 6) apporte 12,5 des 28,7. Sans lui, χ² = 16,3 à β = 0 et 8,9 à β = 0,5 (erreurs observées seules).
- L'erreur de M/L change peu (≤ 0,2 sur χ²), car M/L n'entre qu'en puissance ≈ 1/4 dans σ et vaut 0 pour DF44 et DFX1.

**Verdicts par critère**
- **C1 : 11/11 polarisées à la référence.** Le résultat est stable en M200 (11/11 pour 1,0 à 2,0e15). Il est sensible à la distance : **7/11 en distance projetée**. J130028.34 est au bord : k_thr = 0,875, et il bascule à M/L − 1σ.
- **C2 (β = 0, état prédit) : χ² = 28,7 → PARTIEL** (20,4 < 28,7 ≤ 40). Le résultat est identique pour M200 = 1,0, 1,3 et 2,0e15. En d projetée, on obtient 28,8–28,9 avec la variante (a), donc PARTIEL, et 18,8–19,4 avec la variante (b), qui franchirait le seuil OUI. Avec β = 0,5 (rapporté) : χ² = 19,7, juste sous le seuil OUI.
- **C3 : 5 UDG à 1σ, 8 à 2σ** (référence, β = 0). À β = 0,5 : 7 et 10.
- **C4 : oui, l'effet de champ extérieur dégrade fortement l'accord.** χ² passe de 28,7 à 142 (moyenne angulaire) ou 157 (parallèle) à β = 0. Les σ prédites tombent à 1,3–1,5 fois le newtonien, car g_ext = 0,3–0,86 a0 ≫ g_b(R_e) ~ 0,01 a0. La lecture « soutien commun » est exclue par les données, quelle que soit l'approximation, et la lecture retenue en 1124 (pas d'EFE) est la seule viable.

## Problèmes de protocole et de données
1. **La variante (a) est cinématiquement identique à l'état polarisé dans l'ouverture.** r_J vaut 6 à 11 R_e, et la charge gelée en place a le même profil que la loi. L'écart sur σ est < 0,05 km/s. Seule (b) distingue les états. C1 n'a donc aucun levier observationnel si (a) est la bonne description du non-polarisable. Les « bornes » du protocole ne sont pas symétriques : (a) se confond avec la prédiction centrale.
2. **La variante (b)** est une borne haute de la dispersion (×1,6–1,7). Elle n'améliore χ² que parce que la loi est biaisée vers le bas : tout-(b) donne 24,8 à β = 0, mais 46 à β = 0,5. L'amélioration en d projetée (19,0) vient donc d'un biais et ne valide pas le modèle.
3. **d_mean contre d projetée.** C'est la seule sensibilité qui change l'état (4 UDG). d_mean − d décroît régulièrement de 680 à 527 kpc avec d (cohérent avec une moyenne d'Einasto). Le choix de d_mean pour la référence est raisonnable, mais il cache la population la plus proche du centre.
4. **Définition de r_J.** La masse du membre inclut la charge de la loi non tronquée, et γ = dlnM/dlnR (convention de 1124 V). Pour la variante (b), j'ai gardé le r_J de la loi.
5. **λ est dominé par le pic central intégrable de ρ_s.** Ce pic ne change pas le signe, mais il rend λ inutilisable comme marge. Il faut rapporter k_thr. Le remplacement Δ → A = Δ + q²/8πG ne change λ que de 1 %.
6. **Données (extraction ar5iv non contrôlée)** :
   - (i) **J130005.40+275333.0** : σ = 37 ± 6 pour M_b = 6e7 M☉ (le plus petit d de la table, 188 kpc). C'est l'écart dominant (−3,5σ). La valeur est à vérifier sur le PDF : coquille possible, ou système non relaxé.
   - (ii) **J130026.26 et J130038.63** ont des M/L_R très bas (0,37 ± 0,02 et 0,41 ± 0,03), avec des erreurs 5 à 10 fois plus petites que les autres. Ce sont aussi, avec DFX1, les trois `central=1`. Il faut vérifier qu'il n'y a pas de décalage de colonne.
   - (iii) DF44 et DFX1 ont ML_err = 0 : pas d'erreur de M/L propagée sur les deux objets les plus contraignants.
   - (iv) Les bandes sont mélangées (I pour DF44 et DFX1, R pour les autres). Ce n'est pas un problème si M/L suit la même bande.
   - (v) J125848.94 (18 ± 13) n'apporte presque aucune contrainte.
   - (vi) Le gaz est négligé (protocole).
7. **Conventions non fixées par le protocole et choisies par V** : h = 0,7 (R200) ; f_c = 0,839 pour ρ_amas (sans effet sur C1, vérifié) ; ouverture circulaire ; β constant jusqu'au centre.

## Résumé
- **C1** : 11/11 polarisées (référence), 7/11 en distance projetée.
- **C2** : χ² = 28,7 à β = 0 → **PARTIEL** (19,7 à β = 0,5).
- **C3** : 5 UDG à 1σ, 8 à 2σ.
- **C4** : l'EFE dégrade fortement l'accord (χ² ≈ 140–160).
- **Verdict (C2) : PARTIEL.** La loi sous-prédit d'environ 25 % en moyenne (facteur optimal 1,36 sur σ). J130005.40 porte à lui seul 12,5 de χ².

## Rerun after data correction
Correction du coordinateur (11 déc., après lecture de la table A&A) :
- Les dagues de J130026.26 et J130038.63 portent sur n (n = 1 supposé), pas sur σ. Leurs σ sont des dispersions effectives (ouverture R_e), donc `central=0`. Seul DFX1 garde une σ centrale (0,5 R_e).
- J130005.40 (37 ± 6, M/L 0,73 ± 0,11) et les M/L bas des deux galaxies à n = 1 sont **confirmés**. Les points 6(i) et 6(ii) ci-dessus sont donc levés comme soupçons d'extraction : J130005.40 reste l'écart dominant, mais c'est une donnée réelle.

Tous les scripts ont été relancés sur le fichier corrigé (`c1_out.txt`, `c1_sens_out.txt`, `c234_out.txt`, `extra_out.txt`). Les sorties précédentes sont conservées sous `*_v1.txt`.

**C1 : inchangé** (l'ouverture n'entre pas dans la sélection ; sorties identiques au bit près). 11/11 polarisées à la référence et pour 1,0–2,0e15 en d_mean ; 7/11 en distance projetée (mêmes quatre non polarisables) ; J130028.34 bascule à M/L − 1σ.

**σ prédites modifiées** (référence, ouverture R_e au lieu de 0,5 R_e) :

| UDG | σ_obs | loi β=0 | (b) β=0 | EFE moy. β=0 | loi β=0,5 | (b) β=0,5 | EFE moy. β=0,5 |
|---|---|---|---|---|---|---|---|
| J130026.26 | 19±5 | 19,0 (avant 19,1) | 31,5 (32,7) | 6,1 (6,3) | 20,7 (23,1) | 33,9 (38,9) | 6,6 (7,5) |
| J130038.63 | 27±5 | 15,8 (15,8) | 26,0 (27,0) | 5,8 (6,0) | 17,2 (19,2) | 28,0 (32,1) | 6,2 (7,1) |

Les autres σ sont inchangées.

**χ² sur 11 UDG** (erreurs observées + M/L ; entre parenthèses, erreurs observées seules) ; n1σ / n2σ :

| configuration | état prédit, NP→(a), β=0 | état prédit, NP→(b), β=0 | état prédit, NP→(a), β=0,5 | état prédit, NP→(b), β=0,5 |
|---|---|---|---|---|
| **1,3e15, d_mean (réf.)** | **28,69 (28,90) ; 5 / 8** | 28,69 (11 POL) | 20,55 (20,75) ; 7 / 10 | 20,55 |
| 1,0e15, d_mean | 28,69 ; 5 / 8 | 28,69 | 20,55 ; 7 / 10 | 20,55 |
| 2,0e15, d_mean | 28,69 ; 5 / 8 | 28,69 | 20,55 ; 7 / 10 | 20,55 |
| 1,0e15, d proj. | 28,81 ; 5 / 8 | 18,82 ; 6 / 8 | 20,75 ; 7 / 10 | 12,45 ; 7 / 11 |
| 1,3e15, d proj. | 28,85 ; 5 / 8 | 19,02 ; 6 / 8 | 20,81 ; 7 / 10 | 12,64 ; 7 / 11 |
| 2,0e15, d proj. | 28,95 ; 5 / 8 | 19,42 ; 6 / 8 | 20,96 ; 7 / 10 | 13,03 ; 7 / 10 |

Modèles uniformes (référence) :

| | β = 0 | β = 0,5 |
|---|---|---|
| tout loi (= tout (a)) | 28,69 ; 5 / 8 | 20,55 ; 7 / 10 |
| tout (b) | 23,54 ; 6 / 9 | 38,40 ; 5 / 8 |
| Newton (baryons seuls) | 173,5 ; 0 / 2 | 166,8 ; 0 / 2 |
| loi + EFE (moyenne angulaire) | 142,7 ; 1 / 2 | 134,3 ; 1 / 3 |
| loi + EFE (parallèle) | 157,5 ; 0 / 2 | 149,8 ; 1 / 2 |

Écarts normalisés de la loi (β = 0) : J130026.26 +0,01 ; J130038.63 −2,24 ; les autres sont inchangés. Le facteur d'échelle optimal sur σ vaut 1,36 à β = 0 et 1,23 à β = 0,5. Sans J130005.40, χ² = 16,3 à β = 0 et 9,8 à β = 0,5 (erreurs observées seules).

**Verdicts après correction**
- **C1** : 11/11 polarisées (référence), 7/11 en distance projetée. Inchangé.
- **C2 (β = 0) : χ² = 28,7 → PARTIEL.** Inchangé à 0,02 près. À β = 0,5 (rapporté), χ² = 20,55 : juste **au-dessus** du seuil OUI (20,4), alors qu'il était juste en dessous (19,7) avant correction.
- **C3** : 5 à 1σ, 8 à 2σ (β = 0) ; 7 et 10 à β = 0,5. Inchangé.
- **C4** : l'EFE dégrade toujours fortement l'accord (χ² = 143 en moyenne angulaire, 157 en parallèle, à β = 0).
- **Verdict (C2) : PARTIEL**, inchangé.
