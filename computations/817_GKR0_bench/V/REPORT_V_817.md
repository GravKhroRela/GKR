# Dossier 817 : rapport du vérificateur indépendant (V)

Rédigé le 2 décembre 2026. V n'a lu aucun dossier E (ni `817_GKR0_bench/E/`, ni aucun autre). Seule spécification suivie : `PROTOCOL_817.md`, à la lettre.

**Sources lues par V.**
- Rapports et scripts V de 799, 801, 813, 816. Les dossiers 771 et 788 ne sont pas sur disque : pour eux, V a raisonné depuis l'article (`787_article/article/le_temps_qui_pese_article.tex`).
- Données non fiables :
  - SPARC (MRT et rotmod) ;
  - `gastaldello07_table4.csv` et `xcop_eckert19.csv` ;
  - Di Teodoro 2023 dans la 2ᵉ extraction de 812 (`diteodoro23_ar5iv_2nd_extraction.csv`, colonnes logMs_dec, logMgas, logMh, logc) ;
  - Brouwer 2021, Fig-3 (4 tranches et covariance).

**Exécution.** `python3 -I -B`, numpy 2.5.3, scipy 1.18.1, rien dans /tmp.

| Fichier (dans `817_GKR0_bench/V/`) | Contenu |
|---|---|
| `base817.py` | constantes du protocole, loi (formes stables), ΔP_pol fermée, critère f, NFW, Dutton–Macciò, Moster, balayage de tenue (couverture, R_eq) |
| `s0_controles.py` → `.out` | ΔP fermée = forme du protocole = quadrature ; g_c*/g_D |
| `sB_fit.py` → `sB_fit_Ud0.5.out`, `sB_fit_Ud0.6.out`, `fits_Ud*.npz` | ajustements NFW des 175 galaxies |
| `sB_robustness.py` → `sB_robustness.out`, `sB_res.npy` ; `sB_convergence.py` → `.out` | B : principal, V1, V2, V3, informations |
| `sC_super.py` → `.out` | C |
| `sD_groups_clusters.py` → `.out` ; `sD2_analytique.py` → `.out` | D, et contrôle numérique de D2 |
| `sE_kids.py` → `.out`, `relation_E.npz` | relation M200(M_b) et KiDS |
| `sF_cosmo.py` → `.out` | F |
| `sI_info.py`, `sI_degeneracy.py`, `sI_scan_lw.py` → `.out` | informations (sans effet sur le verdict) |

**Conventions communes.**
- Constantes du protocole. ρ_crit (H0 = 67,4) = 8,533×10⁻²⁷ kg/m³, et σ_w(100 pc) = 5,966×10⁵ Pa·m.
- Critère : f(R) = [ΔP_pol(g_b) − g_b p_c]/4πG − 2σ_w/R, avec p_c = G M_c(<R)/R² ; si p_c > g_D, f = −∞ (échec).
- ΔP_pol est pris sous la forme du protocole, réécrite sans compensation. Elle concorde avec la forme du protocole à 7×10⁻¹³ près et avec la quadrature ∫₀^{g_b} g_D dg′ à 5×10⁻¹² près. g_c*/g_D vaut 0,6687 / 0,6730 / 0,6877 / 0,7406 / 0,8898 / 0,9841 pour g_b/a0 = 10⁻³ … 100, ce qui redonne 816.
- Halo de condensat : M_NFW jusqu'à 3R200 (tout le halo, f_c = 1), puis M_NFW(3R200) + (4π/3)(R³ − 27R200³)δΩ_cρ_crit.
- Grille de 4000 points logarithmiques, R_eq raffiné par bissection. Contrôle à 16 000 points : f_cov et R_eq médian inchangés.

**Interprétations déclarées.** Le protocole ne les fixe pas ; ce ne sont pas des écarts.
1. **Bornes de l'ajustement.** log c est borné à [−0,5 ; 2,5], borne jamais atteinte. Cinq galaxies (CamB, NGC4389, PGC51017, UGC02455, UGC07577 ; aucune de Q = 1) butent sur log M200 = 8.
2. **Variante V1.** c = c_DM(M200), valeur moyenne, sans ajustement.
3. **Halos de C.** log M_h de la table 3 est lu comme M200 (200ρ_crit, H0 = 67,4).
4. **Relation de E.**
   - « Régression de la médiane » est lue comme une régression quantile à 0,5 (moindres écarts absolus, solution exacte par programmation linéaire).
   - log M_b désigne M_b,last, la seule masse baryonique définie en B.
   - Le choix M_b total = 0,5 L[3.6] + 1,33 M_HI est donné en information.
5. **Domaine en R pour E et F.** Le protocole ne le précise pas. V prend [3R_M ; 30R200], comme en C, et pose R_eq = 0 si rien ne tient.
6. **KiDS.**
   - Rayons et masses sont pris tels quels (unités h70), halos à H0 = 67,4.
   - K = 4G M☉/pc² = 5,5767×10⁻¹³ avec les constantes du protocole (801 : 5,5795×10⁻¹³, soit 0,05 %).
7. **Variante 1,5M\* de F.** Le halo est la relation de E évaluée en M_b = 1,5M*.

---

## A. Trous noirs et système solaire (analytique)

**Méthode.** Inventaire des termes de GKR-0, comparé aux ingrédients des résultats 771 et 788 tels que l'article les énonce, puis borne numérique (`sI_info.out`, partie 4).

**(i) κ = 0 : retrait de v_μ.**
- v_μ n'entre que par L_v = −(c²λ_C²/2)κλ(u)|(∂ + iv)Ψ|² + termes propres.
- Ce couplage est nul :
  - en phase figée (λ = 0) ;
  - et, en phase souple, pour un écoulement à un seul flot (u = v_s), car la force du ressort est −(κ/2)∇[λ|u − v_s|²].
- κ n'agit donc que pour un condensat **à flots multiples en phase souple** (halo virialisé ; énergie de protection (3/2)κλρσ²).
- Ni l'un ni l'autre des résultats cités n'en dépend :
  - **771** : γ = β = 1, ξ = 0, α₁ = −4α et α₂ = 0 viennent du seul bloc khronométrique, avec β = 0 et λ_kh = α/(1 − 2α). Le « pas de plateau » vient du double filtrage de l'Étage II ; ni Ψ ni v_μ n'y entrent ;
  - **788** : le raccord du trou noir statique repose sur le bloc khronométrique, la raideur Λ_soft du lissage (phase souple), et le couplage L_TΨ avec un écoulement **à un seul flot** (chute libre radiale, condensat statique au-delà du rayon sonique) en phase figée. Dans les deux cas, κλ|…|² est nul.
- Retirer v_μ supprime 3 degrés de liberté (9 → 6) et la paire de seconde classe (π_v⊥, C_v). Cela ne touche pas les secteurs utilisés.

**(ii) Correction de Gauss (P_vac = λq, −D·q ≥ 0).**
- Là où λ = 1, la contrainte est identique à celle de l'article. Là où λ = 0, P_vac = 0 et l'on retrouve la Relativité Générale avec une poussière froide.
- Le système solaire est donc inchangé dans les deux phases :
  - **figé** : Relativité Générale exacte, γ = β = 1, sans Étage II ;
  - **souple** : calcul de 771 inchangé.
- La seule différence est la couche de bord de 801 (6 à 12 % de déficit sur δ ≈ 2√(Rℓ_w)), qui n'existe qu'à proximité d'une paroi. Pour ℓ_w = 100 pc et une paroi à R ≳ 30 kpc, δ ≈ 3,5 à 5 kpc : le Soleil, à 8 kpc, en est hors.
- Autour d'un trou noir, la paroi la plus proche est à l'échelle galactique, donc 788 n'est pas touché.

**(iii) ΔL_self = +(1/8πG)λ²|g_c|².**
- Il ne contient que Φ_c (champ propre du condensat) et λ.
- Il s'annule en phase figée (λ = 0), donc dans les amas et autour de M87* figé.
- Il ne modifie que l'équation de Ψ (auto-gravité, voir 816 A3).
- Sa contribution à T_μν est d'ordre |g_c|²/8πG ~ (Φ_c/c²)·ρ_c c², c'est-à-dire d'ordre v²/c² relativement à ρ_c c².
- En phase souple près d'un trou noir, g_c est le champ du **condensat seul** : il est négligeable devant Λ_soft ≈ 1,57 Pa, qui fixe r_eq.

**(iv) Borne numérique (ρ_c ≤ 0,01 M☉/pc³ = 6,77×10⁻²² kg/m³ ; sphère uniforme, majorant).**

| | r | g_c (m/s²) | g_c/g_☉ | \|Φ_c\|/c² | \|g_c\|²/8πG en unités de ρ_c c² | accélération induite via T_μν |
|---|---|---|---|---|---|---|
| Terre | 1 UA | 2,8×10⁻²⁰ | 4,8×10⁻¹⁸ | 2,4×10⁻²⁶ | 7,9×10⁻²⁷ | 2,2×10⁻⁴⁶ m/s² |
| Saturne | 9,58 UA | 2,7×10⁻¹⁹ | 4,2×10⁻¹⁵ | 2,2×10⁻²⁴ | 7,2×10⁻²⁵ | 2,0×10⁻⁴³ m/s² |
| Neptune | 30,1 UA | 8,5×10⁻¹⁹ | 1,3×10⁻¹³ | 2,1×10⁻²³ | 7,1×10⁻²⁴ | 6,1×10⁻⁴² m/s² |

Il y a deux niveaux de borne.
- **Effet direct** (énergie de ΔL_self comme source de la métrique) : ≤ 2×10⁻⁴³ m/s² à Saturne, soit ~10⁻³⁹ g_☉.
- **Borne la plus large** : même si ΔL_self redistribuait tout le condensat local, son champ ne dépasserait pas son champ newtonien complet, 2,7×10⁻¹⁹ m/s² à Saturne. C'est 10 fois moins que le résidu de l'Étage II déjà publié (3×10⁻¹⁸ m/s²) et très en deçà des bornes de Cassini et des éphémérides.
- **Échelle de temps.** L'auto-gravité de la poussière à 0,01 M☉/pc³ agit sur 1/√(Gρ_c) ≈ 150 Ma, et à des échelles de Jeans bien supérieures au système solaire. Comme Ψ ne ressent pas le Soleil en phase souple (816 A3-ii), aucune accrétion locale n'est induite.

**Verdict A : SATISFAIT, statut D** (conditionnel à 771 et 788, non relus sur disque, et à 801 et 816 A3). Cela vaut dans les deux phases.

---

## B. Les 175 galaxies de SPARC

**Méthode.**
- Ajustement de V_obs par V² = V_bar² + V²_NFW, en minimisant χ² + [(log c − log c_DM)/0,11]², sur une grille de 0,02 dex × 0,01 dex raffinée par L-BFGS-B.
- Pour R ≥ R_last, g_b = G M_b,last/R², qui vaut V_bar²/R en R_last. La branche « données » sous R_last n'intervient pas, puisque le domaine exploré commence en R_last.
- Domaine exploré : R ∈ [R_last ; 30R200], avec ℓ_w = 100 pc et δ = 1.

**Analytique d'abord.**
- En MOND profond, avec x = R/R_M, la condition f > 0 s'écrit μ(R) ≡ M_c(<R)/M_b < (2/3)x − τx³, où τ = 0,02531 ℓ_w/R_M.
- Le maximum est **μ_max = (4/9)x\***, atteint en x\* = √(2/9τ). À ℓ_w = 100 pc :
  - R_M = 1 kpc (M_b ≈ 10⁹) : μ_max ≈ 4,2 (R ≈ 9 kpc) ;
  - R_M = 15 kpc (M_b ≈ 2×10¹¹) : μ_max ≈ 16 (R ≈ 540 kpc).
- **Dégénérescence en R_last.** Si la courbe suit la loi, le halo ajusté reproduit la masse fantôme : p_c(R_last) ≈ g_D. Or le seuil vaut g_c* ≈ 0,67–0,74 g_D. Un halo ajusté échoue donc presque toujours en R_last ; la tenue ne peut venir que de l'extrapolation NFW au-delà de R_last, et elle est bridée par la tension pour les faibles R_M.
- Prédiction : f_cov bas, croissant avec la masse, et proche de 0,9 sans tension.
- Contrôle (`sI_degeneracy.out`) : en R_last, p_c/g_D a pour médiane 0,93 (Q = 1) contre un seuil médian de 0,68 ; seulement 21 % des galaxies Q = 1 ont p_c < g_c* en R_last.

**Résultats** (`sB_robustness.out`) :

| Cas | f_cov (175) | f_cov (Q = 1) | R_eq médian (couvertes) | Échecs : p_c > g_D partout / f ≤ 0 partout / mixtes |
|---|---|---|---|---|
| **Principal** (Υ_d = 0,5 ; halo ajusté ; 100 pc) | **66/175 = 0,377** | **30/99 = 0,303** | **53,9 kpc** (R_eq/R200 médian 1,09) | 6 / 33 / 70 |
| V1 : halo de Moster | 9/175 = 0,051 | 6/99 = 0,061 | 36,3 kpc | 8 / 51 / 107 |
| V2 : ℓ_w = 30 pc | 82/175 = 0,469 | 39/99 = 0,394 | 99,5 kpc | 6 / 21 / 66 |
| V3 : Υ_d = 0,6 (ajustement refait) | 79/175 = 0,451 | 39/99 = 0,394 | 63,9 kpc | 4 / 26 / 66 |
| info : δ = 10 | 0,377 | 0,303 | 53,9 kpc | — |
| info : sans tension (ℓ_w → 0) | 0,914 | 0,919 | 2,55 Mpc | — |

- Par tranche de masse (principal, Q = 1) :

| log M_b | 8,5–9,5 | 9,5–10,5 | 10,5–11 | 11–12 |
|---|---|---|---|---|
| f_cov | 0,04 | 0,19 | 0,45 | 0,68 |

- Les galaxies couvertes ont η médian 0,69, contre 0,17 pour les non couvertes. En R_last, elles ont g_obs/g_loi médian de 0,70 : **la couverture sélectionne les galaxies que la loi surestime**, ce qui affaiblit encore la cohérence (information).

**Verdict B : NON SATISFAIT.** f_cov = 0,377 sur les 175 galaxies et 0,303 sur Q = 1, contre un seuil de 0,9. Aucune variante n'approche 0,9.

Cause : en R_last, le halo ajusté porte p_c ≈ g_D > g_c* (dégénérescence halo / masse fantôme). Au-delà, la tension (ℓ_w = 100 pc) plafonne μ à (4/9)x*, ce qui condamne surtout les galaxies de faible masse.

---

## C. Super-spirales (Di Teodoro et al. 2023, table 3)

**Méthode.** M_b = 10^logMs_dec + 10^logMgas, ponctuel ; NFW (log M_h, log c) jusqu'à 3R200, puis le fond (δ = 1) ; R ∈ [3R_M ; 30R200], ℓ_w = 100 pc.

**Analytique.** On compare μ_halo(R\*) à μ_max = (4/9)x\*. Le rapport μ_halo(R\*)/μ_max est inférieur à 1 pour NGC0338 (0,68), NGC2599 (0,56), NGC2713 (0,45) et UGC02849 (0,96), et vaut 1,04 pour NGC2862. Ce sont exactement les objets qui tiennent numériquement (NGC2862 de justesse : marge 1,001). Les autres ont des rapports de 1,09 à 2,2.

**Résultats** (`sC_super.out`) :

| Objet | log M_b | log M200 | η | marge max | Tient | R_eq (kpc) |
|---|---|---|---|---|---|---|
| NGC0338 | 11,25 | 12,1 | 0,90 | 1,51 | oui | 730 |
| NGC1167 | 11,25 | 12,7 | 0,23 | 0,49 | non | – |
| NGC1324 | 11,24 | 12,6 | 0,28 | 0,57 | non | – |
| NGC2599 | 10,96 | 11,7 | 1,17 | 1,85 | oui | 470 |
| NGC2713 | 11,52 | 12,2 | 1,33 | 2,23 | oui | 1309 |
| NGC2862 | 11,33 | 12,4 | 0,55 | 1,001 | oui | 501 (R1 = 457) |
| NGC5440 | 11,28 | 12,6 | 0,30 | 0,62 | non | – |
| NGC5533 | 11,02 | 12,2 | 0,42 | 0,80 | non | – |
| NGC5635\* | 11,24 | 13,4 | 0,04 | 0,23 | non (p_c > g_D partout) | – |
| NGC5790 | 11,53 | 12,7 | 0,43 | 0,83 | non | – |
| UGC02849 | 11,26 | 12,3 | 0,59 | 1,08 | oui | 582 |
| UGC02885 | 11,30 | 12,5 | 0,40 | 0,77 | non | – |
| UGC08179 | 11,50 | 12,6 | 0,50 | 0,95 | non | – |
| UGC12591\* | 11,61 | 14,0 | 0,03 | 0,12 | non (p_c > g_D partout) | – |
| UGC12811 | 11,62 | 12,8 | 0,42 | 0,84 | non | – |

\* Décomposition jugée « extrêmement incertaine » par les auteurs.

- **5/15 tiennent**, et 5/13 hors NGC5635 et UGC12591.
- Information : 10/15 à ℓ_w = 30 pc ; 13/15 sans tension ; 10/15 avec log M200 abaissé de 1σ ; 12/15 avec −0,3 dex.
- UGC02885 tient avec le halo SPARC ajusté (B), mais pas avec celui de la table 3 (log M200 = 12,5 contre 12,59, et c = 7,9 contre 7,6) : le résultat est sensible au halo.

**Verdict C : NON SATISFAIT** (5/15 < 13). Cause : M_c(<R\*)/M_b dépasse μ_max ≈ 16 à 20 pour 10 objets, d'un facteur 1,09 à 2,2 (8 à 12 pour les deux objets douteux).

---

## D. Groupes et amas

**Méthode.** Modèles de 813 (groupes, μ = 0, sélection M_loi/M_D < 0,8, R ∈ [10 kpc ; r_D]) et de 816 (X-COP, gaz 0,15 M_NFW, condensat 0,85 M_NFW, R ∈ [10 kpc ; R200]), à ℓ_w = 100 pc.

**Résultats** (`sD_groups_clusters.out`).
- **Groupes : 14 sélectionnés** (NGC5129 et RGH80 exclus), **14/14 figés**, tous avec p_c > g_D partout. min p_c/g_D va de 1,43 à 2,93, et min p_c/g_c\* de 2,11 à 3,57, comme en 816.
- Les deux groupes exclus sont figés aussi. Sans tension, les 16 restent figés.
- **Amas : 12/12 figés**, avec p_c > g_D partout. min p_c/g_D va de 1,20 à 1,41.
- Analytique : il faudrait g_b < 0,0138 a0 pour tenir avec p_c/g_b = 5,67. Or g_b(R200) vaut de 0,038 à 0,052 a0.

**D2 (analytique, contrôlé numériquement dans `sD2_analytique.out`).**
1. Avec ΔL_self, on a E(q;1) = 4πG U₁(q + p_c) − (g_b + p_c)q − ½q² − ½p_c², d'après l'article (l. 145 et 294) et 816.
2. ∂E/∂q = g_N(q + p_c) − g_b, où g_N(P) est la composante newtonienne associée à la polarisation P, croissante en P.
3. Pour p_c > g_D(g_b), on a donc ∂E/∂q > 0 pour tout q ≥ 0. La positivité est active (q\* = 0), et :
   **E_eff(1) − E_eff(0) = 4πG U₁(p_c) − ½p_c² = ∫₀^{p_c}[g(P) − P]dP > 0**, puisque g(P) − P = g_N(P) > 0.
4. Cette quantité croît avec p_c. Sa valeur en p_c = g_D est g_b g_D − ΔP_pol > 0, car ΔP = ∫₀^{g_b} g_D < g_b g_D.
5. La minimisation directe sur q ≥ 0 redonne ces valeurs à toutes les décimales imprimées (g_b = 0,01 à 10 a0, p_c/g_D = 0,5 à 3).

Conséquence :
- la pression motrice sur la paroi, −[E_eff(1) − E_eff(0)], est **négative** (vers l'intérieur) en tout point où p_c > g_D, et la tension 2σ_w/R s'y ajoute ;
- d'après 799 (A1), l'énergie est linéaire en la position de la paroi : il n'y a ni barrière ni ancrage, le cliquet n'oppose rien à la translation, et la vitesse de recul est linéaire dans le biais, sans seuil ;
- **un domaine souple hérité, plongé dans un milieu où p_c > g_D partout, est donc reconquis**, quelle que soit son histoire. Il suffit de constater p_c > g_D, ce qui vaut pour 14/14 groupes et 12/12 amas.

Réserves (799) : dynamique de paroi mince, Π_c à Ṙ = 0, sans frottement sec.

**Verdict D : SATISFAIT** (14/14 et 12/12 figés ; D2 établi, statut D conditionnel à 799).

---

## E. Lentilles KiDS (Brouwer et al. 2021, fig. 3)

**Relation M200(M_b) obtenue** (régression de la médiane, SPARC Q = 1, N = 99, Υ_d = 0,5) :

> **log M200 = 5,3168 + 0,6179 log M_b,last** (M_b de 3×10⁸ à 3,6×10¹¹ M☉)

- Écart absolu médian : 0,27 dex. Résidus à 16 et 84 % : −0,33 / +0,44 dex. 49 points au-dessus de la droite, 48 au-dessous.
- Médianes par tranche (log M_b, médiane de log M200, valeur de la droite) :

| log M_b | 7,5–9 | 9–10 | 10–10,5 | 10,5–11 | 11–11,8 |
|---|---|---|---|---|---|
| médiane de log M200 | 10,97 | 11,18 | 11,50 | 11,98 | 12,40 |
| droite | 10,72 | 11,21 | 11,55 | 11,98 | 12,26 |

- Variantes (information) :
  - moindres carrés : 5,78 + 0,578 log M_b ;
  - Q = 1, 2 et 3 : 3,96 + 0,742 log M_b ;
  - M_b total (0,5 L + 1,33 M_HI) : 5,07 + 0,645 log M_b.
- η = M_b/(f_b M200) le long de la relation vaut 0,13 (10^9,5), 0,33 (10^10,56) et 0,50 (10^11).

**Chaîne de 801.**
- g = 4G·ESD_t/bias, avec la covariance complète (√diag C = erreur ; diag(bias_cov) = bias² à 10⁻⁴ près), N = 60.
- χ²_L = **257,39**, contre 257,6 pour 801-V : la chaîne est reproduite.

| Tranche log M* | log M200 (SPARC) | c | marge max | R_eq | log M200 (Moster) | marge max (Moster) |
|---|---|---|---|---|---|---|
| 9,40 | 11,195 | 10,1 | 0,701 | **0** | 11,180 | 0,711 |
| 10,45 | 11,844 | 8,67 | 0,740 | **0** | 11,883 | 0,709 |
| 10,70 | 11,999 | 8,36 | 0,788 | **0** | 12,304 | 0,541 |
| 10,90 | 12,122 | 8,13 | 0,907 | **0** | 12,778 | 0,381 |

- **Aucune tranche ne tient.** GKR-0 se réduit donc au figé, G(M_b + M_c)/R², à tous les R mesurés (35 kpc à 2,6 Mpc).

| Halo | χ²_L | χ²_GKR0 | **Δχ²** |
|---|---|---|---|
| **SPARC (principal)** | 257,39 | **749,07** | **+491,7** |
| Moster (variante) | 257,39 | 716,82 | +459,4 |
| SPARC, M_b total (info) | 257,39 | 700,92 | +443,5 |

- Par tranche (blocs diagonaux, information) : L donne 92,9 / 58,6 / 54,5 / 66,4 ; GKR-0 donne 132,1 / 174,7 / 229,9 / 298,9.

**Verdict E : NON SATISFAIT** (Δχ² = +491,7 > 10). Cause : la relation médiane SPARC donne μ trop grand pour la paroi à ℓ_w = 100 pc à toutes les masses KiDS (marge de 0,70 à 0,91). GKR-0 retombe alors sur un halo figé, déjà exclu en 801 (F : 631).

---

## F. Cosmologie

**Méthode.**
- Baldry 2012 converti à h = 0,674 : M* = 10^10,693, φ₁ = 3,535×10⁻³ Mpc⁻³, φ₂ = 7,052×10⁻⁴ Mpc⁻³, et dn/dlog M = ln10·e^{−x}[φ₁x^{α₁+1} + φ₂x^{α₂+1}].
- Intégration par trapèzes au pas de 0,025 dex sur [10⁸ ; 10^11,5].
- R_eq vient de la relation de E, avec c_DM, ℓ_w = 100 pc et R ∈ [3R_M ; 30R200].

**Résultats** (`sF_cosmo.out`) :

| Cas | δ = 1 | δ = 10 | Masses qui tiennent |
|---|---|---|---|
| **M_b = M\* (principal)** | **Q = 1,30×10⁻⁴ ; Δσ8/σ8 = 9,7×10⁻⁶** | Q = 1,27×10⁻⁴ | log M* ≥ 11,15 seulement (R_eq = 0,57 Mpc à 11,25 et 1,10 Mpc à 11,5) |
| M_b = 1,5M\* | Q = 6,8×10⁻⁴ ; Δσ8/σ8 = 5,1×10⁻⁵ | Q = 6,1×10⁻⁴ | log M* ≥ 10,975 |

- Convergence : au pas de 0,0125 dex, Q = 1,289×10⁻⁴ (écart de 0,9 %).
- **Fragilité (information)** : Q est entièrement porté par le seuil de tenue log M* ≈ 11,15 et par R_eq³ (≈ 1 Mpc). Une concordance à 15 % entre E et V est donc incertaine sur cette grandeur.
- Information : Q = 2,9×10⁻³ (ℓ_w = 30 pc), 0 (halo Moster), et **3,08 sans tension** (percolation).

**Verdict F : SATISFAIT** (Q = 1,3×10⁻⁴ < 0,1 ; Δσ8/σ8 = 9,7×10⁻⁶ ≤ 0,02). Il l'est **pour une mauvaise raison** : presque aucune galaxie ne tient, ce qui est l'échec de B, C et E.

---

## Informations (sans effet sur le verdict)

**Elliptiques et disques** (même M_b ; halo de Moster pour l'elliptique, relation SPARC pour le disque ; `sI_info.out`, partie 3) :

| log M_b | marge max, elliptique | marge max, disque | R_eq elliptique / disque |
|---|---|---|---|
| 9,0 – 10,5 | 0,63 – 0,71 | 0,70 – 0,74 | 0 / 0 |
| 11,0 | 0,30 | 0,90 | 0 / 0 |
| 11,25 | 0,20 | 1,09 | 0 / 567 kpc |
| 11,5 | 0,13 | 1,34 | 0 / 1095 kpc |

- La prédiction qualitative de l'idée directrice est bien présente : au-dessus de ~10^10,5, les elliptiques sont plus figées que les disques de même masse.
- Mais à ℓ_w = 100 pc, seuls les disques de log M_b ≥ 11,2 tiennent.

**Distribution de η = M_b,last/(f_b M200) sur SPARC** :

| Échantillon | médiane | 16 % / 84 % | η > 1 | η < 0,1 |
|---|---|---|---|---|
| 175 galaxies | 0,250 | 0,056 / 0,757 | 13 % | 27 % |
| Q = 1 | 0,238 | 0,057 / 0,648 | — | — |
| couvertes | 0,69 | — | — | — |
| non couvertes | 0,17 | — | — | — |

η croît avec la masse : médiane de 0,12 à 0,13 sous 10^9,5, et de 0,59 au-dessus de 10¹¹.

**Balayage en ℓ_w** (`sI_scan_lw.out`), pour orienter une correction :

| ℓ_w (pc) | B f_cov (175 / Q = 1) | C | E Δχ² | F Q (δ = 1) |
|---|---|---|---|---|
| 100 | 0,377 / 0,303 | 5/15 | +492 | 1,3×10⁻⁴ |
| 30 | 0,469 / 0,394 | 10/15 | +342 | 2,9×10⁻³ |
| 10 | 0,549 / 0,485 | 12/15 | +152 | 0,022 |
| 3 | 0,663 / 0,636 | 13/15 | +47 | 0,125 |
| 1 | 0,737 / 0,747 | 13/15 | +33 | 0,41 |
| 0,5 | 0,760 / 0,768 | 13/15 | +29 | 0,72 |
| → 0 | 0,914 / 0,919 | 13/15 | — | 3,08 |

**Aucune valeur de ℓ_w ne satisfait B, C, E et F à la fois** : B et E échouent encore à 0,5 pc, et F échoue dès ℓ_w ≲ 3 pc.

---

## Verdict global

| Partie | Verdict | Chiffres clés |
|---|---|---|
| **A** | **SATISFAIT** (D, conditionnel à 771, 788, 801, 816) | κ n'agit que pour un condensat à flots multiples en phase souple ; ΔL_self nul en phase figée et d'ordre v²/c² ; à Saturne, g_c ≤ 2,7×10⁻¹⁹ m/s² au plus large, effet direct via T_μν ~ 2×10⁻⁴³ m/s² |
| **B** | **NON SATISFAIT** | f_cov = 0,377 (66/175) et 0,303 (30/99, Q = 1) ; R_eq médian 53,9 kpc ; V1 0,051, V2 0,469, V3 0,451 ; sans tension 0,914 |
| **C** | **NON SATISFAIT** | 5/15 (5/13 hors NGC5635 et UGC12591) |
| **D** | **SATISFAIT** | 14/14 groupes et 12/12 amas figés (p_c > g_D partout) ; D2 démontré : E_eff(1) − E_eff(0) = ∫₀^{p_c} g_N dP > 0, recul sans ancrage (799) |
| **E** | **NON SATISFAIT** | relation log M200 = 5,317 + 0,618 log M_b ; aucune tranche ne tient ; χ²_L = 257,4, χ²_GKR0 = 749,1, Δχ² = +491,7 (Moster : +459,4) |
| **F** | **SATISFAIT** (par défaut de tenue) | Q = 1,30×10⁻⁴ (δ = 1), 1,27×10⁻⁴ (δ = 10) ; Δσ8/σ8 = 9,7×10⁻⁶ ; 1,5M* : Q = 6,8×10⁻⁴ |

### → BANC NON PASSÉ (B, C et E en échec)

**Parties en échec et causes.**
1. **B (SPARC).** Il y a deux causes cumulées.
   - **Dégénérescence halo / masse fantôme.** Pour une galaxie qui suit la loi, l'ajustement ΛCDM attribue au halo la masse fantôme elle-même : p_c(R_last) ≈ g_D (médiane 0,93 g_D en Q = 1), au-dessus du seuil g_c* ≈ 0,68 g_D. La tenue ne peut venir que de l'extrapolation NFW au-delà du dernier point.
   - **Tension à 100 pc.** Elle plafonne μ à (4/9)√(2/9τ) ∝ (R_M/ℓ_w)^{1/2} et condamne les galaxies naines (f_cov de 0,04 en Q = 1 entre 10^8,5 et 10^9,5).
2. **C (super-spirales).** Même mécanisme. Les halos de la table 3 donnent μ(R\*) supérieur à μ_max d'un facteur 1,09 à 2,2 pour 8 objets fiables sur 13.
3. **E (KiDS).** La relation médiane SPARC place les quatre tranches sous le seuil de tenue (marge 0,70 à 0,91). GKR-0 dégénère en halo figé partout, d'où Δχ² = +492.

**Correction ciblée proposée (non appliquée).**
- La cause première est que l'idée directrice mesure la quantité de condensat par un ajustement ΛCDM de la courbe de rotation. En phase souple, cette mesure est **dégénérée par construction** : le condensat fait partie de la masse fantôme, et toute répartition entre 0 et ρ_ph donne la même courbe.
- Un banc corrigé devrait donc :
  - tirer M_c(<R_last) d'une grandeur que la loi ne reproduit pas, par exemple les lentilles au-delà de la paroi ou une borne d'histoire de type η ;
  - ou laisser μ(R_last) libre entre 0 et la masse fantôme, et ne tester que la région R > R_last.
- Réduire ℓ_w ne suffit pas : B atteint au plus 0,76 à ℓ_w = 0,5 pc, et F échoue (Q ≥ 0,1) dès ℓ_w ≲ 3 pc. Le banc exige un mécanisme qui limite R_eq aux grandes distances (paroi qui tient près de la galaxie, mais pas au Mpc) **sans** relever le seuil près de R_last.
- Une piste à évaluer est la pression Π_c ≈ 0,97 ρ_cσ² du halo figé extérieur (799), absente du critère GKR-0.

**Concordance à vérifier avec E** : f_cov à ±3 galaxies (V : 66 et 30) ; R_eq médian à 10 % (V : 53,9 kpc) ; Q à 15 % (V : 1,30×10⁻⁴, grandeur fragile) ; χ² à 5 % (V : 257,4 et 749,1) ; verdicts.
