# Dossier 807 — Rapport du vérificateur V (dérivation indépendante)

Le 1er décembre 2026. J'ai travaillé uniquement dans `807_separation_map/V/` et je n'ai rien lu dans `E/`.
Fichiers : `map807.py` (calcul complet), `calib.py` (choix de ΔP_pol), `results_V.txt` (sortie brute), `points_V.npz`, `plane_gb_pc_807V.png` (figure).

## 1. ΔP_pol dérivé de la loi, et calibration

La loi donne g_D = g − g_N = B·D(y). J'ai essayé deux définitions.
- **(a)** ΔP_pol = ∫₀^{g_b} g_D dg_N, en prenant g_b = g_N.
- **(b)** ∫₀^{g} g_D dg_T.

Seule (a) passe la calibration. (b) donne des rapports compris entre 0,84 et 0,99, ce qui est rejeté.

La forme fermée de (a) est :
ΔP_pol = 2B² [ ((1+9y²)^{3/2} − 1)/27 − y³ − D²/2 ], avec g_N(y) = g_b.
Elle s'écrit aussi 2B²[G(y) − D²/2], où G = ∫D dy. L'écart entre cette forme fermée et une quadrature numérique est inférieur à 1e-8. E_eff(1; g_b, g_c*) vaut 0 à la précision machine.

| g_b/a0 | attendu | V | écart |
|---|---|---|---|
| 1e-3 | 0,177 | 0,1773 | +0,19 % |
| 0,01 | 0,284 | 0,2842 | +0,07 % |
| 0,1 | 0,430 | 0,4295 | −0,12 % |
| 1 | 0,614 | 0,6140 | +0,01 % |
| 10 | 0,854 | 0,8543 | +0,03 % |
| 100 | 0,979 | 0,9793 | +0,03 % |

Contrôle analytique en régime MOND profond. On a g_D² = a0 g_N, donc ΔP = (2/3) g_D³/a0, d'où g_c*/g_D → √(4g_D/3a0). Le rapport converge bien vers cette limite quand g_b → 0.

## 2. Données

- **Galaxies.** Les 175 galaxies SPARC sont toutes prises, sans coupure sur Q (une variante Q < 3 est donnée à titre d'information). Le MRT a 19 champs, L = champ 8 × 1e9 Lsun et M* = 0,5 L. M200 est obtenu en inversant Moster 2013 numériquement, et c vient de Dutton–Macciò 200c. ρ_crit est calculé avec H0 = 67,4.
- **Amas.** Les 12 amas X-COP donnent 24 points. Les masses utilisées sont les M_HSE.

### Résultats

- **G1.** Aux points R_last, g_b/a0 va de 7e-3 à 1,08 et p_c/a0 de 0,046 à 1,0. y va de 1,05 à 10,7, avec une médiane de 2,10.
- **Galaxies au-dessus du seuil.** Les 175 galaxies ont y > 1 en G1. À κ = 0 et sous la convention masse enclose, aucune galaxie n'est sous le seuil g_c*.
- **Amas.** g_b/a0 va de 0,034 à 0,100 et p_c/a0 de 0,21 à 0,45. y va de 2,26 à 5,11 ; aucun amas n'a y < 1.

## 3. Critères

### S1 — ambiguïté de définition, déterminante pour le verdict

Le texte du protocole déclare une galaxie incompatible s'il existe un amas A tel que g_b(G) ≥ g_b(A) et p_c(G) ≥ p_c(A).

Pour une règle « souple ⇔ p_c < F(g_b) » avec F non décroissante, l'obstruction logique est différente. Elle demande g_b(G) **≤** g_b(A) et p_c(G) ≥ p_c(A), car on aurait alors F(g_bG) ≤ F(g_bA) ≤ p_c(A) ≤ p_c(G).

Avec l'inégalité du texte (≥), aucune contradiction n'apparaît : F peut monter entre g_b(A) et g_b(G). Je donne donc les deux computations.
- **S1-texte** applique le protocole à la lettre.
- **S1-logique** est hors protocole et déclaré comme tel.

Pour S1-logique, j'ai vérifié que la borne est atteinte simultanément. La règle F(g) = min{p_c(A) : g_b(A) ≥ g} est non décroissante, fige les 24 points d'amas et rend souples toutes les galaxies compatibles en même temps.

| Configuration | S1-texte | S1-logique (hors protocole) | S2 (bords à 0,2k dex) | S2 (bords décalés de 0,1 dex, info) |
|---|---|---|---|---|
| G1, principal | **115** | **160** | 154 | 158 |
| G2 | 66 | 101 | 111 | 123 |
| C2-G1 | 157 | 172 | 170 | 171 |
| C2-G2 | 114 | 157 | 158 | 161 |

**Galaxies incompatibles en S1-logique G1 (15) :** NGC0801, NGC2841, NGC3992, NGC5033, NGC5055, NGC5907, NGC6674, UGC02487, UGC02885, UGC02953, UGC03205, UGC05253, UGC06787, UGC09133, UGCA281. Ce sont des spirales massives : à g_b comparable à celui des amas, leur p_c dépasse celui des amas.

**Les 60 incompatibles en S1-texte** sont presque tous à g_b > g_b des amas, c'est-à-dire à droite du nuage d'amas sur la figure. Dans la logique monotone, ce sont des faux incompatibles.

**Sous-échantillon Q < 3 (163 galaxies, information) :** 107 en S1-texte et 149 en S1-logique.

### S3 — famille naturelle p_c < k·g_c*

- k_min = 10,71 (atteint par UGC02487) et k_max = 2,259 (atteint par A2319 en R200).
- **Non séparable**, puisque k_min > k_max.
- À k = k_max, 102 galaxies sur 175 sont sauvées (58,3 %). En G2, ce n'est que 24,6 % (k_min = 36,4). En C2, c'est 92,0 % (k_min = 5,69).

### C2 — champ local (information)

Cette convention est nettement plus favorable : S1-texte donne 157 en G1 et S1-logique 172. 83 galaxies ont y > 1 en C2-G1.

### σ — information, sans critère

- Les galaxies ont σ = V_max,NFW/√2 entre 29 et 508 km/s, avec une médiane de 63 km/s. Le maximum est UGC02487.
- Les amas ont σ = √(G M200/2R200) entre 877 et 1183 km/s.
- **σ sépare complètement les deux populations**, avec un écart d'un facteur de 1,7 au minimum. Aucune galaxie n'a σ supérieur au σ minimal des amas.
- L'« état cinétique » sépare donc là où (g_b, p_c) n'est que partiel ou marginal.

## 4. Verdict (G1, convention principale, seuils inchangés)

- **Selon le texte du protocole : N_sep = 115, soit PARTIEL** (88 < 115 < 158).
- Selon la lecture logique, hors protocole : N_sep = 160, soit SÉPARABLES, mais de 2 objets seulement au-dessus du seuil de 158. Ce verdict n'est pas robuste :
  - G2 donne 101 (PARTIEL) ;
  - S2 donne 154 (PARTIEL), ou 158 si l'on décale les bords des tranches ;
  - S3 échoue, avec 58 % des galaxies sauvées ;
  - seule C2 rendrait le résultat confortable.

**En synthèse.** Une règle locale monotone en (g_b, p_c) peut tout juste séparer les deux populations aux points R_last. Elle exige pour cela une frontière F fortement non naturelle : un creux sous les amas à g_b ≈ 0,03–0,1 a0, puis une montée jusqu'à p_c ≈ a0. Elle échoue dès qu'on prend le point le plus contraignant du disque (G2). La famille naturelle k·g_c* ne sépare pas. σ sépare nettement.

**Recommandation : arbitrer l'inégalité de S1 avant de conclure.** Si le texte (≥) est maintenu, le verdict est PARTIEL. S'il est corrigé (≤), le verdict est SÉPARABLES de justesse, et ce point devra être déclaré hors protocole.

## 5. Choix déclarés et ambiguïtés

1. **ΔP_pol.** J'ai retenu ∫₀^{g_b} g_D dg_N, en prenant g_b = g_N. C'est la seule définition qui passe la calibration.
2. **S1.** Le sens de l'inégalité est discuté en §3. Le verdict officiel suit le texte.
3. **V_bar².** J'ai utilisé V_bar² = Vg|Vg| + 0,5 Vd|Vd| + 0,7 Vb|Vb|. Une galaxie a g_b ≤ 0 sur un point intérieur ; ce point est exclu de G2. Aucune galaxie n'a g_b ≤ 0 à R_last.
4. **Masses.**
   - M200 de Moster et de Dutton–Macciò est interprété comme M200c.
   - ρ_crit est pris à z = 0.
   - Le fond ρ̄ est négligé, comme le prévoit le protocole.
   - G = 6,6743e-11, Msun = 1,98892e30 kg, kpc = 3,0857e19 m.
5. **Amas.** M_HSE est utilisé, et non M_tot. f_* vaut 0,012 en R500 et 0,010 en R200. σ des amas est calculé avec M_HSE200 et R200 tirés du fichier.
6. **σ des galaxies.** J'ai pris le V_max du NFW total, sans facteur f_c, avec x_max = 2,1626. Avec f_c, σ serait plus bas d'un facteur √0,84, ce qui ne change pas la séparation.
7. **Tranches S2.** Leurs bords sont aux multiples de 0,2 en log10(g_b/a0). Le décalage de 0,1 dex n'est donné qu'à titre d'information.
8. **Figure.** Elle a été faite avec matplotlib, que j'ai utilisé seulement pour le tracé ; tous les computations sont en numpy/scipy.
