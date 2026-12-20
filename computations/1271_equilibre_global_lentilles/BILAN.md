# 1271 — BILAN : équilibre global à masse et énergie fixées, courbe plate et lentilles KiDS

20 décembre 2026. E : collocation (solve_bvp) avec continuation en température, branche à deux départs (chaud et froid). V : minimisation directe et convexe de J_T en masse cumulée, Newton amorti, sans tir ni collocation ; E/ jamais lu par V.

## Verdict

**COMPATIBLE, à la limite [C].** Avec la masse qu'exige la loi au rebroussement (f = 1, R = r_ta) et à 3 eV, les profils de lentille KiDS-1000 admettent un excès d'énergie e ≤ 0,053 V_f² (Δχ² ≤ +4 face à la loi sans bord), soit seulement la borne basse du budget de chaleur de 1268 (0,05–0,18). À 2,5 eV, la fenêtre s'élargit à e ≤ 0,080 [N, V]. Une charge un peu plus chaude que 0,053 V_f² ferait basculer en « Tension ».

## Résultats

1. **Reproduction de la note de l'auteur** (V_f = 200 km/s, R = 1 Mpc, M = 30 M_b, E = 1,5 M_bV_f², 3 eV) [C] : t = 0,17705835 (E) / 0,17705818 (V) / 0,17705818 (note) ; r_f = 131,177 kpc ; M_c/M = 0,363951 ; V_c(300 kpc) = 139,1 km/s ; E_min = −2,754698 ; excès 0,14182 ; excès pour r_f = 300 kpc : 0,01116. Écarts ≤ 10⁻⁶ relatif entre E et V.

2. **Résultats analytiques** (consigne « analytique d'abord ») :
   - **Borne de la courbe [D]** : V_c ≤ V_loi pour r ≤ R, et V_c(R)² = G[M_b(<R) + M]/R exactement. L'effet de masse est donc pur au bord : à R = 1 Mpc, une courbe à 0,9 V_loi jusqu'à 1 Mpc est impossible dès f ≲ 0,81, quelle que soit l'énergie.
   - **Régime entièrement condensé [D]** : pour f = 1 et T ≤ T\*, où ρ_sat(T\*) = ρ_froid(R), l'équilibre est exactement le profil froid, et e = [ζ(5/2)/2ζ(3/2)] t d_s L³/M. Pour V_f = 200 km/s, 3 eV, r_ta : e\* = 0,0107 (E et V, confirmé numériquement à 5 chiffres). k_BT\* ne dépend pas de V_f (0,64 mK à 3 eV) et e\* ∝ V_f⁻² m^{−8/3} [Ca].
   - **Bord froid quand f < 1 [Ca]** : r_e ≈ f R en régime profond (1276 kpc calculé contre 1271 prédit pour f = 0,5).

3. **Cas réalistes** [C] — seuils e₉₀ (V_c ≥ 0,9 V_loi jusqu'au rayon indiqué), E / V :

| V_f, mc², R, f | jusqu'à 300 kpc | jusqu'à 1 Mpc |
|---|---|---|
| 200, 3 eV, r_ta, 1 | 0,130 (V) ; états E identiques | 0,058 (V) ; E : 0,945 V_loi à e = 0,05 |
| 200, 3 eV, r_ta, 0,5 | 0,0866 / 0,086 | 0,0170 / 0,0165 |
| 200, 3 eV, 1 Mpc, 1 | 0,235 / 0,234 | 0,150 / 0,150 |
| 200, 3 eV, 1 Mpc, 0,5 | 0,0975 / 0,097 | aucun / aucun (borne : 0,711) |
| 200, 2,5 eV, r_ta, 1 | 0,185 / 0,184 | 0,0874 / 0,087 |
| 120, 3 eV, r_ta, 1 | 0,197 / 0,196 | 0,105 / 0,105 |

   Le critère « 0,9 V_loi jusqu'à 300 kpc » équivaut à r_f ≳ 240 kpc dans tous les cas [N]. Le rapport de 0,877 à 500 kpc revenant à 1,000 à 1 Mpc (R = 1 Mpc, f = 1, e = 0,18) n'est pas une erreur : la borne exacte impose V_c(R) = V_loi(R).

4. **Lentilles KiDS-1000** (Brouwer et al. 2021, 4 tranches, 52 points, covariance complète ; f = 1, r_ta, 3 eV) [C] :

| e | χ² E (M_b fixés) | χ² V (M_b fixés) | χ² V (M_b libres) |
|---|---|---|---|
| loi sans bord | 140,48 | 140,93 | — |
| 0,003–0,01 (régime froid exact) | 135,07 | 134,90 | 134,80 |
| 0,02 | 134,84 | 134,67 | 134,57 |
| 0,05 | 142,00 | 141,84 | 141,74 |
| 0,10 | 252,47 | 252,25 | 250,83 |
| 0,18 | 572,50 | 573,25 | 565,57 |

   Seuil Δχ² ≤ +4 : e ≤ 0,0526–0,0531 selon la référence (V, grille fine). Les M_b ne bougent pas de plus de 0,01 dex tant que e ≤ 0,065. Mécanisme : le χ² monte quand r_f passe sous ~1 Mpc et que l'enveloppe thermique, sous la loi, envahit les rayons 0,4–1,4 Mpc. À e ≤ 0,04, la troncature à r_ta améliore l'ajustement (Δχ² ≈ −6) [N].

## Points à signaler

- **Référence de la loi sans bord** : 140,48 (E) et 140,93 (V) contre 141,6 dans le dossier 1269. L'écart n'est pas expliqué ; il déplace le seuil de 0,0526 à 0,0531, sans changer le verdict.
- **Fragilité du critère** : la fenêtre [0,050 ; 0,053] dépend de la deuxième décimale de la borne basse du budget de 1268. Citer la valeur seuil e ≤ 0,053 plutôt que le seul mot « Compatible ».
- **Normalisation** : e est rapporté au V_f² propre de chaque tranche, alors que le budget 0,05–0,18 vient de la Voie lactée [O].
- **Continuation de E** : trous de branche (par exemple t ∈ (0,0649 ; 0,0703) à 2,5 eV) et quelques états à tolérance non atteinte (ok = False), sans effet sur les valeurs, confirmées par V.
- Non calculé : les lois d'extinction r_f ∝ (E_c − E)^{1/2}, M_c ∝ (E_c − E)^{5/2} de la note [O].

## Conséquence pour la théorie

La courbe reste plate jusqu'aux lentilles si la charge n'a reçu que le bas du budget de chaleur de mise en place. La lentille faible devient la mesure de cette chaleur : e ≤ 0,053 V_f² à 3 eV, e ≤ 0,080 V_f² à 2,5 eV. À reporter dans la v28 (section 4, « Un condensat demande une charge froide » ; section 7, « Lentilles faibles »).
