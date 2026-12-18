# 1206 — E : RAR SPARC avec la fonction des rotors

Code : e1206.py. Coupes : Q ≤ 2, Inc ≥ 30°, errV/V < 0,1 → 147 galaxies, 2696 points (McGaugh et al. 2016 : 153 galaxies, 2693 points). Unités : a en 1,2e-10 m/s².

Fonction : W_t construite à partir de F(y) = ½y² + G(y), G(y) = 1/27 − (1/9 + y²)^{3/2} + |y|³ (traité v062b) ; elle redonne exactement le tableau de la note de l'auteur (1205).

## Résultats
| mode | modèle | −ln L | paramètres | σ_int (dex) | AIC |
|---|---|---|---|---|---|
| A (Υ fixés) | H1 | −1668,91 | a_rot = 0,887 (1,06e-10) | 0,1227 | −3333,8 |
| A | H2 | −1670,16 | a_rot = 0,933, η = 1,031 | 0,1227 | −3334,3 |
| A | M | −1664,37 | a0 = 0,975 (1,17e-10) | 0,1231 | −3324,7 |
| A | S | −1665,65 | a0 = 0,950 | 0,1229 | −3327,3 |
| B (Υ marginalisés) | H1 | −2961,89 | a_rot = 0,728 (0,87e-10) | 0,0556 | −5919,8 |
| B | H2 | −2978,17 | a_rot = 0,875, η = 1,181 | 0,0543 | −5950,3 |
| B | M | −2962,23 | a0 = 0,763 (0,92e-10) | 0,0552 | −5920,5 |
| B | S | −2947,13 | a0 = 0,770 | 0,0560 | −5890,3 |

Résidus médians (mode A) par tranche de log10(g_bar/a0) : H1 entre −0,024 et +0,006 dex de −1,75 à +1,75 ; seule la tranche −2,25 (11 points) dépasse (+0,066, aussi +0,051 pour M).

## Critères
- **C1 : OUI.** En A, H1 est meilleur que M (Δ ln L = +4,5) et S (+3,3). En B, H1 égale M (−0,3) et bat S (+14,8).
- **C2 : OUI en A** (1,06e-10, −12 %) ; **limite en B** (0,87e-10, −27 %), mais M se déplace de même (0,92e-10) : c'est l'effet des a priori sur Υ, commun à toutes les fonctions. Valeur publiée pour M : 1,20 ± 0,02 (stat) ± 0,24 (syst) × 10⁻¹⁰.
- **C3 : OUI en A** (η = 1,03) ; **en B, η = 1,18 est préféré** (2Δ ln L = 32,6). η et l'échelle globale de Υ sont dégénérés à fort champ : η = 1,18 équivaut à multiplier les Υ par 0,85 (−0,07 dex), dans l'incertitude systématique de Υ[3.6] (~0,1 dex). Ce n'est pas une mesure de G/η indépendante des populations stellaires.
- **C4 : OUI** (|résidu| ≤ 0,024 dex sauf la tranche de 11 points, commune à tous les modèles).

## Lecture
La fonction des rotors ajuste SPARC au moins aussi bien que les meilleures fonctions empiriques, mieux que la fonction simple quand les Υ sont libres. La forme de la transition (au-dessus de McGaugh de quelques pour cent, note de l'auteur) n'est pas défavorisée par les données. Limites : distances et inclinaisons fixées ; vraisemblance gaussienne en log.
