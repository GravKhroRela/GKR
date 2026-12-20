# 1270 — BILAN : la masse du boson fixée par l'abondance d'Affleck–Dine à M_UV = M_Pl,réd ?

20 décembre 2026. Protocole écrit avant calcul (PROTOCOLE.md). Vérificateur V indépendant, sans accès à E/ (rapport `V/V_1270.md`, scripts `V/v1270_*.py`, sorties `V/*_out.txt`). Calcul E : `E/e1270_ad.py` (grille), `E/e1270_controles.py`, `E/e1270_depart.py`, `E/e1270_charge_nette.py`, sorties `E/*_out.txt`, `E/grille.json`. Relecture E ci-dessous.

## Verdict
**Compatible, non dérivée [C].** À M_UV = M_Pl,réd, la masse prédite ne dépend presque pas de A ni de la phase initiale, mais elle suit le coefficient c_H du terme de masse induit par l'expansion :
mc² ≈ 3,0 eV × (c_H/10)^(−0,37 à −0,42) × (M_Pl,réd/M_UV)^(3/2) × (g_*/106,75)^(1/4).
Sur c_H ∈ [1, 10], la masse va d'environ 2 à 10 eV (facteur 4 à 5) : au-delà du facteur 2 du critère « dérivée ». La fenêtre observationnelle 2–3,4 eV correspond à **c_H ≈ 7–25** ; avec c_H = 10 posé, m = 2,1–3,6 eV (médiane 3,0–3,1 eV), et le critère « dérivée » serait rempli. L'abondance ne dérive donc pas m : elle la remplace par c_H, avec une dépendance faible.

## Comparaison E / V
| Grandeur | E | V | Retenu |
|---|---|---|---|
| ρ_c/s aujourd'hui | 0,4373 eV | 0,4373 eV (constantes PDG 2024 vérifiées en ligne) | **0,437 eV [C]** |
| K = n/s, c_H = 10, A = 0,1 / 0,3 / 1 (médianes) | 0,134 / 0,144 / 0,185 | 0,134 / 0,142 / 0,182 | **[C], écart ≤ 2 %** |
| K, c_H = 1, A = 0,1 / 0,3 / 1 | 0,053 / 0,055 / 0,071 | 0,057 / 0,059 / 0,077 | **[C] à 8 % près** (E part d'une solution de suivi approchée, V de la solution exacte : voir « Départ ») |
| m_préd, c_H = 10, toutes phases | 2,08–3,48 eV | 1,90–3,59 eV (2,26–3,45 hors 10 % de phases à couple nul) | **2,1–3,6 eV [C]** |
| m_préd, toute la grille | 2,08–10,2 eV | 1,90–9,49 eV | **≈ 2–10 eV [C]** |
| Exposant de c_H dans K | 0,415 (c_H 1–30, départ approché) | 0,37–0,38 (c_H 1–10, départ exact) | **0,37–0,42 [C]** |
| c_H pour la fenêtre 2–3,4 eV | 7,5–27 (A = 0,3) | 7–25 (selon A) | **≈ 7–25 [C]** |
| ε médian, c_H = 10, A = 0,1 / 0,3 / 1 | 0,19 / 0,20 / 0,06 | 0,20 / 0,18 / 0,07 | **[C], non monotone en A** |
| Charge nette seule | m ≥ 5,1 eV, médianes 15–140 eV | m ≥ 5,0 eV, jusqu'à 940 eV | **Échec [C]** |
| M_UV = M_Pl non réduite | m ÷ 11,22 | m ÷ 11,23 → 0,17–0,85 eV | **Échec [C]** |
| g_* = 228,75 | × 1,210 | × 1,21 | **m ∝ g_*^(1/4) [D, C]** |
| T_osc (3H = m) | 24,4 TeV (2,5 eV), 26,7 TeV (3 eV) | idem | **[C]** |

## Contrôles E
- **Neutralité de l'attracteur [D] (E = V).** En ère radiative, avec R = e^(−s/4) g(s), s = ln t, l'équation radiale devient g'' + [−1/16 − c_H/4] g + 10 g⁹ = 0 (unités de l'article), sans terme de frottement : une oscillation relative autour de la solution de suivi ne s'amortit pas. Solution de suivi exacte : R⁸ = (c_H + ¼)H²M⁶/10 (à m ≪ H près). V écrit l'équation linéarisée t²δ'' + (3/2)tδ' + 2c_H δ = 0 ; E trouve la fréquence ω² = 2c_H + ½ en variable s, même conclusion.
- **Départ.** E est parti de R⁸ = (c_H h² − 1)/10 avec la vitesse de suivi (sans le terme ¼) : la médiane de K varie de ±7 % avec h_i à c_H = 1 et de ±1,5 % à c_H = 10 (`E/depart_out.txt`). V montre que le départ exact converge à < 2 %, et qu'un départ littéral « R′ = 0 » fait varier m d'un facteur 2,7 (c_H = 1) à 1,3–1,5 (c_H = 10). L'amplitude réelle de cette oscillation est fixée par l'histoire d'avant l'ère radiative [O].
- **Convergence numérique** : rtol 1e-10 → 1e-12 : 2e-9 ; fin h = 1e-3 → 3e-4 : 1e-5 (E) ; V : intégrateurs LSODA, Radau, DOP853 et deux formulations, écarts ≤ 2e-3.
- **ρ a³** : la valeur instantanée oscille de O(h) ; E moyenne sur la fin (dispersion 1,2e-3 à h = 1e-3, 3,5e-4 à h = 3e-4) ; V moyenne sur une période (dérive ≤ 1,6e-5). Critère du protocole tenu en moyenne.
- **Indépendance vis-à-vis de m [D]** : m disparaît de l'équation adimensionnée (unités τ = mt, R* = (mM³)^(1/4)) ; n/s ∝ (M/M_Pl,réd)^(3/2) seulement, à départ exprimé en H/m.

## Corrections pour la v28 (annexe F)
1. La phrase « N_q ≃ 0,13–0,38 est l'efficacité de création de charge (charge par quantum) » est **fausse** (E = V). Dans n/s ≃ 0,38 N_q (M_UV/M_Pl,réd)^{3/2}, N_q est un **nombre de quanta** rapporté à m|Ψ_osc|², et le coefficient 0,38 suppose c_H ≈ 10 ; la charge nette par quantum est une autre grandeur, ε ≈ 0,06–0,25 en médiane.
2. T_osc ≃ 24–27 TeV pour 2,5–3 eV (et non 24–26).
3. « Aujourd'hui, les termes non quadratiques sont réduits de plus de 10¹⁸⁰ » : vrai pour |Ψ|¹⁰ (~10⁻²¹³), faux pour le terme A (~10⁻¹⁰⁷ en moyenne cosmique, ~10⁻⁹⁵ dans un halo). Écrire « d'au moins 10⁹⁰ ».
4. La masse volumique d'aujourd'hui exige que **tous les quanta** survivent, des deux signes de charge : la charge nette seule donnerait m ≥ 5 eV.

Proposition de texte (à soumettre à l'auteur) :
> Pour cet opérateur, n/s ne dépend pas de m : n/s ≃ 0,40 N_q (c_H/10)^{1/4} (M_UV/M_Pl,réd)^{3/2}, où N_q ≈ 0,2–0,6 est le nombre de quanta produits par m|Ψ_osc|². À M_UV = M_Pl,réd, l'abondance observée donne mc² ≈ 3,0 eV (c_H/10)^{−0,4}, presque sans dépendance en A ni en la phase initiale : la fenêtre 2–3,4 eV correspond à c_H ≈ 7–25. Le condensat garde des quanta des deux signes ; leur nombre total fixe la masse volumique.

## Lecture
- La masse du boson n'est pas dérivée de M_Pl seul : il reste c_H, coefficient du terme de masse induit par l'expansion en ère radiative, dont l'origine est ouverte. Mais la dépendance est faible (puissance 0,4) et la fenêtre observée tombe exactement sur c_H ≈ 10.
- **Cohérence avec le dossier 890** : la fenêtre haute des modes B (r ≳ 2×10⁻³), avec le couplage au feuilletage, demande c_H ≈ 10 pendant l'inflation. Si c_H garde cette valeur en ère radiative [P], la même valeur donne mc² ≈ 3 eV. C'est une cohérence, pas une prédiction : la fenêtre basse (r ≲ 4×10⁻⁶) admet tout c_H.
- La systématique dominante est l'identification M_UV = M_Pl,réd (m ∝ M_UV^(−3/2)) ; avec M_Pl non réduite, la fenêtre est exclue.
- La question qui porte désormais la masse est l'origine de c_H en ère radiative.

## Statuts
- [D] : n/s indépendant de m ; neutralité de l'attracteur ; m ∝ M_UV^(−3/2) et ∝ g_*^(1/4).
- [C] : K, ε, m_préd et les plages ci-dessus (E = V à 2 % pour c_H = 10, à 8 % pour c_H = 1).
- [P] : M_UV = M_Pl,réd ; c_H constant en ère radiative ; départ sur la solution de suivi exacte ; survie de tous les quanta.
- [O] : origine de c_H en ère radiative ; amplitude d'oscillation radiale héritée d'avant l'ère radiative.
