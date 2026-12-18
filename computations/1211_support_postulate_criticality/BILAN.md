# 1211 — BILAN : le postulat U''_pol(0) = 4πG est la tangence ; les observations le fixent à environ 5–10 %

18 décembre 2026. E : E/ANALYTIQUE.md, e1211.py (+ sortie). V : V/V_1211.md et six scripts (code propre, n'a pas lu E ; 1000 tirages bootstrap sur les galaxies ; ΔΣ exact pour les lentilles). E et V concordent sur SPARC à la décimale près. Pour les lentilles, le calcul de V (ΔΣ du modèle, même conversion que Brouwer) remplace celui de E (comparaison directe à 4GΔΣ).

## Image
La loi profonde est un crayon posé sur sa pointe. Raideur un peu trop forte (ε > 0) : le crayon tombe d'un côté, les courbes plates finissent et l'on retrouve Newton loin des galaxies. Raideur un peu trop faible (ε < 0) : il tombe de l'autre côté, le vide se polarise de lui-même. Tully–Fisher exacte n'existe qu'au point critique ε = 0.

## Résultats
- **Q1 [D] (E = V)** : U''_pol(0) = 4πG 𝒰1''(0) et 𝒱''(0) = 𝒰1''(0) − 1, donc **postulat ⇔ 𝒰1''(0) = 1 ⇔ 𝒱''(0) = 0 (tangence)**. L'écart ε = U''_pol(0)/4πG − 1 est exactement le δ de 1200 : ε = λ(2−λ)η² − 1. En variables de rotors : ε = 2F''(0)/(1 − F''(0)) (V). Toute déformation régulière revient à εp²/2 plus un décalage de a0 (a0' ≈ a0(1 − 1,5ε), V).
- **Pépites [Ca] (V)** : χ = 1 − F''(0), d'où ε = 2(1−χ)/χ ; cette lecture reproduit les 50,5 (p. 13) et les −38 % de R346. Le seuil χ ≥ 0,9999327 vaut ε ≤ 1,35e-4 (99 % du supplément jusqu'à g_b ≈ 4,4e-5 a0). Ksat = 72/χ n'est pas reconstruit [O]. Erreur de notation du protocole : le ε de « F''(0) = −ε » est celui des pépites, de signe opposé (ε = −2ε_p/(1+ε_p)).
- **Q2 [D]** : en régime profond, q ≈ √(a0 g_b) − εa0/2 (ε agit comme une accélération constante). ε > 0 : G effectif ×(1 + 1/ε) au loin, plateau fini vers r_M/ε. ε < 0 : vide polarisé |q*| ≈ |ε| a0, orientation spontanée (domaines, mode de Goldstone), masse de charge en r² (2,5e12 M☉ à 300 kpc pour ε = −0,01).
- **Q3 [N] SPARC** (147 galaxies, 2 696 points, intervalles par bootstrap sur les galaxies, V) :

| cas | ε | IC 95 % | ε = 0 ? |
|---|---|---|---|
| Υ fixés, a0 fixé | +0,019 | [−0,020 ; +0,059] | oui |
| Υ fixés, a0 libre | +0,006 | [−0,064 ; +0,072] | oui |
| Υ marginalisés, a0 fixé | +0,054 | [+0,016 ; +0,092] | non |
| Υ marginalisés, a0 libre | +0,051 | [−0,003 ; +0,103] | limite |

  ε et a0 sont corrélés (+0,7 à +0,8 ; a0 ≈ a0(0)(1 + 2,5ε)). Les choix de Υ dominent (ε de −0,05 à +0,08). La préférence ε > 0 avec Υ marginalisés disparaît si l'on renormalise les baryons par η = 1,18 (valeur de 1206) : ε = +0,013 [−0,021 ; +0,046]. Elle vient de la normalisation des baryons, pas de ε. Les profils naïfs (points indépendants) sous-estiment l'erreur de 2 à 3 fois.
- **Q4 [Ca] lentilles KiDS** : pas de mesure fiable. Sous 300 kpc, les données sont 1,3 à 1,5 fois au-dessus de toute relation calibrée sur SPARC (problème de normalisation baryonique : gaz chaud, masses stellaires, isolement) ; l'ajustement à ε ≈ −0,03 à −0,05 n'est donc pas un signal. Sur les 15 points, aucun ε constant n'ajuste (χ² 51–92). Lecture conditionnelle seulement : si la loi v26 devait tenir jusqu'à 1–3 Mpc, il faudrait ε ≲ 3e-4 (≲ 1,5e-3 avec erreurs gonflées).
- **Q5** : le seuil des pépites (ε ≲ 1e-4) est une exigence interne de la théorie, environ 500 fois plus stricte que ce que SPARC impose.

## Critères
- **C1 : OUI [D].** Le postulat et la tangence sont une seule condition.
- **C2 : MODÉRÉ.** À 95 % : −0,06 ≲ ε ≲ +0,10 (a0 libre), |ε| ≲ 0,12 avec les systématiques de Υ. Le seuil « fort » (|ε| < 0,05) n'est pas atteint de façon robuste.
- **C3 : OUI pour SPARC** avec Υ fixés ou baryons renormalisés ; les lentilles ne départagent pas.

## Verdict
**La valeur 4πG est nécessaire au sens fort : c'est l'unique valeur qui donne une loi profonde exacte (Tully–Fisher à tout rayon).** Toute autre valeur casse soit les plateaux, soit le vide. Les rotors, sans tension en champ nul (1200), réalisent naturellement ce point critique. Ce qui reste posé : que la raideur critique des rotors soit exactement celle de G (le pont d'unités). Les observations confirment la valeur à 5–10 % près ; la précision 1e-4 vient de la théorie.

## Statuts
Équivalence [D] ; lien avec χ [Ca] ; bornes [N] ; lentilles [Ca] ; Ksat = 72/χ [O].

## Suites
1. Écrire dans la v27 le postulat comme condition de criticité (unicité + réalisation naturelle par les rotors).
2. Normalisation des baryons (η, Υ) : c'est elle qui limite la mesure de ε sur SPARC.
3. Lentilles : refaire avec un inventaire baryonique complet (gaz chaud) avant d'en tirer une borne.
