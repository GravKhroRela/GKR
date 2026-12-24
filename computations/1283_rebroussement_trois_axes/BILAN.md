# 1283 — BILAN : critère de rebroussement à trois axes

24 décembre 2026. E : E/e1283_doroshkevich.py. V : V/V_1283_1284.md (partie A, confirmée).

## Critère [P]
La charge a cessé de suivre l'expansion selon ses trois axes propres : la plus grande valeur propre de sym(∇_i v_j) est ≤ 0.

## Zel'dovich et Doroshkevich (f = 0,52) [D, N]
- P(3 valeurs propres > 0) = 0,0795, contre 0,08 attendu.

| σ | fraction retenue par la trace | trois axes | part de la trace avec un axe non rebroussé |
|---|---|---|---|
| 1 | 0,208 | 0,0007 | 99,7 % |
| 2 | 0,605 | 0,0107 | 98,2 % |
| 3 | 0,738 | 0,0228 | 96,9 % |

- Le critère à trois axes exclut les nappes et les filaments du régime quasi linéaire, celui de la forêt Lyman-α.
- Les halos virialisés le remplissent, et en chute sphérique il coïncide avec le rebroussement radial R_B.

## Réserve (V)
La convention « un axe déjà croisé compte comme effondré » décide du résultat de la trace : si l'axe croisé compte pour 0, la trace ne retient que 11 à 13 %. Si « en expansion » veut dire λ < 0, la part est de 74 à 89 %. Reste à tester en simulation cosmologique.
