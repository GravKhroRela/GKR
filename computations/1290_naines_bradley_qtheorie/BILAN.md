# 1290 — BILAN : forme de l'écart des naines (Bradley) et q-théorie du liquide de cellules

24 décembre 2026.

## (a) Naines : seuil de Bradley contre loi de puissance [N, I]
- Modèle : le vide ne soutient que les quanta dont la vitesse dépasse v_on (distribution de Maxwell de dispersion σ_loi). On a σ²/σ²_loi = 1 + K(1 − f_s). Deux paramètres, comme la loi de puissance.

| Échantillon | Loi de puissance | Seuil de Bradley | 2ΔlnL (puissance − Bradley) | Marche nette, 2ΔlnL contre puissance |
|---|---|---|---|---|
| littérature | V* = 9,9, n = 1,59 | v_on = 4,3, K = 6,4 | 2,2 | −27 |
| Walker 2023 substitué | V* = 9,5, n = 1,61 | v_on = 4,2, K = 6,3 | 4,0 | −28 |

- Les deux formes diffèrent aux plus faibles V_loi : la puissance croît sans limite, le seuil sature à σ/σ_loi ≈ 2,7.
- Si v_on = v_L/3 (début de la dissipation en mouvement oscillant, Bradley 2016), v_L ≈ 13 km/s, d'où J_c ≈ 1,3–2,6 µeV. Si v_on = v_L, J_c ≈ 0,6–1,1 µeV.

## (b) q-théorie du liquide de cellules [D, I, O]
- q = densité des cellules : l'équilibre P = qε′ − ε = 0 est fixé par l'énergie des cellules. La polarisation spontanée (en (ν−1)³, transition du troisième ordre) ne déplace ni P ni dP/dq au seuil. Donc ν(q₀) = 1 serait une coïncidence.
- q = ν : ε est constante pour ν ≤ 1 et vaut −c(ν−1)³ au-delà, d'où P = −c(ν−1)²(2ν+1) < 0. ν = 1 est le bord du plateau d'équilibre : stabilité marginale, pas un attracteur.
- Reste ouvert : le mécanisme qui conduit le vide à ce bord.

Script : E/e1290_naines_bradley.py (données non incluses).
