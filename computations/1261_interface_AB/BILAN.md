# 1261 — BILAN : la paroi GKR comme interface A–B de l'hélium 3

20 décembre 2026. Mode à temps limité : le rapport de V (V/V_1261.md ; lib1261.py, v1–v5 et sorties) tient lieu d'analyse. E l'a relu et a vérifié que la décomposition du terme de champ redonne −0,0026 − 0,329 + 0,105 = −0,2266 (note : −0,22641).

## Diagnostic [D, N] — l'apport principal
- **La paroi GKR est une interface A–B inversée.** La phase active joue le rôle de B (son coût (𝒱 + q²/2)/C croît avec q), mais elle occupe la région de champ fort. Dans ³He, le rappel d'une interface tenue par un champ vient de F = ½(χ_A − χ_B)∇H² > 0 : la phase favorisée par le champ est du côté du champ fort.
- Décomposition du terme de champ du dipôle (−0,226) : −0,0026 (𝒱′), **−0,329 (énergie de Newton −q²/8πG de la phase inactive)**, +0,105 (excès de paroi ½λ(1−λ)q²). Le mauvais signe vient de ce que la phase inactive « gagne » l'énergie gravitationnelle −q²/8πG du champ extérieur.
- Le champ agit comme un champ extérieur (la paroi ne porte pas de charge). Une tension constante, donc tout K_u, ne retient jamais le mode l = 1 (Rayleigh). L'analogue est un Rayleigh–Taylor statique, pas un Kelvin–Helmholtz.

## Remèdes [D, P, N]
- L'analogue littéral (Δχ en volume) est exclu [D] : il détruit la loi ou inverse la gravité hors des domaines.
- Seule voie qui passe les premiers filtres : un terme (c/C)λ(1−λ)q² [P], tension de paroi croissante avec le champ, nulle dans les phases pures. Sur D recalculé, min H₁ = 0 à c* ≈ 1,08 (k = 1), c* ≈ 2,05–5,2 dans la fenêtre k = 0,42–0,125. Loi, fond, Π₀, sélection et naines (< 0,6 % de la chaleur latente) intacts. R₉₀ : 391 → 407 kpc (lentilles non réglées).
- **Limites :** ³He donne le signe opposé (σ_AB décroît avec H) ; c n'est pas dérivé ; coût 0,068–0,28 E_u = 6–24 fois la marge de formation (§26) ; si le nuage initial est en phases pures, D passe au-dessus du nuage [N, O] ; effets en champ fort (galaxies massives, amas) non testés [O] ; aucune poussée radiale. Non recommandé en l'état.

## Tension de paroi en GL (Q4) [C]
Un GL à deux composantes donne σ = s·f_c ξ avec s ~ 1 (D : σ ≈ 0,51 Π₀L) mais ξ reste une entrée : la fenêtre K_u demande ξ = 123–226 kpc, soit ħc/ξ ~ 3–5×10⁻²⁹ eV, sans contrepartie microscopique. K_u n'est pas dérivé.

## Lecture d'E
Le diagnostic rejoint 1255 et 1259 : un remède local en q² (ce terme, ou le γ_R w² de la note) est petit et coûteux ; le coût transverse K_⊥ (1255), qui ne dépend que de la direction q̂, ne paie rien en champ et vise exactement le mode l = 1. La phase A de ³He donne k_⊥ = +1 (1259).

## Références vérifiées
Kaul–Kleinert JLTP 38, 539 (1980) ; Schopohl PRL 58, 1664 (1987) ; Thuneberg PRB 44, 9685 (1991) ; Osheroff–Cross PRL 38, 905 (1977) ; Blaauwgeers et al. PRL 89, 155301 (2002) ; Eltsov et al. PRB 99, 054104 (2019). De mémoire : calcul GL de Cross (1977).
