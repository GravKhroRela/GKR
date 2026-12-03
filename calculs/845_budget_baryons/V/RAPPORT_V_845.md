# Rapport V — Dossier 845, partie A : budget baryonique des halos toléré par la croissance

Vérificateur V, 2 déc. 2026. J'ai appliqué la partie A de `PROTOCOLE_845.md` telle qu'elle est écrite, avec les conventions des protocoles 841 et 842. La partie B (littérature) revient à E et n'est pas traitée ici. **Je n'ai lu aucun fichier E/.**

**Code**
- `v845.py` importe mon `842_baryons_petits_halos/V/v842.py` (fonctions eps, ebar, grow, Mc_of, fgas, Mdeg). Ce module repose lui-même sur V/839 (vbase, v837cos, v838.M_loi, v839.Rsp_of) et sur les fonctions de V/841.
- Seule la fonction M_b est remplacée, par surcharge de `V.Mb_of`, comme dans `v842_plafond.py`.

**Fichiers** (dans `calculs/845_budget_baryons/V/`)
- `v845.py` → `run_principal.out` (et `log.txt`, même contenu) ;
- `info_plancher.out` : plancher stellaire 1,3 M_*/(f_b M200).

**Exécution** : Python 3 -I -B, numpy et scipy seulement, sans réseau.

## Modèle appliqué

- M_b = max(1,3 M_*, f_ret f_b M200) si M200 ≥ M_c(z), et M_b = 1,3 M_* sinon. C'est une marche nette en M_c, lue littéralement.
- M_c(z) = 6,5e9 h⁻¹ M☉ × e^{−0,63 z} pour z ≤ 6, soit 9,64e9 M☉ à z = 0 et 2,2e8 M☉ à z = 6 ; M_c = 1e6 M☉ pour z > 6 (842).
- M_* : Moster 2013 à z = 0. f_b = 0,15556 ; h = 0,674.
- Conventions de 841 et 842 :
  - Γ = 1,5 ; halo z = 0 défini sur ρ_c(0) ;
  - ε = M_ph(R_sp)/[M_b + M_NFW(R_sp)] − 1 ;
  - ε̄(z) pondéré par Sheth–Tormen de 1e8 M☉ à M_deg(z), sur z = 0 ; 0,5 ; 1 ; 2 ; 3 ; 5 ; 6 ; 8 ; 10 ;
  - μ = 1 + ε̄, interpolé linéairement, μ = 1 au-delà de z = 10 ; croissance intégrée.
- Variante dépendant de la masse : f_ret(M) = f_ret,12 (M200/1e12 M☉)^0,3, plafonné à 1. Le max avec 1,3 M_* et la marche en M_c sont conservés.

**Contrôles**
- f_ret = 0 reproduit exactement le modèle (a) de V/842 : 0,9258 / 0,8759 / 0,8770, et ε(1e10) = −0,561.
- f_ret = 1 donne σ8 = 1,194. C'est moins que le modèle (c) de 842 (1,540), parce que les halos de 1e8 à M_c (≈ 1e10) gardent ici 1,3 M_*. Dans (c), ils avaient f_b M200 et ε ≈ +8 à +13.
- Les trois quantités croissent de façon monotone avec f_ret, dans toutes les lectures. Les bornes de la fenêtre sont donc obtenues par brentq (xtol 2e-4) sur q = 0,9 et q = 1,1.

## 1. f_ret constant (principal)

| f_ret | σ8/σ8,ΛCDM | fσ8 (0,3) | fσ8 (0,5) | C1 | C2 | ε̄(0) | ε̄(0,5) |
|---|---|---|---|---|---|---|---|
| 0,05 | 0,9556 (−4,4 %) | 0,9254 (−7,5 %) | 0,9236 (−7,6 %) | T | T | +0,041 | −0,046 |
| 0,10 | 0,9766 (−2,3 %) | 0,9638 (−3,6 %) | 0,9588 (−4,1 %) | T | T | +0,086 | −0,005 |
| 0,15 | 0,9951 (−0,5 %) | 0,9994 (−0,1 %) | 0,9906 (−0,9 %) | T | T | +0,133 | +0,036 |
| 0,20 | 1,0123 (+1,2 %) | 1,0332 (+3,3 %) | 1,0205 (+2,1 %) | T | T | +0,181 | +0,077 |
| 0,25 | 1,0285 (+2,9 %) | 1,0659 (+6,6 %) | 1,0491 (+4,9 %) | T | T | +0,230 | +0,117 |
| 0,30 | 1,0442 (+4,4 %) | 1,0981 (+9,8 %) | 1,0771 (+7,7 %) | T | T | +0,280 | +0,157 |
| 0,40 | 1,0747 (+7,5 %) | 1,1622 (+16,2 %) | 1,1320 (+13,2 %) | T | **V** | +0,383 | +0,238 |
| 0,50 | 1,1010 (+10,1 %) | 1,2178 (+21,8 %) | 1,1794 (+17,9 %) | **V** | **V** | +0,472 | +0,308 |
| 0,60 | 1,1238 | 1,2668 | 1,2210 | V | V | +0,550 | +0,368 |
| 0,70 | 1,1441 | 1,3106 | 1,2578 | V | V | +0,619 | +0,422 |
| 0,80 | 1,1622 | 1,3501 | 1,2910 | V | V | +0,682 | +0,471 |
| 0,90 | 1,1786 | 1,3859 | 1,3209 | V | V | +0,739 | +0,515 |
| 1,00 | 1,1935 (+19,4 %) | 1,4187 (+41,9 %) | 1,3482 (+34,8 %) | V | V | +0,792 | +0,555 |

Pour mémoire, f_ret → 0 (étoiles seules) donne 0,926 / 0,876 / 0,877 : C2 est violé.

**Bornes** (racines en f_ret)
- σ8 = 0,9 : jamais atteint ; σ8 = 1,1 : 0,496.
- fσ8(0,3) = 0,9 : 0,0224 ; fσ8(0,3) = 1,1 : **0,3029**.
- fσ8(0,5) = 0,9 : **0,0222** ; fσ8(0,5) = 1,1 : 0,340.

**Fenêtre admissible (C1 et C2) : 0,022 ≤ f_ret ≤ 0,303.**
- Sur la grille, f_ret = 0,05 à 0,30 est admis.
- Le bord haut est fixé par fσ8 à z = 0,3, le bord bas par fσ8 à z = 0,5 (à 0,0002 près de z = 0,3). C1 n'est jamais la contrainte active.
- Le point neutre (écart nul) est vers f_ret ≈ 0,15.

## 2. Variante f_ret(M) = f_ret,12 (M/1e12)^0,3, plafonnée à 1

| f_ret,12 | σ8/σ8,ΛCDM | fσ8 (0,3) | fσ8 (0,5) | C1 | C2 | ε̄(0) | ε̄(0,5) |
|---|---|---|---|---|---|---|---|
| 0,05 | 0,9342 (−6,6 %) | 0,8895 (−11,1 %) | 0,8901 (−11,0 %) | T | **V** | +0,006 | −0,079 |
| 0,10 | 0,9450 (−5,5 %) | 0,9104 (−9,0 %) | 0,9089 (−9,1 %) | T | T | +0,033 | −0,053 |
| 0,15 | 0,9558 | 0,9323 | 0,9281 | T | T | +0,067 | −0,024 |
| 0,20 | 0,9663 | 0,9540 | 0,9470 | T | T | +0,104 | +0,006 |
| 0,25 | 0,9765 | 0,9754 | 0,9655 | T | T | +0,141 | +0,036 |
| 0,30 | 0,9865 (−1,4 %) | 0,9966 (−0,3 %) | 0,9836 (−1,6 %) | T | T | +0,178 | +0,065 |
| 0,40 | 1,0065 (+0,6 %) | 1,0394 (+3,9 %) | 1,0201 (+2,0 %) | T | T | +0,254 | +0,125 |
| 0,50 | 1,0258 (+2,6 %) | 1,0814 (+8,1 %) | 1,0556 (+5,6 %) | T | T | +0,331 | +0,184 |
| 0,60 | 1,0423 (+4,2 %) | 1,1170 (+11,7 %) | 1,0857 (+8,6 %) | T | **V** | +0,396 | +0,233 |
| 0,70 | 1,0565 | 1,1473 | 1,1114 | T | V | +0,449 | +0,273 |
| 0,80 | 1,0688 | 1,1736 | 1,1336 | T | V | +0,494 | +0,307 |
| 0,90 | 1,0796 | 1,1965 | 1,1531 | T | V | +0,531 | +0,335 |
| 1,00 | 1,0893 (+8,9 %) | 1,2167 (+21,7 %) | 1,1704 (+17,0 %) | T | V | +0,562 | +0,360 |

**Bornes en f_ret,12** : fσ8(0,3) = 0,9 → 0,0758 ; fσ8(0,5) = 0,9 → **0,0768** ; fσ8(0,3) = 1,1 → **0,5502** ; fσ8(0,5) = 1,1 → 0,654. σ8 ne sort jamais de ±10 % sur [0 ; 1].

**Fenêtre admissible : 0,077 ≤ f_ret,12 ≤ 0,550.** Sur la grille, f_ret,12 = 0,10 à 0,50 est admis.

Ce que cette fenêtre donne à chaque masse :

| M200 | 1e10 | 1e11 | 1e12 | 1e13 |
|---|---|---|---|---|
| Bord bas | 0,019 | 0,038 | 0,077 | 0,15 |
| Bord haut | 0,14 | 0,28 | 0,55 | 1 (plafond) |

Au-delà de M_deg(0) ≈ 8,7e12 M☉, les halos ne sont pas dégénérés, donc figés : 1e13 est hors du domaine actif à z = 0.

## 3. Lectures hors protocole (sensibilité ; elles ne remplacent pas le principal)

| Lecture | Fenêtre en f_ret (constant) | Fenêtre en f_ret,12 (variante masse) |
|---|---|---|
| **Principal (marche en M_c)** | **[0,022 ; 0,303]** | **[0,077 ; 0,550]** |
| M_c(0) × 0,5 | [0,013 ; 0,223] | [0,058 ; 0,471] |
| M_c(0) × 2 | [0,039 ; 0,406] | [0,102 ; 0,666] |
| Coupure douce de Gnedin, f_ret f_b M200 × [1 + (2^{1/3} − 1) M_c/M]^{−3} au lieu de la marche | [0,015 ; 0,215] | [0,067 ; 0,489] |

Dans toutes les lectures, le bord haut est fixé par fσ8(0,3) et le bord bas par fσ8(0,5) ou fσ8(0,3).

## 4. ε(M, z = 0), f_ret constant (information)

| f_ret | 1e8 | 1e9 | 1e10 | 1e10,5 | 1e11 | 1e12 | 1e12,5 |
|---|---|---|---|---|---|---|---|
| 0,05 | −0,96 | −0,87 | +0,59 | +0,30 | +0,38 | +0,66 | +0,03 |
| 0,10 | −0,96 | −0,87 | +1,23 | +0,83 | +0,49 | +0,66 | +0,03 |
| 0,20 | −0,96 | −0,87 | +2,12 | +1,56 | +1,09 | +0,66 | +0,15 |
| 0,50 | −0,96 | −0,87 | +3,78 | +2,92 | +2,21 | +1,16 | +0,77 |
| 1,00 | −0,96 | −0,87 | +5,42 | +4,27 | +3,33 | +1,91 | +1,39 |

Lecture : sous M_c ≈ 1e10, ε reste à −0,9 (étoiles seules) et tire ε̄ vers le bas. Au-dessus de M_c, ε croît vite avec f_ret. Le résultat est un équilibre entre les naines légères et les halos de 1e10 à 1e11 riches en gaz.

## 5. Ambiguïtés et lectures

1. **Le plancher stellaire masque f_ret autour de 1e12.** Le max(1,3 M_*, ·) n'est pas neutre. Le rapport 1,3 M_*/(f_b M200) (Moster z = 0) vaut :

   | M200 | 1e10 | 1e10,5 | 1e11 | 1e11,5 | 1e12 | 1e12,5 | 1e13 |
   |---|---|---|---|---|---|---|---|
   | 1,3 M_*/(f_b M200) | 0,004 | 0,018 | 0,085 | 0,265 | **0,286** | 0,162 | 0,081 |

   - Le bord haut de la fenêtre constante (0,303) est donc à peine au-dessus du plancher stellaire de 1e12. Pour tout f_ret admissible, les halos de 1e11,5 à 1e12 ont M_b = 1,3 M_*, et ε(1e12) = +0,66 ne dépend pas de f_ret.
   - Pour la comparaison avec la partie B, la **fraction retenue effective** du modèle est max(f_ret, 1,3 M_*/(f_b M200)), pas f_ret seul. À 1e12, elle vaut au moins 0,29 dans tout le modèle.
   - Une valeur observée à 1e12 proche de 0,3 (étoiles + gaz froid seuls) est donc déjà au bord haut de la fenêtre constante. Toute masse supplémentaire de CGM chaud la ferait sortir, si on la compte dans M_b.
2. **Quels baryons comptent dans M_b.** Le protocole écrit « masse baryonique qui source la loi ». En 839–842, M_b est une masse ponctuelle à l'intérieur de R_sp. Je lis donc f_ret comme la fraction de **tous** les baryons à l'intérieur du halo : étoiles, gaz froid et CGM chaud jusqu'à R_sp. Si le CGM chaud ne source pas la loi (gaz diffus, non condensé), seuls étoiles et gaz froid sont à comparer. À trancher pour le verdict BUDGET. Le facteur 1,3 sur M_*, repris de 841, se lit comme étoiles + gaz froid.
3. **R_sp contre R200.** Les fractions observées sont souvent données dans R200 ou R500, alors que le modèle somme jusqu'à R_sp (≈ 1,0 à 1,5 R200m). Je n'ai fait aucune correction : la comparaison de la partie B se fait à rayon nominal.
4. **Marche en M_c.** « M_b = 1,3 M_* en dessous de M_c » a été lu comme une coupure nette. La coupure douce de Gnedin, hors protocole, resserre la fenêtre : [0,015 ; 0,215].
5. **M_c(z > 6) = 1e6 M☉** (repris de 842). Au-delà de z = 6, presque tous les halos sont au-dessus de M_c et prennent f_ret f_b M200. Leur poids est faible (≤ 3 %).
6. **Variante masse** : le plafond s'applique à f_ret(M), non à M_b. Le max avec 1,3 M_* et la marche en M_c sont conservés. Le plafond 1 n'est atteint qu'au-delà de 1e12/f_ret,12^{3,33}, soit vers 7e12 pour f_ret,12 = 0,55. C'est déjà près de M_deg(0) ≈ 8,7e12 et hors du domaine actif pour les petits f_ret,12.
7. **Grille de f_ret** : 0,05 à 0,30 par pas de 0,05, puis 0,4 à 1 par pas de 0,1, comme dans la consigne, pour les deux cas. Les bornes sont raffinées par brentq sur [1e-3 ; 1], au-delà de la grille.
8. **Halo et M_* à z = 0** à toutes les époques (convention 841/842). En 842, la lecture « halo défini à z » déplaçait σ8 de quelques points seulement. Elle n'est pas refaite ici.
9. **Statut** : il s'agit d'une étude ; l'action n'est pas modifiée. Le verdict BUDGET dépend de la partie B (E), que je n'ai ni faite ni lue.

## Résumé (10 lignes)

1. Partie A refaite avec mon code V/842 (lui-même bâti sur V/839 et V/841), sans lire E/. f_ret = 0 reproduit exactement le modèle (a) de 842 (0,926 / 0,876 / 0,877).
2. Les trois quantités croissent de façon monotone avec f_ret. C1 n'est jamais limitant : la fenêtre est fixée par fσ8.
3. f_ret constant : σ8 = 0,956 → 1,194 et fσ8(0,3) = 0,925 → 1,419 quand f_ret va de 0,05 à 1. Écart nul vers f_ret ≈ 0,15.
4. **Fenêtre, f_ret constant : 0,022 ≤ f_ret ≤ 0,303.** Bord haut fixé par fσ8(0,3) = 1,1 ; C1 cède seulement à 0,496.
5. Variante en masse : σ8 = 0,934 → 1,089 et fσ8(0,3) = 0,890 → 1,217 quand f_ret,12 va de 0,05 à 1.
6. **Fenêtre, variante : 0,077 ≤ f_ret,12 ≤ 0,550**, soit f_ret(1e11) entre 0,038 et 0,28, et f_ret(1e10) entre 0,019 et 0,14.
7. Sensibilité (hors protocole) : M_c × 0,5 → [0,013 ; 0,22] ; M_c × 2 → [0,039 ; 0,41] ; coupure de Gnedin → [0,015 ; 0,22].
8. Point clé : le plancher 1,3 M_*/(f_b M200) vaut 0,29 à 1e12 et 0,27 à 1e11,5. La fraction effective du modèle n'y descend jamais sous ≈ 0,29, déjà au bord haut de la fenêtre constante.
9. Lecture à trancher pour B : le CGM chaud compte-t-il dans M_b ? Si oui, toute fraction observée totale > 0,3 à 1e11–1e12 sort de la fenêtre constante (et > 0,28 à 1e11 sort de la variante).
10. Le verdict BUDGET (OUI, LIMITE ou NON) revient à la comparaison avec les recensements de la partie B, que je n'ai pas faits ; la partie A fournit la fenêtre ci-dessus.
