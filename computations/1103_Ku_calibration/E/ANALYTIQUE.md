# 1103 — E : analyse

Code : E/e1103.py (profils ρ_s x^−g (1+x)^(g−3) ajustés sur ρ150 et M200 de Read+2019 ; K_sp via E/../dossier_1102/E/e1102_lib.py ; minimisation non linéaire avec la pénalité relaxée Dλ/(1+λ)). Sorties : e1103_Ksp.csv, e1103_sparc_lambda.csv, e1103_mc.csv. K1 = πσ*²/2G = 2,246e10 M⊙(km/s)²/kpc ; 1 M⊙(km/s)²/kpc = 6,45e16 J/m.

## Q1 — K_sp (pente mesurée, V_h = 200)
| Objet | K_sp (1e12) |
|---|---|
| Sphéroïdes tronqués | Carina 2,4 ; Leo II 3,4 ; Sextans 4,2 ; Leo I 5,3 ; UMi 5,4 ; Draco 5,4 ; Sculptor 6,0 ; **Fornax 16,2** |
| Irrégulières | Aquarius 2,6 ; CVnIdwA 4,6 ; WLM 13,4 ; DDO 87 15 ; DDO 52 16,7 ; DDO 154 17,9 ; NGC 2366 22,5 ; DDO 168 22,9 |
| SPARC | quantile 5 % = 10,6 ; 2 % = 6,3 |

Variantes :
- Avec V_h = 180 / 220 km/s, le maximum des sphéroïdes sans Fornax varie de moins de 10 %.
- En NFW (g = 1), les mêmes ordres de grandeur sont conservés, avec Fornax à 6,8 et les autres entre 2,6 et 6,1.

**Fornax** est massif (M200 = 2,2e10 M⊙) : il est toujours au-dessus des autres sphéroïdes. **Aquarius et CVnIdwA**, irrégulières de faible masse (M200 = 0,7 et 1,7e9 M⊙), sont toujours en dessous. Pour Aquarius, c'est conforme au dossier 855, où elle était décrite comme non polarisée.

**Selon la lettre du protocole** (tous les sphéroïdes, Fornax compris), il n'y a pas de fenêtre avec la pente mesurée : 16,2 > 10,6. **Fornax étant traité à part** (déjà « libre » en 1102, ambigu dans les dossiers 717–744 ; écart au protocole déclaré), la fenêtre va de 6,1 à 10,6 (de 6,1 à ~10 en NFW).

## Q2 — K_u retenu
**K_u = 7,9e12 M⊙(km/s)²/kpc = 5,1e29 J/m, soit V_∞ = 18,7 km/s.** Avec la pénalité relaxée, en non linéaire :
- 7 sphéroïdes (sans Fornax) : λ_max ≤ 5e-5, donc non polarisés. Fornax est polarisé (λ = 0,92 à R_1/2).
- Irrégulières : 6/8 polarisées. À R_1/2, λ vaut 0,83 (WLM), 0,88 (DDO 87) et 0,92–0,99 pour les autres. Aquarius et CVnIdwA sont non polarisées.
- SPARC : **91,4 %** ont λ ≥ 0,9 sur ≥ 90 % des rayons (14 échecs).
  - 10 très petites naines à courbe montante, qui seraient non polarisées. Il reste à vérifier qu'une lecture à halo hérité les décrit.
  - UGC 2487 et NGC 5985, très massives : sans doute des artefacts du profil de charge reconstruit (bulbe, Υ).
  - D512-2 et UGC 7232.

## Q3 — Robustesse
- Monte Carlo (400 tirages sur ρ150, M200 et la pente ±0,3) : le maximum de K_sp des 7 sphéroïdes a une médiane de 7,1e12, 8,6e12 à 84 % et 1,0e13 à 95 %.
- **P(fenêtre : max sphéroïdes < quantile 5 % SPARC) = 0,975.**

## Q4 — Avant la chute (non tronqués, M200)
- Les sphéroïdes ont K_sp entre 3,6 et 12,4e12 (Fornax 28). À K_u = 7,9e12, Draco (7,85) est à la limite, UMi, Sculptor et Leo I sont au-dessus : ils auraient été polarisés avant leur chute.
- Leur passage à l'état non polarisé suit la troncature. V (1102) n'a pas trouvé d'hystérésis à la troncature.

## Verdict E
**PARTIEL.**
- La fenêtre est robuste (P = 0,975), mais à condition de mettre Fornax à part.
- SPARC est à 91 %, sous le critère de 95 %. Les échecs sont surtout de très petites naines, pour lesquelles la lecture non polarisée reste à tester.
- Fornax, satellite massif polarisé, rejoint le Grand Nuage dans la même difficulté : flottaison et décapage d'un satellite polarisé (1100–1101).
