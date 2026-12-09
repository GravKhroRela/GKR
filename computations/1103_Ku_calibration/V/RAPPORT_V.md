# 1103 — Rapport du vérificateur V

Code indépendant dans `V/` (python3 -I, numpy/scipy). Je n'ai rien lu dans `E/`. J'ai repris mon `core.py` de 1102 : fonctionnelle F[u] en éléments finis radiaux, u(R) = 0, K_sp comme valeur propre généralisée, minimiseur, et `sparc.py` (charge = r(V_obs² − V_bar²)/G, rendue monotone, Υ_d = 0,5, Υ_b = 0,7).

Scripts et sorties :
- `prof.py` : profils gNFW ajustés sur ρ150 et M200, h = 0,674 ;
- `q1.py` → `out_q1_read.txt` ;
- `sparc_ks.py` → `out_sparc_ks_q2.txt` ;
- `win.py`, `q3_variants.py` → `out_q3_variants.txt` ;
- `q3_mc.py`, `mc_post.py` → `out_q3_mc_*.txt`, `out_q3_mc_summary.txt` ;
- `q2.py` → `out_q2_read.txt`, `out_q2_nfw.txt` ;
- `check_bif.py`, `sens.py`, `out_units.txt`.

Unités : K1 = πσ*²/(2G) = 2,246e10 M⊙(km/s)²/kpc = 1,448e27 J/m. On a K = K1 V_∞², et 1 M⊙(km/s)²/kpc = 6,444e16 J/m.

**Verdict : NON.** Sur les valeurs centrales, la fenêtre est fermée. Le seuil de Fornax tronqué (V_∞ = 26,9) dépasse le quantile 5 % des irrégulières et de SPARC (V_∞ = 24,2). Il n'y a donc pas de K_u retenu. Même là où une fenêtre s'ouvre (sans Fornax, ou avec NFW), la vérification des irrégulières échoue structurellement : Aquarius et CVnIdwA ont un K_sp plus bas que celui des sphéroïdes.

## Q1 — K_sp par objet (pente g = −γ150, V_h = 200 km/s, Jacobi au péricentre)

- Convergence de la grille : < 0,1 % entre n = 500 et 1200.
- Bifurcation surcritique avec Π = Dλ/(1+λ) : F_min = 0 à 1,02 K_sp, pour 6 objets testés (`out_check_bif.txt`). Le seuil global est donc confondu avec K_sp.

| Sphéroïde | R_J (kpc) | V_∞(K_sp) | | Irrégulière | R_bord (kpc) | V_∞(K_sp) |
|---|---|---|---|---|---|---|
| UMi | 5,4 | 15,4 | | WLM | 98 | 24,4 |
| Draco | 5,0 | 15,5 | | DDO52 | 111 | 27,3 |
| Sculptor | 5,2 | 16,4 | | DDO87 | 111 | 25,9 |
| Sextans | 6,7 | 13,7 | | DDO154 | 112 | 28,3 |
| Leo I | 5,1 | 15,4 | | **Aquarius** | 42 | **10,8** |
| Leo II | 4,5 | 12,3 | | NGC2366 | 147 | 31,7 |
| Carina | 4,6 | 10,3 | | **CVnIdwA** | 58 | **14,4** |
| **Fornax** | 13,6 | **26,9** | | DDO168 | 136 | 32,0 |

**SPARC Q1–2 (163 galaxies).** Les V_∞ les plus bas sont 11,4 (UGC07577), 12,5 (CamB), 18,3, 18,6, 23,0, 23,3, 24,0, etc.

**Fenêtre.** On cherche ]max sphéroïdes ; q5 %(irrégulières + SPARC, N = 171)[ :
- valeurs centrales : ]26,9 ; 24,2[ en V_∞, soit ]1,62e13 ; 1,32e13[ M⊙(km/s)²/kpc : **fermée** ;
- sans Fornax : ]16,4 ; 24,2[, ouverte.

## Q2 — Vérifications (minimiseur depuis u = 1, pénalité relaxée)

Faute de fenêtre centrale, il n'y a pas de K_u retenu. J'ai fait les vérifications aux candidats suivants (λ des irrégulières lu à R_1/2) :

| V_∞ | K_u (M⊙(km/s)²/kpc) | K_u (J/m) | Sphéroïdes λ = 0 | Irrégulières λ(R_1/2) ≥ 0,9 | SPARC (λ ≥ 0,9 sur ≥ 90 % des rayons) |
|---|---|---|---|---|---|
| 19,9 (centre de la fenêtre sans Fornax) | 8,9e12 | 5,7e29 | 7/8 (Fornax λ = 0,88) | 3/8 | 93,3 % |
| 19,7 (centre de la fenêtre NFW) | 8,7e12 | 5,6e29 | 8/8 | 0/8 (NGC2366 0,899) | 93,3 % |
| 17,5 (NFW, juste au-dessus du bas de la fenêtre) | 6,9e12 | 4,4e29 | 8/8 | 2/8 | 95,1 % |
| 16,5 (meilleur compromis g = −γ) | 6,1e12 | 3,9e29 | 7/8 (Fornax λ = 0,97) | 6/8 | 96,9 % |

- **Aucun K_u ne passe les trois vérifications.**
- Aquarius (V_∞ 9,8–11,3 selon le profil) et CVnIdwA (12,4–14,8) ont un seuil plus bas que Draco, Sculptor et Leo I (≥ 15). Ces deux irrégulières sont donc non polarisées dès que les sphéroïdes le sont.
- Les autres irrégulières demandent V_∞ ≲ 0,7 V_∞(K_sp) pour avoir λ(R_1/2) ≥ 0,9.
- SPARC ne passe 95 % que pour V_∞ ≲ 17,5.

## Q3 — Robustesse (2000 tirages par configuration)

Tirages : ρ150 en normale asymétrique ; M200 en log-normale de σ_ln = err/M200 (ou normale tronquée). SPARC est fixé. Les ajustements impossibles (≤ 11/2000, surtout Aquarius) sont écartés.

| Configuration | P(fenêtre) | P(fenêtre sans Fornax) | V_∞ du bas (médiane) | V_∞ du haut (médiane) |
|---|---|---|---|---|
| g = −γ, V_h = 200 | **0,20** | 1,00 | 26,8 | 23,9 |
| idem, M200 en normale tronquée | 0,22 | 1,00 | 26,6 | 23,8 |
| idem, r_péri tiré aussi | 0,27 | 1,00 | 26,7 | 23,9 |
| V_h = 180 / 220 | 0,15 / 0,25 | 1,00 | 27,5 / 26,2 | 23,9 |
| pente libre (pente locale à 150 pc = γ) | 0,10 | 1,00 | 28,4 | 24,3 |
| **NFW g = 1** | **0,97** | 1,00 | 18,3 | 22,6 |
| NFW, r_péri tiré | 0,91 | 0,99 | 18,8 | 22,6 |

Variantes sur les valeurs centrales :
- avec Jacobi en masse ponctuelle (facteur 3), la fenêtre reste fermée (25,6 contre 24,2) ;
- avec NFW, elle est ouverte, centrée sur V_∞ = 19,7, et 20,1 / 19,4 pour V_h = 180 / 220.

Même en NFW, où la fenêtre est sûre, la vérification des irrégulières échoue (tableau de Q2).

## Q4 — Avant la chute (sans troncature, bord à 12,55 ρ̄_c)

V_∞(K_sp) avant la chute, puis tronqué :

| Sphéroïde | Avant la chute | Tronqué |
|---|---|---|
| UMi | 19,9 | 15,4 |
| Draco | 18,7 | 15,5 |
| Sculptor | 23,5 | 16,4 |
| Sextans | 16,9 | 13,7 |
| Leo I | 22,2 | 15,4 |
| Leo II | 15,4 | 12,3 |
| Carina | 12,6 | 10,3 |
| Fornax | 35,3 | 26,9 |

La troncature abaisse le seuil d'un facteur 1,2 à 1,45 en V_∞.

- **À V_∞ = 16,5**, avant la chute, UMi, Draco, Sculptor, Leo I et Fornax auraient été polarisés. Leurs λ(R_1/2) valent 0,77, 0,60, 0,95, 0,93 et 1,00. Sextans l'aurait été à peine (0,1), Leo II et Carina pas du tout.
- **À V_∞ = 19,9**, seuls Sculptor (0,73), Leo I (0,61) et Fornax (0,99) l'auraient été.

## Lecture critique

1. **K_sp lit surtout M200, pas ρ150.** V_∞(K_sp) varie comme M200^0,29 (`out_sens.txt` : M200 × 0,3 donne −23 à −30 %, M200 × 3 donne +17 à +40 %).
   - Pour les sphéroïdes, le M200 de Read et al. est un M200 d'avant la chute tiré de l'appariement en abondance M*–M200, donc un a priori ΛCDM et non une mesure. GravSphere ne contraint ρ que jusqu'à quelques R_1/2.
   - R_J ≈ 5 kpc (14 pour Fornax) se trouve donc 10 à 25 fois au-delà des données.
   - Le tri revient à un tri en masse : Fornax (M200 = 2,2e10) est plus massif que WLM (8,3e9), et Aquarius (6,8e8) et CVnIdwA (1,7e9) sont plus légers que la plupart des sphéroïdes. Aucune troncature ne peut alors séparer les deux classes.
2. **Charge = densité sombre newtonienne de Read et al.**
   - Dans la phase non polarisée, c'est correct : la charge est une poussière newtonienne, et la modélisation de Jeans s'applique.
   - Dans la phase polarisée, c'est correct seulement si la loi est exacte, c'est-à-dire :
     - un domaine borné (n_vac = 0, Proposition) ;
     - une charge froide et au repos.
     Une charge chaude (σ_p > 0,12 V_c) ne porte que (1 − τ)g. Le profil newtonien surestime alors la charge, et K_sp aussi.
   - Les ajustements coreNFW des irrégulières sont extrapolés jusqu'à 2–3 r200 (bord à 12,55 ρ̄_c) sans tenir compte de l'épuisement. L'effet reste faible : avec un bord à r200, V_∞ baisse de 5 à 8 %.
   - Pour Q4, le profil mesuré aujourd'hui n'est pas celui d'avant la chute si la charge a perdu son soutien en se dépolarisant.
3. **Rayon de Jacobi.**
   - L'effet est modeste : V_h = 180–220 donne ±2–3 % ; la masse ponctuelle donne −5 %.
   - Prendre la distance actuelle au lieu du péricentre aggrave les choses : Fornax passe à 30,2 et Leo I à 20,4.
   - Fornax, au péricentre de 77 kpc (+43/−28), reste au-dessus de la borne même en tirant r_péri.
4. **Forme du profil.**
   - Prendre g = −γ150 rend la pente locale à 150 pc plus raide que γ de 0,1 à 0,3.
   - La pente libre (pente locale égale à γ) est plus cœurée et aggrave le cas de Fornax (28,5).
   - Seul NFW (g = 1), qui contredit le cœur mesuré de Fornax (γ = −0,30), ouvre la fenêtre.
5. **Normalisation par rapport à 1102.**
   - Avec les profils mesurés, les seuils des sphéroïdes montent d'un facteur ≈ 1,8 en V_∞ (Draco : 8,7 → 15,5), parce que M(R_J) et R_J sont plus grands.
   - La plage utile de K_u se déplace vers 6–9e12, plus près de la valeur d'E en 1102 (9,5e12) que de la mienne (2,6e12).
   - Mais le prix est un SPARC à 93–97 % et deux irrégulières perdues.
6. **Bord de SPARC.** Le bord pris à max(paroi isotherme, 1,5 r_dernier) influe sur la borne haute de la fenêtre par ln R. Je ne l'ai pas varié ici. C'est un effet de second ordre devant le point 1.

## En bref

- **Fenêtre centrale fermée** : V_∞ ]26,9 ; 24,2[, à cause de Fornax. P(fenêtre) = 0,10–0,27 selon les variantes, 0,91–0,97 en NFW seulement.
- **Pas de K_u retenu.** Les candidats sont 6–9e12 M⊙(km/s)²/kpc = 3,9–5,7e29 J/m, soit V_∞ = 16,5–19,9 km/s.
- À aucune de ces valeurs les trois vérifications ne passent ensemble :
  - Aquarius et CVnIdwA sont toujours non polarisées ;
  - SPARC passe sous 95 % au-dessus de V_∞ ≈ 17,5.
- Le mécanisme d'environnement (troncature au rayon de Jacobi) gagne un facteur 1,2–1,45 en V_∞. C'est moins que la dispersion en masse entre les deux classes, que fixent ici des M200 d'appariement en abondance.
- **Verdict : NON.**
