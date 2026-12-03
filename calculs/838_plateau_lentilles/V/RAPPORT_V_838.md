# Rapport V — dossier 838 : le plateau des lentilles au-delà de R200 est-il exigé ?

V, 2 déc. 2026. Calcul indépendant à partir de `PROTOCOLE_838.md` et des données Brouwer et al. 2021. Je n'ai lu aucun fichier E/.
Code : `V/v838.py` (modèles, projection, terme à deux halos), `V/v838_run.py` (χ²), `V/t_tests.py` (contrôles).
Modules repris de mes V antérieurs : `vbase.py` (copie de V/834 : loi, NFW, Moster, Dutton–Macciò) et `v837cos.py` (copie de V/837 : BBKS, croissance, Sheth–Tormen).
Sorties : `run_principal.out` (texte complet), `run_naif2h.out`, `run_rmax10.out`, `run_rmax40.out`.
Exécution : `python3 -I -B`, numpy 2.5 et scipy 1.18 seulement.

## 1. Mise en œuvre (lectures déclarées)

- **Données.** On divise ESD_t par la colonne bias. On divise la covariance par sa colonne 7. On place la covariance par appariement des valeurs g_bar (ou R) des colonnes 3 et 4, sans écart (assert). Unités h70 conservées : les R de la fig. 3 sont pris comme Mpc, et ΔΣ en M☉/pc².
  - **χ² en ΔΣ.** Le facteur g = 4GΔΣ est commun aux données et aux modèles, donc les χ² sont identiques à ceux calculés en g.
  - **ν.** Aucun paramètre n'est ajusté, donc ν = N.
- **Rayons D1/D2.** R = √(G M_gal / g_bar) avec log M_gal = 10,69, soit R de 42 à 2223 kpc. Le seuil g_bar ≥ 7,56e-14 donne 7 points, de 130 à 305 kpc ; le point à g = 7,358e-14 (R = 305 kpc) est exclu.
  - Pour D1, j'ajoute le même découpage (R ≤ 0,3 Mpc, 7 points) à titre d'information.
- **D3.** Quatre tranches de la fig. 3, 60 points. Les milieux log M_* sont 9,4 ; 10,45 ; 10,7 ; 10,9, la convention de mes V 834/835. M_gal = 1,3 M_*. La covariance est complète, entre tranches comprises.
- **Halo.** M_* = M_gal/1,3, inversion de Moster z = 0, c de Dutton–Macciò, R200 sur ρ_crit(0) avec H0 = 67,4. Galaxie moyenne : log M200 = 12,066, c = 8,24, R200 = 222,5 kpc.
- **Modèles 3D.**
  - L : M = g_loi(G M_gal/r²) r²/G.
  - H1/H2 : M_ph(r) jusqu'à R_w, puis M_ph(R_w) + M_NFW(r) − M_NFW(R_w).
  - Λ : M_gal + M_NFW(r), avec un NFW non tronqué.
- **Projection.** *Lecture :* « jusqu'à 20 Mpc » = sphère tronquée à r_max = 20 Mpc.
  - M_cyl(R) = M(r_max)(1 − √(1 − R²/r_max²)) + ∫₀^{arccosh(r_max/R)} M(R ch t)/ch²t dt, sans dérivée de M. La masse ponctuelle centrale est donc incluse exactement.
  - Σ = (dM_cyl/dlnR)/(2πR²), par différences à 5 points. ΔΣ = M_cyl/(πR²) − Σ.
  - Contrôles (`t_tests.py`) : NFW contre Wright–Brainerd, rapport 1,000000 (1,000005 à 3 Mpc, effet de la troncature) ; masse ponctuelle, 1,000000 ; isotherme, ΔΣ = Σ à 2e-4 près.
  - Sensibilité à la troncature : r_max = 10 ou 40 Mpc change les χ² de moins de 0,1.
- **Deux halos.**
  - Spectre : BBKS avec Γ = Ω_m h exp(−Ω_b(1 + √(2h)/Ω_m)) (forme Sugiyama, comme en 837), n_s = 0,965, normalisé à σ8 = 0,811. Croissance ΛCDM : D(0,22) = 0,8897.
  - ξ_lin(r) est calculé par intégrale de Fourier (QAWF), puis w(R) = 2∫₀^{100 Mpc} ξ dπ et w̄(<R).
  - *Lecture :* coordonnées comobiles (R_c = (1+z) R, π_max = 100 Mpc comobiles, ρ̄_m comobile), puis Σ physique = (1+z)² Σ_comobile.
  - Valeurs pour b = 1 : ΔΣ_2h = 0,038 M☉/pc² à 42 kpc, 0,136 à 305 kpc et 0,339 à 2,2 Mpc.
- **Biais de Sheth–Tormen** à z = 0,22 (a = 0,707, p = 0,3, δc = 1,686), M = M200 de Moster, σ(M) sur ρ̄_m comobile.
  - D1/D2, M_gal = 10^10,69 : **ν = 0,883, b = 0,927**.
  - M_gal ± 0,2 dex : b = 0,881 (10,49) et b = 1,023 (10,89).
  - D3, tranches 1 à 4 : b = 0,808 ; 0,895 ; 0,978 ; 1,120.

## 2. Résultats (χ², entre parenthèses χ²/ν)

Δ_H = χ²(H1) − χ²(L).

### D1 — GAMA isolées, log M_gal = 10,69 (N = 15) — juge principal
| | L | H1 | H2 | Λ | **Δ_H** | H2 − L |
|---|---|---|---|---|---|---|
| principal b = 0,927 | 20,70 (1,380) | 19,36 (1,291) | 18,13 (1,208) | 20,51 (1,367) | **−1,34** | −2,57 |
| b = 0 | 18,61 (1,240) | 23,05 (1,536) | 20,47 (1,365) | 24,58 (1,639) | **+4,44** | +1,86 |
| info R ≤ 0,3 Mpc (N = 7), principal | 14,46 | 14,36 | 14,43 | 13,70 | −0,11 | −0,03 |

### D1 — masse ± 0,2 dex
| log M_gal | variante | L | H1 | H2 | Λ | **Δ_H** |
|---|---|---|---|---|---|---|
| 10,49 (b = 0,881) | principal | 20,30 (1,353) | 20,11 (1,341) | 18,40 (1,227) | 25,86 (1,724) | **−0,19** |
| 10,49 | b = 0 | 18,61 (1,240) | 23,66 (1,578) | 20,66 (1,377) | 30,10 (2,007) | **+5,06** |
| 10,89 (b = 1,023) | principal | 21,38 (1,425) | 17,78 (1,185) | 18,30 (1,220) | 16,48 (1,098) | **−3,61** |
| 10,89 | b = 0 | 18,61 (1,240) | 20,46 (1,364) | 19,82 (1,321) | 18,15 (1,210) | **+1,85** |

χ²(L, b = 0) ne dépend pas de M_gal. C'est normal : dans le régime profond, R ∝ √M_gal et ΔΣ_L(g_bar) ne dépend que de g_bar. La légère courbure de la loi ne change pas la 4e décimale.

### D2 — KiDS-bright isolées (b = 0,927)
| | N | L | H1 | H2 | Λ | **Δ_H** | H2 − L |
|---|---|---|---|---|---|---|---|
| entier, principal | 15 | 105,78 (7,052) | 234,08 (15,605) | 154,49 (10,299) | 291,64 (19,443) | **+128,30** | +48,71 |
| entier, b = 0 | 15 | 128,76 (8,584) | 333,46 (22,231) | 236,12 (15,741) | 396,27 (26,418) | **+204,70** | +107,35 |
| R ≤ 0,3 Mpc, principal | 7 | 44,67 (6,381) | 34,10 (4,872) | 43,95 (6,279) | 49,60 (7,086) | **−10,57** | −0,72 |
| R ≤ 0,3 Mpc, b = 0 | 7 | 46,80 (6,686) | 35,88 (5,125) | 46,06 (6,580) | 51,49 (7,356) | **−10,92** | −0,74 |

### D3 — KiDS, quatre tranches de masse (N = 60 ; b par tranche)
| | L | H1 | H2 | Λ | **Δ_H** | H2 − L |
|---|---|---|---|---|---|---|
| principal | 249,30 (4,155) | 311,64 (5,194) | 256,27 (4,271) | 612,05 (10,201) | **+62,34** | +6,97 |
| b = 0 | 258,82 (4,314) | 389,81 (6,497) | 321,74 (5,362) | 671,94 (11,199) | **+130,99** | +62,92 |
| info R ≤ 0,3 Mpc (N = 28), principal | 113,60 | 111,31 | 112,37 | 361,87 | −2,29 | −1,23 |

χ² par tranche, principal (L / H1 / H2 / Λ) :
- tranche 1 : 82,05 / 101,29 / 94,80 / 102,57 ;
- tranche 2 : 64,40 / 91,92 / 62,83 / 120,27 ;
- tranche 3 : 47,41 / 81,34 / 57,23 / 98,73 ;
- tranche 4 : 67,42 / 60,09 / 57,14 / 300,14.

## 3. Verdict

- **D1, principal : Δ_H = −1,34 ≤ +10, donc P2 — PLATEAU NON EXIGÉ.** H1 est légèrement meilleur que L (de 1,3), un écart sans signification.
- En variante b = 0, Δ_H = +4,44 : toujours ≤ 10, donc P1 n'est pas atteint.
- **Stabilité en masse.** Δ_H (principal) vaut −0,19 à 10,49 et −3,61 à 10,89. En b = 0, il vaut +5,06 et +1,85. Le verdict P2 ne change pas, donc pas de P3 par la masse. Seul le signe « H1 meilleur que L » dépend du biais (principal ou b = 0), pas de la masse.
- **D1 contre D2 limitée à R ≤ 0,3 Mpc :** Δ_H = −10,57 (−10,92 en b = 0), donc H1 est meilleur que L. Les deux jeux vont dans le même sens et ne s'opposent pas, donc pas de P3.
- **Verdict V : P2**, plateau non exigé sur D1, avec H1 très légèrement préféré dans le principal.

## 4. Ambiguïtés, lectures et points à signaler

1. **Pouvoir de décision de D1 très faible.** Les quatre modèles, ΛCDM compris, ont χ²/ν entre 1,2 et 1,4 en principal, et tous les écarts sont inférieurs à 6. Le « P2 » de D1 traduit l'absence d'exigence, pas une préférence pour la phase souple tardive.
2. **Les jeux KiDS entiers exigent fortement le plateau :** Δ_H = +128 sur D2 entier et +62 sur D3 (+205 et +131 en b = 0). H2 est intermédiaire : +49 sur D2, +7 sur D3. Toute la différence vient de R > 0,3 Mpc, car limité à R ≤ 0,3 Mpc on a Δ_H = −10,6 (D2) et −2,3 (D3). Le protocole confie le jugement à D1 et ne compare à D2 que sur R ≤ 0,3 Mpc ; ce fort signal KiDS au-delà de 0,3 Mpc n'entre donc pas dans le verdict, mais il est massif. La question de l'isolement KiDS au-delà de 0,3 Mpc (photo-z) est donc décisive pour l'interprétation.
3. **Convention du terme à deux halos.** Variante d'information : ρ̄_m(0) et R physique traités comme comobiles, sans facteur (1+z)², soit une amplitude plus forte d'environ 25 %.
   - D1 principal : Δ_H = +0,84 au lieu de −1,34 (P2 inchangé, mais H1 n'est alors plus meilleur que L).
   - D2 entier : +157 ; D2 R ≤ 0,3 : −10,7 ; D3 : +88.
   - Si E trouve sur D1 un Δ_H positif proche de +1, la cause probable est cette convention.
4. **Troncature de la projection.** J'ai lu « sphère tronquée à 20 Mpc » (et non « ligne de visée ± 20 Mpc »). Les tests à 10 et 40 Mpc changent les χ² de moins de 0,1, donc l'effet est négligeable.
5. **π_max = 100 Mpc** pris comobile ; l'effet est négligeable.
6. **R200 sur ρ_crit(0)**, appliqué aussi aux lentilles à z = 0,22, comme le demande le protocole. Pour M_gal = 10^10,69, 9 points sur 15 sont au-delà de R200 et 6 au-delà de 2 R200.
7. **H1 juste au-delà de R_w.** Le passage au NFW abaisse Σ(R) mais garde la masse enfermée, donc ΔΣ(H1) dépasse un peu ΔΣ(L) près de R ≈ R_w (7,97 contre 7,06 à 229 kpc). C'est un effet réel de la projection, pas un artefact numérique.
8. **D2 limitée.** La coupure g_bar ≥ 7,56e-14 donne 7 points (le point à 7,358e-14 est exclu, R = 305 kpc). Pour D1, la coupure analogue R ≤ 0,3 Mpc donne les mêmes 7 classes.
9. **σ8 et BBKS.** La forme Γ avec correction baryonique de Sugiyama est un choix de V (repris de 837). ξ_lin(8/h Mpc, z = 0) = 0,50.

## 5. Résumé (10 lignes)

1. Biais de Sheth–Tormen principal : b = 0,927 (M200 = 10^12,07 M☉, ν = 0,88, z = 0,22) ; par tranche D3 : 0,81 / 0,89 / 0,98 / 1,12.
2. D1 GAMA principal : χ² L / H1 / H2 / Λ = 20,70 / 19,36 / 18,13 / 20,51 (N = 15) ; Δ_H = −1,34.
3. D1, b = 0 : 18,61 / 23,05 / 20,47 / 24,58 ; Δ_H = +4,44 (P1 non atteint).
4. D1 ± 0,2 dex : Δ_H = −0,19 / −3,61 (principal) et +5,06 / +1,85 (b = 0) ; verdict stable.
5. D2 entier : 105,8 / 234,1 / 154,5 / 291,6 ; Δ_H = +128,3 (b = 0 : +204,7).
6. D2 limitée à R ≤ 0,3 Mpc (7 points) : 44,7 / 34,1 / 44,0 / 49,6 ; Δ_H = −10,6 (b = 0 : −10,9) ; pas d'opposition avec D1.
7. D3 : 249,3 / 311,6 / 256,3 / 612,1 (N = 60) ; Δ_H = +62,3 (b = 0 : +131,0) ; limité à R ≤ 0,3 Mpc : −2,3.
8. **Verdict V : P2, plateau non exigé par D1** ; H1 marginalement meilleur que L en principal (−1,3), pas en b = 0.
9. Réserve : D1 ne discrimine presque rien (tous les modèles ont χ²/ν entre 1,2 et 1,4), alors que KiDS au-delà de 0,3 Mpc exige fortement le plateau (+128, +62).
10. Sensibilités : la convention du 2-halo (sans (1+z)²) fait passer Δ_H(D1) à +0,84 ; la troncature à 10 ou 40 Mpc est négligeable.
