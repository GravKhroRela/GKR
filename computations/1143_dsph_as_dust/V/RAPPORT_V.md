# 1143 — Rapport du vérificateur V : sphéroïdes naines en poussière froide

Travail indépendant, sans lecture de E. Code : `v1143.py` (Q1, Q2, budget de Q3), `v1143_fnx.py` et `v1143_fnx2.py` (Fornax). Sorties : `sortie_v1143.txt`, `sortie_v1143_fnx.txt`, `sortie_v1143_fnx2.txt`.

## Choix de modèle (V)
- **Charge = poussière froide sans collisions** (1106–1107) : halo NFW hérité, de masse M200 d'avant la chute (tableau de Read et al. 2019), en 200ρ_c, h = 0,7.
- **Concentration** : Dutton & Macciò 2014 (NFW, 200c) à z = 0, avec une fourchette de ±0,1 dex. Variante : M200 et c pris au z de chute, z(t_trunc).
- **Marée** : rayon de Jacobi au péricentre de Pace et al. 2022. La Voie lactée est un NFW de 10¹² M⊙ (c = 10) plus 6,5×10¹⁰ M⊙ de baryons. On a trois variantes :
  - (a) troncature franche en r_J ;
  - (b) un pas de la trace de marée de Peñarrubia et al. 2010, pour une cuspide, avec x = M(<r_J)/M200 ;
  - (c) la même trace itérée sur N passages au péricentre.
- **Jeans** : étoiles en Plummer avec a = R_1/2 de Read (variante : rh_sph de la LVDB), masse M* de Read incluse, β = 0 et β = 0,5. σ_los est pondéré par la lumière dans R < 3 R_1/2. Les moyennes globales et dans R < R_1/2 sont aussi dans la sortie.

## Q1 — ρ(150 pc) et pente (en 10⁸ M⊙ kpc⁻³)

| | M200 (10⁹) | c | ρ NFW | ρ (c ± 0,1 dex) | γ NFW | ρ mesuré | γ mesuré | écart (dex) |
|---|---|---|---|---|---|---|---|---|
| UMi | 2,8 | 15,1 | 1,88 | 1,37–2,59 | −1,14 | 1,53 | −0,71 | +0,09 |
| Draco | 1,8 | 15,8 | 1,69 | 1,23–2,30 | −1,17 | 2,36 | −0,95 | −0,15 |
| Sculptor | 5,7 | 14,1 | 2,22 | 1,61–3,07 | −1,11 | 1,49 | −0,83 | +0,17 |
| Sextans | 2,0 | 15,7 | 1,73 | 1,27–2,37 | −1,17 | 1,28 | −0,95 | +0,13 |
| Leo I | 5,6 | 14,1 | 2,21 | 1,61–3,06 | −1,11 | 1,77 | −1,15 | +0,10 |
| Leo II | 1,6 | 16,0 | 1,64 | 1,20–2,23 | −1,18 | 1,84 | −1,50 | −0,05 |
| Carina | 0,8 | 17,2 | 1,36 | 1,00–1,83 | −1,24 | 1,16 | −1,23 | +0,07 |
| **Fornax** | 21,9 | 12,3 | **2,98** | 2,16–4,15 | −1,06 | **0,79** | **−0,30** | **+0,58** |

- **Les sept sphéroïdes à formation stellaire courte sont tous à ±0,2 dex** (écart de −0,15 à +0,17, médiane +0,09). La fourchette sur c (±0,14 dex) couvre toujours la mesure. Pour M200 à ±1σ, on obtient −0,20 à +0,21 dex : Sculptor atteint +0,21 à +1σ et Draco −0,20 à −1σ.
- **Marée** :
  - La troncature franche ne change rien à 150 pc : r_J vaut 4,9 à 7,2 kpc, et 14 kpc pour Fornax.
  - La trace de marée en un pas (x = 0,25–0,46) donne de +0,04 à +0,06 dex. C'est un artefact du ré-ajustement NFW, car une cuspide décapée garde sa densité interne.
  - La trace itérée (x ≈ 0,04–0,07 pour UMi, Draco et Sculptor, qui ont 4 à 5 passages) donne de −0,25 à +0,16 dex et une pente de −1,3 à −1,5. Mais elle fait alors tomber σ à 6,7–6,9 km/s pour UMi et Draco, contre 8,9–9,6 observés. **Le décapage fort est donc exclu par les dispersions.** On retient (a), avec (b) en équivalent.
  - La variante au z de chute donne +0,36 dex pour UMi et Sculptor (chute à z ≈ 5), mais elle est peu physique : la concentration d'un sous-halo ne garde pas la valeur du z de chute.
- **Pentes** : la poussière froide prédit γ(150 pc) entre −1,11 et −1,24. Les mesures sont plus plates de 0,3 à 0,4 pour UMi (−0,71) et Sculptor (−0,83), et de 0,2 pour Draco et Sextans (−0,95). Elles sont égales ou plus raides pour Leo I, Carina et Leo II (−1,15 à −1,50). Le fichier ne donne pas les erreurs sur γ, et la pente à 150 pc est notoirement mal contrainte par Gravsphere : je ne conclus pas sur sa significativité.

## Q2 — Dispersions (km/s, NFW hérité non tronqué, R < 3 R_1/2)

| | β = 0 | β = 0,5 | c −0,1 / +0,1 dex | rh LVDB, β = 0 | observé | ρ150 impliqué par σ_obs |
|---|---|---|---|---|---|---|
| UMi | 8,19 | 8,36 | 7,1 / 9,5 | 9,24 | 8,86 ± 0,27 | 2,21 (Read 1,53) |
| Draco | 8,28 | 8,44 | 7,2 / 9,5 | 7,89 | 9,55 ± 0,26 | 2,25 (2,36) |
| Sculptor | 10,86 | 11,08 | 9,4 / 12,5 | 9,98 | 9,2 ± 1,1 | 1,57 (1,49) |
| Sextans | 11,79 | 11,93 | 10,5 / 13,2 | 10,80 | 7,9 ± 1,3 | 0,78 (1,28) |
| Leo I | 10,66 | 10,87 | 9,3 / 12,2 | 10,36 | 9,29 ± 0,26 | 1,63 (1,77) |
| Leo II | 7,58 | 7,73 | 6,6 / 8,7 | 7,13 | 7,53 ± 0,39 | 1,61 (1,84) |
| Carina | 7,58 | 7,70 | 6,6 / 8,6 | 7,56 | 6,6 ± 1,2 | 1,03 (1,16) |
| **Fornax** | **19,04** | 19,38 | 16,8 / 21,6 | 18,93 | **12,1 ± 0,2** | 1,06 (0,79) |

- L'anisotropie change σ de moins de 2 % dans cette ouverture, car le viriel ne dépend pas de β pour le total.
- Les dispersions des sphéroïdes courts sont reproduites à mieux que 15 % (soit ≤ 0,1 dex sur c) : UMi −8 %, Draco −13 %, Sculptor +18 % (1,5σ), Leo I +15 %, Leo II +1 %, Carina +15 % (0,8σ). Les erreurs de mesure sont bien plus petites que l'incertitude du modèle (±15 % sur σ pour ±0,1 dex sur c).
- **Sextans fait exception : +49 % (+3σ).** Il faudrait c de −0,2 dex ou un M200 plus bas. Le ρ150 impliqué par σ (0,78) est 0,21 dex sous celui de Read : notre Plummer avec R_1/2 = 0,695 kpc n'est pas le modèle de Gravsphere.
- En sens inverse, le ρ150 qu'implique σ_obs avec la forme NFW retombe à ±0,2 dex sur celui de Read pour 6 sphéroïdes sur 7 (UMi +0,16, Sextans −0,21).

## Q3 — Fornax

**Écart de la poussière froide sans chauffage** :
- ρ150 est trop fort de +0,58 dex (+0,54 à +0,60 pour M200 à ±1σ) ;
- la pente est de −1,06 contre −0,30 mesuré ;
- σ est trop fort de +57 % (19,0 contre 12,1 km/s).

Le décapage est sans effet, car r_J ≈ 14 kpc au péricentre de 77 kpc. Une cuspide qui reproduit σ demande M200 ≈ 1,4×10⁹ M⊙, 16 fois moins que la masse d'appariement d'abondance, et donne encore ρ150 = 1,57 (+0,30 dex) avec une pente de −1,19.

**Creusement par la formation stellaire** : en phase poussière, la charge est de la matière froide sans collisions à gravité ordinaire. Elle répond aux fluctuations du potentiel des baryons comme le CDM (Pontzen & Governato), sans rien qui l'en protège. La cohésion des rotors (κ) n'y agit pas, puisque λ = 0.

**Énergie** :
- Énergie à fournir (viriel, E = W/2, halo tronqué en r_J), pour passer d'un NFW à un coreNFW (Read 2016, n = 1, r_c = 1,75 R_1/2 = 1,24 kpc) : **ΔE ≈ 1,3×10⁵⁴ erg** (1,6×10⁵⁴ si l'on intègre jusqu'à 3 kpc). Ce cœur donne ρ150 = 0,54 (−0,17 dex) et une pente de −0,07, contre 0,79 et −0,30 mesurés.
- Énergie de liaison de la cuspide dans le kpc interne (½∫ρ|Φ|dV) : ≈ 1,9×10⁵⁵ erg. La masse de la cuspide vaut 2,3×10⁸ M⊙ sous 1 kpc.
- Supernovæ : M* = 4,3×10⁷ M⊙, soit ≈ 7×10⁷ M⊙ formés, d'où (5,5–7,2)×10⁵ SN et **(5,5–7,2)×10⁵⁶ erg**.
- **Efficacité de couplage requise : ε ≈ 0,2 %.** Même l'énergie de liaison totale du kpc interne ne représente que 3 % de l'énergie des supernovæ.
- **Le cœur qui ramène aussi σ à 12,1 km/s** coûte davantage : r_c ≈ 5 R_1/2 à c nominal, ou 3 R_1/2 avec c −0,1 dex. Il faut alors ΔE ≈ (2,6–11)×10⁵⁴ erg, soit **ε ≈ 0,4–1,6 %**. Mais ρ150 tombe à 0,14–0,23 au lieu de 0,79. Le modèle simple (coreNFW + DM14 + M200 d'appariement) ne reproduit donc pas à la fois ρ150 et σ de Fornax. Cela tient au M200 d'appariement, à la forme du cœur et au profil stellaire (non Plummer), pas à l'énergie.
- **Énergie disponible aussi pour les autres sphéroïdes** : ε requis ≈ 0,05–0,3 %, et 3 % pour Sextans. L'énergie ne fait donc pas le partage. Ce qui le fait, c'est la durée de la formation stellaire comparée au temps dynamique, comme chez Read et al. : n = tanh(0,04 t_SF/t_dyn) ≈ 1 pour Fornax, qui a formé des étoiles jusqu'à il y a 1,75 Gyr. Les sept autres ont arrêté tôt (2,8 à 12,4 Gyr), ou ont formé trop peu.

## Critères
- **C1 : OUI.** La poussière froide héritée reproduit ρ(150 pc) des sept sphéroïdes courts à ±0,2 dex (écart de −0,15 à +0,17 dex, sans paramètre libre ajusté). Leurs dispersions sont reproduites à ≲ 15 %, sauf Sextans (+49 %). Réserves :
  - les pentes mesurées d'UMi et de Sculptor sont plus plates que la cuspide de 0,3 à 0,4 ;
  - les M200 sont des a priori d'appariement d'abondance (ΛCDM) ;
  - à ±1σ sur M200, Sculptor et Draco touchent la limite de ±0,2 dex.
- **C2 : écart sans chauffage de +0,58 dex sur ρ150, de 0,76 sur la pente et de +57 % sur σ. Chauffage suffisant en énergie : OUI.** Il faut ε ≈ 0,2 % des supernovæ pour le cœur de Read (r_c = 1,75 R_1/2), et ≲ 2 % pour un cœur assez grand pour aussi ramener σ. Réserve : la condition d'énergie est nécessaire mais pas suffisante. Elle est aussi remplie par les sphéroïdes cuspidés, si bien que c'est la durée de formation stellaire qui fait le tri. Et ρ150 et σ ne sont pas reproduits ensemble par notre modèle à un paramètre de cœur.
- **C3 : OUI, remplacer.** La phrase actuelle est fausse sur les deux points :
  - Fornax n'est pas décrite « par la loi », car dans le domaine de la Voie lactée elle n'est pas polarisée (1106) ;
  - un mécanisme existe : c'est celui de toute matière froide sans collisions.

  Proposition :

  > **Galaxies naines.** Dans le domaine de la Voie lactée, la charge des sphéroïdes est une poussière froide sans collisions (section~\ref{sec:phases}). Leur halo hérité (M200 d'avant la chute par appariement d'abondance~\cite{read2019}, concentration de Dutton--Macciò~\cite{dutton2014}) donne la densité à 150 pc des sept sphéroïdes à formation stellaire brève (Ursa Minor, Draco, Sculptor, Sextans, Leo~I, Leo~II, Carina) à $0{,}2$~dex près, et leurs dispersions à $\lesssim15\,\%$, sauf Sextans ($+50\,\%$) \st{C}. Fornax, qui a formé des étoiles jusqu'à il y a $\sim2$~Gyr, serait $0{,}6$~dex trop dense au centre en poussière froide. Comme toute matière froide sans collisions, sa charge est creusée par les fluctuations du potentiel dues aux sursauts de formation d'étoiles, ce qui ne demande que $0{,}2$ à $2\,\%$ de l'énergie de ses supernovæ \st{Ca}. Le partage entre sphéroïdes cuspidés et Fornax est donc réglé, comme dans $\Lambda$CDM avec rétroaction, par la durée de la formation stellaire, et non par la phase de la charge~; il hérite des incertitudes de l'appariement d'abondance. La dispersion de Pal~14 ($0{,}38 \pm 0{,}12\,\mathrm{km\,s^{-1}}$) est compatible avec une réponse newtonienne \st{I}.

  Corollaire : il faut retirer de la section des questions ouvertes le renvoi « aucun mécanisme de l'action ne produit encore ce partage ».

## Réserves (V)
1. Les M200 d'avant la chute sont des valeurs d'appariement d'abondance (Read et al. 2017/2019), c'est-à-dire un a priori ΛCDM. L'accord de Q1 teste la cohérence de la poussière héritée avec ces masses, pas leur origine dans la GKR.
2. La variante au z de chute (+0,36 dex pour UMi et Sculptor) n'est pas retenue. Si la concentration d'un sous-halo restait celle du z de chute, deux sphéroïdes sortiraient de ±0,2 dex.
3. Le modèle de marée reste approximatif : r_J circulaire au péricentre, traces de Peñarrubia ré-ajustées en NFW.
4. Q3 est un budget d'énergie (viriel), pas une simulation de la réponse non adiabatique.
5. Les étoiles sont en Plummer, avec σ constant pour la comparaison. Le Sextans de la LVDB (7,9 km/s) et celui de Read peuvent différer.
