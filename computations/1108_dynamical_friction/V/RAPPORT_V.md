# 1108 — Rapport du vérificateur V : frottement dynamique dans un halo polarisé

Travail indépendant (rien lu dans `E/`). Codes : `v1108.py` (milieu, relation de dispersion, log généralisé), `q2.py` (force), `q34.py` et `q3b.py` (temps de fusion, Nuages, barres, MOND). Unités : kpc, km/s, M⊙ ; a0 = 3493 (km/s)²/kpc.

**Verdict : OUI.** Le frottement de la GKR est celui de Chandrasekhar dans un milieu **froid**, de densité égale à la densité fantôme. On trouve F_GKR/F_ΛCDM ≈ 2,1–2,3 à 50 kpc, et 1,8–2,8 entre 20 et 200 kpc, selon le modèle de halo de ΛCDM. La GKR tombe nettement **du côté ΛCDM**, avec un freinage plus fort encore. Elle est très loin de MOND, où le freinage vaut ≲ 0,06 fois celui de ΛCDM.

## Q1 — Réponse linéaire (D)

Force par unité de masse sur la charge de l'hôte (soutien par domaine, eq:gp, 𝒰1' = p + 𝒱') : f = g_b + g_c − 𝒰1'(|g_c|)ĝ_c + κ∇²g_c + g_s.

On linéarise autour de l'état au repos, avec δρ = −∇·(ρξ) et δg_c = 4πGρ0 k̂(k̂·ξ) (onde plane, WKB) :

- **La gravité propre de la perturbation est exactement compensée** par la partie linéaire p du soutien, car δ(p p̂) = δg_c. Il n'y a donc pas d'instabilité de Jeans.
- Il reste la raideur anisotrope de 𝒱, avec ν∥ = 𝒱''(p_h) et ν⊥ = 𝒱'(p_h)/p_h, ainsi que la cohésion.
- La relation de dispersion s'écrit :

  **ω²(k) = 4πGρ0 [ν∥μ² + ν⊥(1−μ²) + κk²]**, avec μ = k̂·p̂.

- Pour un milieu isotrope, on retrouve ω² = 4πGρ0(𝒰1''−1) de l'article.
- Les modes transverses ont une fréquence nulle et ne créent pas de δρ.

Fréquences propres à grande longueur d'onde, comparées à la fréquence circulaire Ω (loi GKR, baryons de la Voie lactée réalistes) :

| r (kpc) | ν∥ | ν⊥ | ω⊥/Ω | ω∥/Ω | V/ω⊥ (kpc) | c_κ = (4πGρκ)^½ (km/s) |
|---|---|---|---|---|---|---|
| 2 | 44 | 5,0 | 1,26 | 3,7 | — | 17 |
| 8 | 4,8 | 1,43 | 0,95 | 1,74 | — | 6,7 |
| 20 | 1,21 | 0,50 | 0,63 | 0,98 | 27 | 2,7 |
| 50 | 0,39 | 0,18 | 0,41 | 0,60 | 103 | 1,1 |
| 100 | 0,18 | 0,089 | 0,29 | 0,42 | 290 | 0,55 |
| 200 | 0,089 | 0,044 | 0,21 | 0,29 | 830 | 0,27 |

(Les valeurs de V/ω⊥ sont celles du modèle du protocole, V_c = 200 km/s.)

Ce sont des oscillateurs locaux, de période 0,1 à 5 Gyr, ce qui confirme l'annexe F. La cohésion ajoute une très faible dispersion : la vitesse critique de Landau vaut c_κ ≈ 0,3–17 km/s, très inférieure aux vitesses orbitales. Le terme quantique est négligeable pour mc² ≳ 4×10⁻³ eV.

**Coupure du transfert d'énergie.** Il y a résonance si k·V = ω_k, c'est-à-dire si k ≥ ω⊥/(V² − c_κ²)^½ pour une orbite circulaire (V ⊥ p̂), ou k ≥ ω∥/V pour une orbite radiale.

- La longueur de coupure V/ω0 vaut 1,3 r à 20 kpc et 4 r à 200 kpc. Elle dépasse donc la taille du système dès r ≳ 20 kpc.
- **Le rappel du soutien ne coupe presque rien** : ln Λ_GKR = ln(min(r, V/ω0)/b_min) ≈ ln(r/b_min), comme dans ΛCDM.

## Q2 — Force de freinage (D/Ca)

**Calcul en réponse linéaire (Fourier).** Pour une masse ponctuelle dans le milieu uniforme, la réponse vaut δρ_k = 4πGMρ0/(ω_k² − (k·V + i0)²). La partie dissipative donne :

F = 4πG²M²ρ0/V² × L, avec L = ∫_{k_min}^{1/b_min} dk / [k (1 + 4πGρ0(ν∥−ν⊥)/(k²V²))^½]

- La formule est fermée pour V ⊥ p̂. Elle est vérifiée par une intégration 3D numérique : 3,8683 contre 3,8679.
- Dans un milieu infini, L = 4,60 ; la formule de Bohr ln(V/ω⊥b) donne 4,81.
- Avec la coupure géométrique 1/r, **L et la formule de Bohr coïncident à 4 % près** pour toute la gamme 20–200 kpc.
- Pour une orbite radiale, L est 1–18 % plus grand.

**Différence avec ΛCDM : la seule différence est cinématique.** Le milieu de la GKR est froid (σ_p < 0,12 V_c, X > 5,9, facteur de vitesse égal à 1). Dans un halo isotherme de ΛCDM sur orbite circulaire, X = 1 et χ = erf(1) − 2e⁻¹/√π = 0,428. À densité égale (c'est exactement le cas dans le modèle du protocole, où ρ_c = V_c²/4πGr²), on a donc F_GKR/F_ΛCDM = L/(0,428 ln Λ).

| r (kpc) | Protocole (V_c = 200, SIS) | Loi GKR / SIS à 200 km/s | Loi GKR / NFW 10¹² (c = 10, σ de Jeans) |
|---|---|---|---|
| 20 | 2,21 | 1,77 | 1,75 |
| 50 | **2,30** | **2,09** | **1,90** |
| 100 | 2,32 | 2,21 | 2,25 |
| 200 | 2,33 | 2,27 | 2,77 |

Ces rapports sont indépendants de b_min (1 ou 3 kpc). Ce sont des rapports de forces dans la même approximation : l'imprécision propre à la formule de Chandrasekhar (logarithme, sillage non linéaire pour le Grand Nuage, b_90 ≈ 6 kpc) se simplifie en grande partie.

**À 50 kpc, F_GKR/F_ΛCDM = 2,1 ± 0,2, nettement en deçà du facteur 2 d'incertitude demandé.** Le modèle de Voie lactée utilisé est : V_c = 200 km/s plate et M_b = 6×10¹⁰ M⊙ ponctuelle (protocole) ; ou la loi GKR avec un bulbe de Hernquist de 10¹⁰ M⊙ (a = 0,6 kpc) et un disque exponentiel de 5×10¹⁰ M⊙ (R_d = 2,6 kpc), ce qui donne V_c = 182 km/s à 50 kpc.

## Q3 — Temps de fusion (Ca)

On utilise t = r²V_c/(2C G M ln Λ), avec C = 0,428 pour ΛCDM (formule 1,17) et C = 1 pour la GKR. On en tire **t_GKR = 0,43 t_ΛCDM**. M_hôte = 10¹² M⊙ et ln Λ = ln(1 + M_h/M_s).

| M_s/M_h | t_ΛCDM (100 kpc) | t_GKR (100 kpc) | t_ΛCDM (r200 = 206 kpc) | t_GKR (r200) | BK08, circulaire, depuis r_vir | BK08 × 0,43 |
|---|---|---|---|---|---|---|
| 1/3 | 1,2 | 0,5 | 4,9 | 2,1 | 6,1 | 2,6 |
| 1/10 | 2,2 | 0,95 | 9,4 | 4,0 | 16,8 | 7,2 |
| 1/30 | 4,6 | 2,0 | 19,8 | 8,5 | 49 | 21 |
| 1/100 | 11,5 | 4,9 | 49 | 21 | 174 | 74 |
| 1/1000 | 77 | 33 | 327 | 140 | 2300 | 990 |

Temps en Gyr. Pour BK08, on a pris τ_dyn = r200/V200 = 1,40 Gyr, A = 0,216, b = 1,3, c = 1,9.

Avec une décroissance numérique, un logarithme dépendant de r, la loi GKR et un hôte NFW, le rapport t_ΛCDM/t_GKR vaut 2,0 (depuis 100 kpc) et 2,3 (depuis 200 kpc), pour tous les rapports de masse.

Satellites nommés (orbite circulaire au rayon actuel) :

| Satellite | M (M⊙) | r (kpc) | t_ΛCDM (Gyr) | t_GKR (Gyr) |
|---|---|---|---|---|
| Grand Nuage | 1,4e11 | 50 | 0,45 | 0,19 |
| Petit Nuage | 5e9 – 2e10 | 62 | 7,7 – 2,6 | 3,3 – 1,1 |
| Sagittaire, masse actuelle | 4e8 | 18 | 5,5 | 2,4 |
| Sagittaire, progéniteur | 1e10 | 60 | 4,2 | 1,8 |
| Fornax, masse actuelle | 1e9 | 147 | 166 | 71 |
| Fornax, avant la chute | 2e10 | 147 | 15 | 6,3 |

Par rapport au temps de Hubble :

- dans la GKR, les rapports ≥ 1/30 fusionnent en moins d'un temps de Hubble depuis r200 ;
- dans ΛCDM, il faut des rapports ≥ 1/10 environ ;
- Fornax et les petits sphéroïdes survivent dans les deux cas.

## Q4 — Observations

**Barres (résonances de 2 à 8 kpc, Ω_b = 38 km/s/kpc, forçage 2Ω_b vu par une charge au repos).**

- La bande [ω⊥, ω∥] contient 2Ω_b à 4–5 kpc, à l'intérieur de la corotation : il y a absorption résonante.
- En deçà de 3 kpc, la réponse est adiabatique (V/ω⊥ < b_min) et le freinage s'annule.
- ρ_c ≈ ρ_NFW à 2–8 kpc, à 10 % près, par coïncidence.
- Le proxy de Chandrasekhar donne F_GKR/F_ΛCDM ≈ 2,9 / 2,4 / 1,9 / 1,25 à 4 / 5 / 6 / 8 kpc.

Les barres sont donc freinées **au moins comme dans ΛCDM**. Ce point est moins sûr (facteur ~3), car le freinage d'une barre dans ΛCDM est résonant et non local. La GKR ne reproduit pas les barres rapides de MOND.

**Nuages de Magellan.**

- Les halos du Grand et du Petit Nuage sont des poussières à autogravité ordinaire (une seule polarisation par milieu, 1106–1107). Leur freinage mutuel est donc **identique à celui de ΛCDM**, ce qui est l'ingrédient même du conflit d'Oehm & Kroupa 2024 ([arXiv:2403.17999](https://arxiv.org/abs/2403.17999)). Ces auteurs excluent à plus de 6σ (probabilité < 10⁻⁹) les solutions avec halos de ΛCDM.
- Le freinage par la Voie lactée y est en plus multiplié par ≈ 2.
- Intégration rétrograde (Voie lactée fixe, Grand Nuage ponctuel de 1–1,4×10¹¹ M⊙, v_r = 64 km/s, v_t = 314 km/s) :
  - GKR : apocentre de 410–480 kpc il y a 3,4–4,0 Gyr, soit une première chute depuis l'extérieur du domaine (r_ex ≈ 360 kpc) ;
  - sans freinage, l'orbite est liée (apocentre de 236 kpc, période de 3,7 Gyr) ;
  - NFW 10¹² : orbite non liée sur 6 Gyr.
- La GKR **hérite donc de la tension d'Oehm & Kroupa** (si elle est confirmée) au lieu de la lever, comme MOND le ferait.

**Taux de fusion.** Le taux d'arrivée des halos est celui de ΛCDM (cosmologie linéaire identique), et le temps de freinage est divisé par ≈ 2,3. On attend donc des fusions de type ΛCDM, un peu plus rapides : galaxies plus massives et appauvries en satellites massifs, et non le faible taux de MOND.

**MOND (sans halo, freinage par les seuls baryons).** À 50 kpc :

- densité du gaz chaud : 1,1×10⁻⁶ M⊙/pc³ ;
- densité du halo stellaire : 1,6×10⁻⁷ M⊙/pc³ ;
- densité du halo isotherme : 3,0×10⁻⁴ M⊙/pc³.

Même avec un gain de MOND de (a0/g_N)^½ ≈ 6, F_MOND/F_ΛCDM ≲ 0,06.

**Conclusion de Q4 : la GKR est de type ΛCDM, et même au-dessus de ΛCDM, pour les satellites, les Nuages, les barres et les fusions.**

## Réserves

1. Le calcul est local (WKB, milieu uniforme) avec une coupure géométrique r. Le couplage des modes transverses de fréquence nulle au gradient ρ0′ (δρ = −ξ·∇ρ0) n'est pas traité.
2. Le bilan d'impulsion de l'Étage II reste à écrire (réserve de 1100) : la réaction du sillage est en partie portée par le soutien.
3. La charge doit être froide (σ_p < 0,12 V_c, voie de collisions de l'article). Une composante normale chaude et uniforme ajouterait un terme de type Chandrasekhar avec χ < 1, sans changer la conclusion.
4. Le sillage non linéaire et la perte de masse des satellites sont traités comme dans ΛCDM (communs aux deux cas, donc sans effet sur le rapport). Les masses de Sagittaire et de Fornax sont incertaines d'un facteur ~10, ce qui se répercute linéairement sur t.
