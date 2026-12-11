# 1141 — RAPPORT V : barres géantes précoces (M1149-BSG-z5, z = 5,102)

V, vérificateur indépendant. Aucun fichier de E/ n'a été lu. Sources lues : PROTOCOLE.md ; article v26_2 (loi, loi d'aire, couche Σ_c, paragraphe frottement/oscillateurs/barres) ; BILAN 1108, 1112, 1113, 1115 (et RAPPORT_V 1115 pour la loi d'échelle η), 1121. Pas de web : les références de simulations citées plus bas le sont **de mémoire** et marquées (m).

Fichiers : `v1141.py` → `out_v1141.txt` (loi, décompositions, Q1–Q4) ; `v1141b.py` → `out_v1141b.txt` (parts de la charge, seuils Σ0, plafond) ; `v1141c.py` → `out_v1141c.txt` (branche B, illustrative) ; `v1141d.py` → `out_v1141d.txt` (indice de Sérsic des décompositions).

## 0. Modèle et hypothèses

- Loi : g = g_b + q, 𝒱'(q) = g_b, a0 = 3493 (km/s)²/kpc. Vérifiée : q → √(a0 g_b) en champ faible ; q/a0 = 0,672 ; 0,866 ; 0,973 pour g_b/a0 = 1 ; 3 ; 10. a0/2πG = 129,3 M☉/pc², a0/4πG = 64,6.
- Dans le plan : **forme de champ** (1121) g_R = ν(|W0|) g_bR, |W0| = √(g_bR² + (2πGΣ_d)²), et forme algébrique pour contrôle (écarts ≤ 0,01 sur ε).
- Baryons : log M* = 10,30 / 10,45 / 10,60 ; disque exponentiel mince + bulbe de Hernquist (R_e,b = 0,6 ou 1,0 kpc), B/T = 0 ; 0,2 ; 0,35 ; 0,5, R_d choisi pour que R_e projeté = 2,61 kpc. Gaz en disque exponentiel, f_g = M_g/(M*+M_g) = 0–0,6, R_d,gaz = 1 ou 1,5 R_d,*. 147 modèles.
- **Plage raisonnable** : un ajustement de Sérsic aux profils composés donne n ≈ 1,8–2,3 pour B/T = 0,2, ≈ 3,3 pour B/T = 0,35 (R_e,b = 1) et n > 8 pour B/T = 0,5 ou B/T = 0,35 avec R_e,b = 0,6. **n = 2,37 correspond à B/T ≈ 0,2–0,3** ; B/T = 0,5 est hors plage (gardé comme extrême). La barre elle-même contribue à n.
- État de la charge à z = 5 : galaxie de V ≳ 200 km/s, donc polarisée dès z ≳ 7 et charge condensée, froide, au repos (1112). La loi est l'équilibre unique (énergie convexe) ; une charge héritée en excès est repoussée au bord (article, 20–100 Myr). **Branche A** (retenue) : la loi tient au rayon du disque. **Branche B** (illustrative, § 2.3) : centre rendu non polarisable par un excès de charge.

## Q1 — Régime de la charge pendant la formation de la barre (D, C)

Charge au repos ⇒ la barre la force à 2Ω_p. Partie ronde : ω⊥² = 4πGρ_c 𝒱'(q)/q, ω∥² = 4πGρ_c 𝒱''(q) ; couche : ω_L² = s·2πGΣ_c·k (k = 2/R). En champ fort, (ω⊥/Ω)² = (g_b/g)(2 + d ln q/d ln r) → ω⊥ ≈ 1,2–1,4 Ω, tandis que 𝒱'' diverge vers a0 : ω∥ ≈ 2,5–3 Ω (jusqu'à 10 Ω au centre).

Barre de demi-longueur 2,25 kpc (longueur totale 4,5), R_CR = 1,2 R_bar = 2,7 kpc : Ω_p = 65–76 km/s/kpc, 2Ω_p = 130–152, période de motif 81–95 Myr. Pour R_bar = 4,5 kpc : Ω_p = 34–41.

| Résonance ω = 2Ω_p (R_bar = 2,25) | ronde ⊥ | ronde ∥ | couche ⊥ | couche ∥ |
|---|---|---|---|---|
| rayon (kpc), 4 modèles | 1,4–1,7 | 3,3–3,9 | 1,1–1,7 | 2,9–3,8 |
| (R_bar = 4,5) | 3,0–3,2 | 5,2–6,2 | 2,4–2,9 | 4,3–5,7 |

**Réponse : aucun des deux régimes purs.** Sous ~1,4 kpc, ω > 2Ω_p dans les deux polarisations : la charge suit en fantôme adiabatique. Dans la région de la barre, la réponse radiale (∥) est adiabatique et la tangentielle (⊥) déjà lente. Des coquilles résonantes absorbent entre 1,1 et 3,9 kpc. Au-delà de ~4–6 kpc, le milieu est lent. C'est la même structure qu'en 1115 pour la Voie lactée, comprimée d'un facteur ~2.

**Poids de l'effet.**
- En régime fantôme, l'amplification de l'autogravité de la perturbation vaut 1 + 1/𝒱'' = 1,03–1,05 (∥) et ν = 1,09–1,28 (⊥) dans la barre (≤ 1,5 à 4,5 kpc).
- ρ_c ≈ 0,04 M☉/pc³ à 2,7 kpc, contre ρ_b(plan) ≈ 0,4–1 M☉/pc³ (h = 0,1 R_d), soit 4–10 % (≲ 20 % pour un disque épais).

Le régime de la charge change donc la croissance de la barre de ≲ 10–20 %. Son effet réel est le **frottement après formation** (Q4).

## Q2 — Part de la charge dans la gravité au rayon du disque (D pour le plafond, C pour les valeurs)

- **Plafond (D, sans équilibre ni symétrie)** : M_c(<r) ≤ a0 r²/G, soit 5,5e9 M☉ sous R_e = 2,61 kpc (Σ moyen ≤ a0/πG = 259 M☉/pc²) et 16e9 sous 4,5 kpc. La part de la charge dans le champ vaut au plus a0/(g_b + a0).
  - N.B. : le « ~190 M☉/pc² » du protocole ne figure pas dans l'article (qui donne 64,6 pour le flux, 129 pour la couche, ρ0r0 ≤ 508 pour un Burkert, 259 en moyenne sous r) ; je ne l'utilise pas.
- **À la loi** (log M* = 10,45 ; tous modèles entre parenthèses) :
  - charge sous R_e : 4,6–5,3e9 M☉, soit 85–96 % du plafond. La loi sature presque la loi d'aire ;
  - f_c(R_e) = 0,09–0,23 (0,06–0,31) ;
  - f_c(2,25 kpc) = 0,08–0,20 (0,06–0,27) ;
  - f_c(2,2 R_d) = 0,11–0,36 pour B/T ≤ 0,35 (0,09–0,56 avec B/T = 0,5, où 2,2 R_d ≈ 7,7 kpc).
- Couche dans le plan : Σ_c ≤ 54 M☉/pc² (plafond 129 non atteint), pour Σ_d(0) = 180–1850 M☉/pc².
- Fraction de disque à 2,2 R_d (V_d²/V², disque = étoiles + gaz, loi de champ) : **0,72–0,92 (B/T = 0), 0,53–0,83 (0,2), 0,38–0,75 (0,35)**, contre 1,00 / 0,80–0,93 / 0,64–0,87 en newtonien. Les critères usuels de disque maximal (f_d ≳ 0,5–0,75) sont atteints dans presque toute la plage raisonnable.
- **Stabilisation : non.** La loi déplace ε de +0,02 à +0,21. Elle ne fait franchir 1,1 que dans **1 modèle sur 147** (log M* = 10,30, B/T = 0,5, hors plage). Dans un disque compact et massif, la charge ne peut pas porter la gravité dominante sous R_e : c'est une conséquence directe de la loi d'aire.

### 2.3 Branche B (I, illustrative)
Un contenu hérité de type NFW (M_h = 3e11–1e12, c = 3–4, sans contraction) donnerait 12–20e9 M☉ sous R_e, soit 2–4 fois le plafond. Selon l'article, une charge en excès est expulsée vers le bord et la loi s'établit (branche A). Si au contraire le centre était forcé non polarisable, la charge serait une poussière ordinaire. On aurait alors ε = 0,72–1,65 et f_d(2,2 R_d) = 0,18–0,76 : stabilité **dépendante** du halo et de B/T. Je retiens la branche A, conforme à l'article (énergie convexe, convergence 1111). Le temps d'expulsion à z ≈ 5–7 n'est pas recalculé ici (O).

## Q3 — M1149-BSG-z5 (C)

### ELN, ε = V_max/√(G M_d/R_d), loi de champ (147 modèles)

| B/T | ε (loi) | ε (newtonien) | f_d(2,2 R_d) loi | ε < 1,1 | ε < 0,9 |
|---|---|---|---|---|---|
| 0 | 0,65–0,75 | 0,62 | 0,72–0,92 | 100 % | 100 % |
| 0,2 | 0,68–0,87 | 0,65–0,70 | 0,53–0,83 | 100 % | 100 % |
| 0,35 | 0,72–1,02 | 0,68–0,97 | 0,38–0,75 | 100 % | 74 % |
| 0,5 (hors plage) | 0,78–1,66 | 0,70–1,63 | 0,21–0,64 | 62 % | 19 % |

- Le gaz rend le disque plus instable (ε décroît avec f_g) : il ajoute de la masse de disque et pousse g vers le champ fort, où la part de la charge décroît.
- Seuil d'un disque exponentiel pur sous la loi : ε ne dépend que de x0 = 2πGΣ0/a0. On a ε = 1,1 à **Σ0 ≈ 143 M☉/pc²** (x0 = 1,11) et ε = 0,9 à 398 M☉/pc² (x0 = 3,1). M1149 a Σ0,* ≈ 580–1850 M☉/pc² pour B/T ≤ 0,35 (le gaz s'y ajoute), loin au-dessus.

### Temps de croissance
- T_rot(2,2 R_d) = 2π·2,2R_d/V : **72–200 Myr** (B/T ≤ 0,35) ; V(2,2 R_d) ≈ 180–290 km/s.
- Une barre de disque maximal froid croît en quelques rotations, ~3–10 T_rot selon f_d (m : Fujii et al. 2018 ; Bland-Hawthorn et al. 2023). Avec ln(0,3/10⁻³) ≈ 6 e-folds de ~0,5–1 T_rot, cela fait 0,2–1,2 Gyr, et plutôt 0,2–0,8 Gyr pour f_d ≳ 0,6.
- Temps disponible : âge 1,1–1,2 Gyr, mais **M*/SFR = 0,20 Gyr** : la moitié des étoiles a ≲ 0,2–0,3 Gyr. La barre a donc eu de l'ordre de 0,3–0,8 Gyr, soit 2–10 rotations. Une barre précoce est compatible si le disque stellaire est assez froid.

### Physique des baryons et part de la GKR

**Ce qui relève des baryons (dominant) :**
- B/T ; f_g ; épaisseur ; σ/V (disques chauds et turbulents) ; fusions ; afflux de gaz.
- Toomre à 2,2 R_d, pour σ_R/V = 0,1 ; 0,2 ; 0,3 :
  - newtonien : Q = 0,4–0,6 ; 0,8–1,2 ; 1,25–1,8 ;
  - loi : Q = 0,6–1,0 ; 1,1–2,0 ; 1,7–3,1.
- Un disque à σ/V ≳ 0,3 (Q ≳ 2) ralentit ou empêche la barre (m : Athanassoula & Sellwood 1986 ; effets d'épaisseur et de gaz, Athanassoula et al. 2013). La fraction observée de 3–7 % à z ≈ 3,5 (indicative, limite basse : résolution ~0,6–1 kpc à z = 5, décalage de bande) doit donc s'expliquer par les baryons et par la détection.

**Ce qui relève de la GKR (secondaire) :**
1. La loi d'aire limite la part sombre à ≲ 0,3 sous R_e. Le disque est maximal **quel que soit l'état de la charge** (D, branche A).
2. La loi relève κ de 17–31 % à σ fixé, et X_2 de 2,1 → 3,9 (B/T = 0,35) ou de 1,6 → 2,3 (disque pur). C'est un effet stabilisant modeste, sans renverser ε.
3. Le fantôme adiabatique interne amplifie la perturbation de ≲ 5 % (∥).
4. Le frottement de la charge froide (Q4) n'empêche pas la barre de se former. Dans l'image de l'échange de moment cinétique, un absorbeur aide plutôt la croissance séculaire (m : Athanassoula 2002).

## Q4 — Prédiction distinctive ? (C, I)

- **Frottement** (loi d'échelle de 1115, η = 0,026 (g/a0)^−0,61, appliquée hors de son calibrage, I) :
  - à R_CR, g/a0 = 1,7–4,5 et f_ph = 0,17–0,38 ;
  - η ≈ 0,010–0,019 (0,006–0,015 par η ∝ f_ph^1,1) ;
  - 1/(ηΩ_p) ≈ 1,2–1,6 Gyr ;
  - en partant de ℛ = 1,2 : ℛ ≈ 1,3–1,5 après 0,3 Gyr et 1,4–1,8 après 0,6 Gyr.

  La GKR prédit donc qu'une barre de z ≈ 5 est **déjà lente** après quelques centaines de Myr, sans saturation. Mais Ω_p (Tremaine–Weinberg) n'est **pas mesurable** à z = 5 avec JWST : il faudrait une cinématique stellaire IFU à haut S/N. Ce trait est déjà testé, et en échec, à z = 0 (1115).
- **« Barres plus fréquentes dans les disques compacts massifs »** : c'est vrai sous la loi (seuil Σ0 ≈ 143 M☉/pc², indépendant de z puisque a0 est constant). Mais cela découle de la loi seule, pas de la charge (toute loi de type MOND avec ce a0 donne le même seuil, à 1121 près). Et cela ne se distingue pas de la physique baryonique : les disques massifs compacts à z > 3 sont tous très au-dessus du seuil, et la fraction de barres y est gouvernée par σ/V, f_g et la détection. Ce n'est pas une prédiction propre aux barres précoces.
- **« Croissance rapide par absorption de L »** : effet ≲ 10–20 % sur le temps de formation (ρ_c/ρ_b ≈ 4–20 % dans la région de la barre). Il est indiscernable dans un échantillon JWST.
- Seul test réel lié à la loi : la **fraction sombre sous R_e** de ces hôtes, f_c(R_e) ≈ 0,06–0,31, plafonnée par a0R_e²/G. Elle est mesurable par cinématique (NIRSpec IFU, ALMA). C'est un test de la loi d'aire, pas des barres.

## Verdicts

- **C1 : OUI** sur la plage raisonnable (n = 2,37 ⇒ B/T ≲ 0,3 ; log M* = 10,3–10,6 ; f_g = 0–0,6 ; R_d,gaz = 1–1,5 R_d) : ε = 0,65–1,02 < 1,1, et < 0,9 dans la plupart des cas. Hors plage (B/T = 0,5, bulbe compact), DÉPEND de f_g et de B/T, c'est-à-dire des baryons, la loi ne déplaçant ε que de ≤ 0,04 dans ces cas. Réserve : branche B (centre non polarisable), jugée exclue par l'article mais non recalculée à z = 5.
- **C2 : OUI**, conditionnellement à un disque stellaire assez froid (σ_R/V ≲ 0,2–0,25, Q ≲ 1,5–2) : T_rot = 70–200 Myr, croissance en ~0,2–0,8 Gyr, contre ~0,3–1 Gyr disponibles. La condition est baryonique ; la GKR ne la change qu'à ≲ 20–30 % près (κ relevé, fantôme interne, frottement).
- **C3 : NON.** Les effets propres à la charge (frottement non saturé, barre lente en < 0,5 Gyr, régime résonant mixte) ne sont pas observables à z > 1 aujourd'hui. L'effet de la loi (disques compacts maximaux, seuil Σ0 ≈ 143 M☉/pc²) est générique et dominé par la physique des baryons dans un échantillon JWST.

## Réserves
- ELN suppose un halo rigide. Ici la « matière sombre » est un milieu froid résonant (Q1) : ε n'est qu'un indicateur. La loi de champ est utilisée au premier ordre, et la partie ronde de la charge est évaluée en symétrie sphérique (I).
- Les temps de croissance des barres viennent de simulations newtoniennes citées de mémoire (m), sans web.
- La loi d'échelle η de 1115 a été calibrée sur une famille R_d = 3 kpc à z = 0 ; elle est appliquée à g/a0 = 1,7–4,5, dans son domaine de g mais pas de géométrie.
- Le temps d'expulsion de la charge héritée en excès, à z ≈ 5–7, n'est pas recalculé (branche B).
