# Rapport V — Dossier 841 : la règle « rang 3 + dégénérescence »

Vérificateur V, 2 déc. 2026. J'ai appliqué `PROTOCOLE_841.md` tel qu'il est écrit, en m'appuyant aussi sur les protocoles 832, 837, 839 et 840. **Je n'ai lu aucun fichier E/.**

**Code repris de mes dossiers V antérieurs**
- zones de 832 : `833_critere_epoque/V/zones833.npz` ;
- `vbase.py`, `v837cos.py` (BBKS, Sheth–Tormen, croissance), `v838.py` (M_loi) et `v839.py` (Rsp_of, eps_of_M) : tous pris dans `839_splashback/V/`.

**Une seule modification**, faite par surcharge dans `v841.py` sans toucher au fichier de 839 : l'intervalle de recherche de R200m va de 1e-4 à 10 R200 au lieu de 0,2 à 10 R200. Sans elle, la convention 839 (halo défini sur ρ_c(0)) échoue à z ≥ 3, parce que R200m y tombe sous 0,2 R200c. Voir l'ambiguïté 5.

**Contrôle de continuité** : sur la plage de 839 (10^10,5 à 10^13, z = 0, Γ = 1,5), je retrouve ε̄ = +0,1056, comme dans V/839 (+0,106).

**Fichiers** (dans `calculs/841_croisement_couches/V/`)
- `v841.py` → `run_principal.out` : parties B, C et D ;
- `v841_controle.py` → `controle.out` : continuité avec 839 et contributions par tranche de masse ;
- `C_res.npz`.

**Exécution** : Python 3 -I -B, numpy et scipy seulement.

**Constantes** : ħ = 1,054571817e-34 ; G = 6,674e-11 ; eV = 1,602176634e-19 J ; a0 = 1,132e-10 m/s² ; c = 2,998e8 ; ζ(3/2) = 2,612.

**Seuil de dégénérescence.** Pour m = 3,4 eV (6,061e-36 kg), on a s* = 2,612 m⁴/((2π)^{3/2} ħ³) = **1,908e-40 SI**. J'ai vérifié n λ_th³ = 2,612 au seuil.
- Variantes : s* vaut 1,50e-40 pour m = 3,2 eV et 6,79e-40 pour m = 4,67 eV.

---

## Partie A — Énoncés

Notations. On décrit le fluide froid par sa nappe lagrangienne x(q, t). En un point x passent N flux (préimages q_k), de vitesses v_k et de densités n_k. La dispersion à grain grossier est :

σ_ij = Σ_k w_k (v_k − v̄)_i (v_k − v̄)_j, avec w_k = n_k / Σ n_k.

### A1 — Rang de σ_ij et nombre d'axes croisés

**Ce qui est démontré (D).**
- σ_ij est symétrique et semi-définie positive : c'est une somme pondérée de produits extérieurs.
- Son image est l'espace engendré par les {v_k − v̄}. Le rang est donc la dimension de l'enveloppe affine des vitesses des flux, et il vaut au plus min(N − 1, 3).
- Le nombre de flux est impair (1, 3, 5…) hors caustiques. On a donc : flux unique ⇒ rang 0 ; mur à 3 flux ⇒ rang ≤ 2.

**Ce qui est indicatif (I) : rang = nombre d'axes croisés au sens ORIGAMI.**
- En approximation de Zel'dovich, v_k = (Ḋ/D)(x − q_k). Le rang est donc celui de l'enveloppe affine des préimages {q_k}.
- Dans un effondrement plan, les préimages sont alignées selon l'axe de collapse : rang 1 exact.
- Dans le cas générique 3D, un mur a 3 préimages presque alignées mais pas exactement. Son rang exact est alors 2, avec une seconde valeur propre très petite. L'égalité « mur = 1, filament = 2, halo = 3 » ne vaut donc que pour un **rang effectif**, c'est-à-dire avec un seuil sur les valeurs propres. Ce seuil n'est pas un nombre pur.
- **Contre-exemple : l'effondrement sphérique à orbites radiales** (Fillmore & Goldreich 1984 ; Bertschinger 1985). Toutes les vitesses en un point sont radiales, donc σ_ij est de rang 1 dans tout le halo. Pourtant ORIGAMI compterait ces particules comme croisées selon 3 axes, puisque les orbites radiales traversent le centre.
- Il faut du moment angulaire ou de l'accrétion non sphérique pour obtenir le rang 3.
- Référence de classification : Falck, Neyrinck & Szalay 2012 (ApJ 754, 126), qui compte les croisements par axes lagrangiens et non le rang de σ_ij.

**Statut : D pour la borne rang ≤ N − 1 ; I pour l'identification du rang au nombre d'axes croisés.**

### A2 — Le bord de la région de rang 3 est le rayon de splashback

- **(D, modèle sphérique auto-semblable)** Le bord de la région multi-flux d'un halo isolé est la dernière caustique, c'est-à-dire l'apocentre de la première orbite. C'est la définition du splashback (Adhikari, Dalal & Chamberlain 2014 ; Diemer & Kravtsov 2014 ; More, Diemer & Kravtsov 2015). À l'extérieur ne passe que le flux d'accrétion (rang 0) ; à l'intérieur passent au moins 3 flux.
- **(I) Mais dans ce même modèle, l'intérieur est de rang 1 (radial), pas 3.** Le rang 3 suppose une dispersion tangentielle.
  - Près de la caustique externe, les deux flux qui se rejoignent ont des vitesses qui convergent, de sorte que σ_ij devient fortement anisotrope. Le bord de rang 3 effectif peut se trouver à l'intérieur de R_sp.
  - Les filaments qui alimentent le halo (rang ≤ 2) traversent R_sp.
  - La surface de splashback réelle n'est pas sphérique (Mansfield, Kravtsov & Diemer 2017 ; Shandarin, Habib & Heitmann 2012 pour le champ multi-flux).
- **Statut : D pour « bord multi-flux = R_sp » (sphérique) ; I pour « bord de rang 3 = R_sp » ; O pour une démonstration en 3D générique.**

### A3 — Flux unique ⇒ σ_ij = 0 ⇒ rang 0 ⇒ figé, quel que soit ρ/σ³

- **(D)** Un flux unique a pour distribution f = n δ³(v − u(x)). Donc σ_ij = 0 et le rang vaut 0. La règle (R) déclare alors la phase figée, ce qui découle de la définition de la règle.
- C'est cette clause qui neutralise la difficulté soulevée en 840 : avec la formule amplifiée, Γ ∝ σ⁻² diverge quand σ → 0, et n λ³ → ∞ satisfait (B).
- **Réserve (O).** Toute dispersion microscopique résiduelle (vitesse de production de la particule, dispersion thermique primordiale) donne σ_ij = σ_th² δ_ij, qui est **de rang 3 partout**, y compris dans l'univers linéaire. Pour que la règle reste à seuil pur, il faut donc définir le rang sur la seule dispersion **entre flux**, multi-flux et à grain grossier, et non sur le tenseur complet ; ou bien accepter un seuil, qui n'est plus un nombre pur.
- **Statut : D comme énoncé logique de la règle ; O comme physique**, puisqu'aucun mécanisme dans l'action ne fige un flux unique dégénéré.

---

## Partie B — Zones de 832 (points et conventions inchangés, m = 3,4 eV)

| Zone | Rang (règle) | Résultat |
|---|---|---|
| **SPARC** (3391 points) | 3 par construction | **dégénérée : 100,000 %**. Le minimum de (ρ/σ³)/s* vaut 4,19. Même résultat avec σ dans le potentiel total, et à m = 3,2 ou 4,67 eV (minimum 1,18). |
| **KiDS r < R_sp** (Γ = 1,5 : 32 points sur 60) | 3 par construction | Convention 832 (σ = 0 au-delà de R200) : **100 %** dégénérée. Jeans NFW prolongé : **90,6 %**. Les 3 points non dégénérés sont à 413, 413 et 561 kpc, avec (ρ/σ³)/s* = 0,77 ; 0,55 ; 0,30. Témoin r ≤ R200 : 100 %. |
| | Γ = 0,5 (33 points) / Γ = 3 (29 points) | Jeans prolongé : 90,9 % / 96,6 % ; convention 832 : 100 % |
| **KiDS r > R_sp** (28 points) | 0 | figé (cas de 839). Pour information, 32 % de ces points seraient dégénérés en Jeans prolongé : seul (R) les fige. |
| **Univers linéaire** P1 (244 points) | 0 | figé, 100 % (σ = 0 partout) |
| **X-COP** P3 (26 points) | 3 | **non dégénéré : 100 %**. Maximum de (ρ/σ³)/s* = 0,78. Variante ρ_c dérivé : 100 % (maximum 0,75). |
| **Groupes** P4 (14 points) | 3 | **non dégénérés : 100 %**. Maximum 0,92 ; variante dérivée : maximum 0,72. À m = 3,2 eV : 92,9 %. |

### Forêt Lyman-α : masse en halos (Sheth–Tormen, BBKS, σ8 = 0,811)

**Critère de halo dégénéré (principal).** On prend ρ̄ = 200 ρ_c(z) et σ = v_c(R200)/√2. Comme ρ̄/σ³ ∝ ρ̄^{1/2}/M, chaque époque a une masse M_deg(z) au-dessus de laquelle les halos ne sont plus dégénérés :

| z | 0 | 0,5 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|---|
| log M_deg, densité moyenne (principal) | 12,94 | 13,06 | 13,19 | 13,42 | 13,60 | 13,74 | 13,86 |
| log M_deg, bord ρ_NFW(R200) | 12,25 | 12,41 | 12,58 | 12,85 | 13,05 | 13,19 | 13,30 |
| log M_deg, ρ(r_s) | 14,02 | 14,00 | 13,99 | 14,06 | 14,22 | 14,43 | 14,67 |

| z | Fraction de masse en halos ≥ 1e8 (rang 3) | Dont dégénérée (masse), moyenne / bord | Fraction figée (rang ≤ 2) | Halos ≥ 1e9 : fraction de masse | Dont dégénérée, moyenne / bord |
|---|---|---|---|---|---|
| 2 | 0,341 | 0,986 / 0,942 | 0,659 | 0,283 | 0,984 / 0,931 |
| 2,5 | 0,295 | 0,997 / 0,979 | 0,705 | 0,236 | 0,997 / 0,974 |
| 3 | 0,253 | 0,9996 / 0,994 | 0,747 | 0,194 | 0,9995 / 0,992 |
| 3,5 | 0,216 | 1,000 / 0,999 | 0,784 | 0,158 | 1,000 / 0,998 |
| 4 | 0,183 | 1,000 / 1,000 | 0,817 | 0,128 | 1,000 / 1,000 |
| 4,5 | 0,155 | 1,000 / 1,000 | 0,846 | 0,102 | 1,000 / 1,000 |
| 5 | 0,129 | 1,000 / 1,000 | 0,871 | 0,081 | 1,000 / 1,000 |

En nombre, la fraction de halos dégénérés est d'au moins 0,99995 partout.

**Lecture.** Selon la règle, 13 à 34 % de la masse est souple à z = 2–5 : ce sont les halos, presque tous dégénérés. Les 66 à 87 % restants (filaments, murs, vides du gaz de la forêt) sont figés.

### Critère B

| Exigence | Résultat | Statut |
|---|---|---|
| SPARC dégénéré ≥ 99 % | 100 % | tenu |
| X-COP non dégénéré ≥ 95 % | 100 % | tenu |
| Groupes non dégénérés ≥ 80 % | 100 % | tenu |

**B est TENU**, et il le reste dans toute la fenêtre m ∈ [3,2 ; 4,67] eV : SPARC 100 %, X-COP 100 %, groupes ≥ 92,9 %.

---

## Partie C — Croissance

**Méthode**
- ε(M, z) = M_ph(R_sp)/[M_b + M_NFW(<R_sp)] − 1, calculé comme en 839 : Moster z = 0, M_b = 1,3 M_*, c de Dutton–Macciò, M200c sur ρ_c(0), R_sp de More+15 avec Γ = 1,5 à z.
- ε̄(z) = ∫_{1e8}^{M_deg(z)} (dn_ST/dlnM) M F ε dlnM / ρ̄_m, avec F = M_NFW(<R_sp)/M200.
- Croissance : δ'' + (2 + dlnH/dlna) δ' = (3/2) Ω_m(a) μ δ, avec μ = 1 + ε̄(z) interpolé linéairement en z, et μ = 1 au-delà de z = 5.

### ε(M, z), principal (Γ = 1,5)

| log M | 8 | 9 | 10 | 10,5 | 11 | 11,5 | 12 | 12,5 | 13 |
|---|---|---|---|---|---|---|---|---|---|
| z = 0 | −0,96 | −0,87 | −0,56 | −0,21 | +0,38 | +0,96 | +0,66 | +0,03 | −0,40 |
| z = 0,5 | −0,97 | −0,89 | −0,64 | −0,35 | +0,14 | +0,62 | +0,38 | −0,14 | −0,49 |
| z = 1 | −0,97 | −0,91 | −0,69 | −0,44 | −0,01 | +0,42 | +0,22 | −0,23 | −0,55 |
| z = 2 | −0,98 | −0,93 | −0,75 | −0,54 | −0,18 | +0,19 | +0,03 | −0,34 | −0,60 |
| z = 3 | −0,98 | −0,94 | −0,78 | −0,59 | −0,26 | +0,07 | −0,06 | −0,38 | −0,62 |
| z = 5 | −0,98 | −0,95 | −0,81 | −0,63 | −0,32 | 0,00 | −0,09 | −0,37 | −0,59 |

### ε̄(z) (poids ∫ n M F dlnM / ρ̄_m entre parenthèses)

| Lecture | z = 0 | 0,5 | 1 | 2 | 3 | 5 |
|---|---|---|---|---|---|---|
| **Principal** | −0,003 (0,47) | **−0,089** (0,43) | **−0,128** (0,38) | **−0,127** (0,25) | −0,096 (0,15) | −0,044 (0,05) |
| M_min = 1e9 | +0,045 | −0,042 | −0,080 | −0,083 | −0,059 | −0,022 |
| Γ = 0,5 | +0,046 | −0,064 | −0,118 | −0,132 | −0,104 | −0,049 |
| Γ = 3 | −0,045 | −0,109 | −0,133 | −0,118 | −0,086 | −0,037 |
| Dégénérescence au bord | +0,003 | −0,064 | −0,104 | −0,121 | −0,096 | −0,044 |
| Halo défini à z (Moster 2013(z), DM14(z), ρ_c(z)) | −0,003 | −0,197 | −0,297 | −0,341 | −0,292 | −0,169 |
| M_b = f_b M200 (hors protocole) | +1,87 | +1,36 | +1,03 | +0,59 | +0,34 | +0,11 |
| Sans coupure de dégénérescence (jusqu'à 1e15) | −0,227 | −0,198 | −0,168 | −0,129 | −0,096 | −0,044 |

**Contributions au principal par tranche de masse** (`controle.out`). À z = 1 :
- les naines de 1e8 à 1e10,5 donnent −0,118 ;
- les halos de 1e10,5 à 1e12,5 donnent +0,017.

Ce sont donc les petits halos, avec M_b = 1,3 M_*(Moster) minuscule et ε ≈ −0,6 à −0,98, qui dominent ε̄ à z = 0,5–3. À z = 0, compensation fortuite : −0,111 (naines) +0,121 (galaxies) −0,013 (> 10^12,5).

### Croissance rapportée à ΛCDM

| Lecture | σ8(0)/σ8,ΛCDM | fσ8 (z = 0,3) | fσ8 (z = 0,5) | C |
|---|---|---|---|---|
| **Principal** | **0,932 (−6,8 %)** | **0,882 (−11,8 %)** | **0,883 (−11,7 %)** | **VIOLÉ** |
| Grille fine en z (11 points) | 0,931 | 0,880 | 0,882 | violé |
| ε̄ prolongé à z = 7, 10, 15 | 0,925 | 0,875 | 0,876 | violé |
| ε̄(5) maintenu jusqu'à z = 10 | 0,917 | 0,868 | 0,869 | violé |
| Γ = 0,5 | 0,933 | 0,889 | 0,887 | violé |
| Γ = 3 | 0,933 | 0,880 | 0,884 | violé |
| Dégénérescence au bord | 0,938 | 0,897 | 0,897 | violé (de 0,3 point) |
| Halo défini à z | 0,821 | 0,709 | 0,708 | violé |
| Sans coupure de dégénérescence | 0,916 | 0,836 | 0,852 | violé |
| M_b = f_b M200 (hors protocole) | 1,517 | 2,153 | 1,949 | violé |
| **M_min = 1e9** | 0,959 | 0,931 | 0,929 | **tenu** |
| ε̄ seulement pour z ≤ 1 (hors protocole) | 0,988 | 0,960 | 0,967 | tenu |

Témoin : avec ε̄ = 0, on retrouve 1,000000.

**Critère C : VIOLÉ dans le principal.**
- C1 tient : σ8 baisse de 6,8 %, dans le sens de la tension S8.
- C2 est violé : fσ8 baisse de 11,8 % à z = 0,3 et de 11,7 % à z = 0,5, au-delà de la tolérance de 10 %.

La violation résiste à Γ, à la grille, au critère de dégénérescence au bord (de justesse : −10,3 %) et au prolongement au-delà de z = 5. Elle s'aggrave dans la variante où le halo est défini à z. Seule la coupure M_min = 1e9 la lève.

---

## Partie D — Naines sphéroïdales (information)

**Données.** L'en-tête contient toutes les colonnes nécessaires : nom, γ, ρ150, Mstar_1e6, b_pc, D_kpc, sigma_kms. Aucune ne manque.
- Les σ sont marqués « McConnachie 2012, de mémoire » dans le fichier. Ils coïncident avec mes propres souvenirs de McConnachie 2012 : Draco 9,1 ; UMi 9,5 ; Carina 6,6 ; Sextans 7,9 ; Leo I 9,2 ; Leo II 6,6 ; Sculptor 9,2 ; Fornax 11,7 km/s. Les M_* coïncident aussi (0,29 ; 0,29 ; 0,38 ; 0,44 ; 5,5 ; 0,74 ; 2,3 ; 20 × 1e6 M☉).
- En revanche, les b (Hayashi, grand axe) diffèrent des r_h de McConnachie pour UMi (407 contre ≈ 181 pc), Sextans (413 contre ≈ 695) et Fornax (838 contre ≈ 710). Cela ne touche pas la prédiction de σ, et ne change pas l'ordre de grandeur de la dégénérescence.

**Calculs**
- Dégénérescence : rapport (ρ/σ³)/s* avec trois densités, ρ150, ρ(b) = ρ150 (b/150)^−γ, et la densité de Wolf 2010 M_1/2 = 4σ²b/G dans r = 4b/3.
- Prédiction : σ⁴ = (4/81) G M a0 avec M = M_*, et variante Υ × 2. Dans la loi GKR, le régime profond donne g = √(a0 g_N) avec le même a0, donc la formule s'applique telle quelle.

| Naine | σ obs (km/s) | b (pc) | (ρ150/σ³)/s* | (ρ_Wolf/σ³)/s* | σ prédit, M_* (× 2) | obs/prédit | g_N(r_1/2)/a0 |
|---|---|---|---|---|---|---|---|
| Draco | 9,1 | 214 | 1,1e8 | 8,0e7 | 3,83 (4,55) | **2,38** | 0,002 |
| Ursa Minor | 9,5 | 407 | 9,9e7 | 2,1e7 | 3,83 (4,55) | **2,48** | 0,001 |
| Carina | 6,6 | 308 | 1,4e8 | 5,3e7 | 4,10 (4,87) | 1,61 | 0,001 |
| Sextans | 7,9 | 413 | 3,7e7 | 2,5e7 | 4,25 (5,06) | 1,86 | 0,001 |
| Leo I | 9,2 | 270 | 1,2e8 | 4,9e7 | 7,99 (9,51) | 1,15 | 0,026 |
| Leo II | 6,6 | 171 | 2,5e8 | 1,7e8 | 4,84 (5,76) | 1,36 | 0,009 |
| Sculptor | 9,2 | 280 | 9,8e7 | 4,6e7 | 6,43 (7,64) | 1,43 | 0,010 |
| Fornax | 11,7 | 838 | 2,7e7 | 4,0e6 | 11,04 (13,13) | 1,06 | 0,010 |

**Résultats**
- **Dégénérescence** : les 8 naines sont dégénérées par un facteur 4e6 à 2,5e8. Elles sont donc souples selon la règle.
- **σ** : la loi sous-prédit σ dans les 8 cas.
  - Leo I et Fornax sont à moins de 15 % près.
  - Draco, UMi, Sextans et Carina sont sous-prédites d'un facteur 1,6 à 2,5. Avec Υ × 2, l'écart reste de 1,4 à 2,1.
  - C'est le défaut connu de MOND pour Draco et UMi.
- **Effet de champ extérieur de la Voie lactée.** Il n'est pas inclus. Pour Draco, g_ext ≈ (180 km/s)²/76 kpc ≈ 0,12 a0, ce qui dépasse g_int ≈ √(g_N a0) ≈ 0,04 a0. Il **réduirait** encore la prédiction, donc aggraverait l'écart. Je donne ce point à titre d'information, sans l'avoir calculé ; il est hors protocole.

---

## Verdict

- **B : tenu.** SPARC est dégénéré à 100 %, X-COP et les groupes sont non dégénérés à 100 %, dans toute la fenêtre de m.
- **C : violé.**
  - σ8(0)/σ8,ΛCDM = 0,932 : C1 tenu.
  - fσ8/fσ8,ΛCDM = 0,882 à z = 0,3 et 0,883 à z = 0,5 : C2 violé, à −11,8 % et −11,7 %.

## **INCOHÉRENT** (critère C violé)

**Pourquoi.** La clause (B) rend souples tous les halos de 1e8 M☉ à M_deg ≈ 10^13–10^13,9 M☉. Or, avec la convention de masse baryonique de 839 (M_b = 1,3 M_*, Moster), les halos de 1e8 à 1e10,5 M☉ ont M_ph(R_sp) ≪ M_ΛCDM(R_sp), soit ε ≈ −0,6 à −0,98. Ils portent 15 à 25 % de la masse à z = 0,5–3, d'où ε̄ ≈ −0,09 à −0,13 pendant la croissance tardive. fσ8 baisse alors de 12 %.

**Ce qui sauverait C** (hors protocole, à titre indicatif) :
- une coupure basse M_min ≥ 1e9 M☉ ;
- ou une convention de M_b qui ne rende pas les naines extrêmement « légères ».

Mais la variante M_b = f_b M200 fait exploser C dans l'autre sens (σ8 × 1,52). Le signe et l'amplitude de C dépendent entièrement de M_b dans les petits halos, que la règle ne fixe pas.

---

## Ambiguïtés et lectures

1. **Rang exact ou effectif (A1–A3).** Le rang exact de σ_ij n'égale pas le nombre d'axes croisés : un mur générique est de rang 2, un halo à orbites radiales de rang 1. Une dispersion microscopique résiduelle rend tout de rang 3. La règle n'est à « seuil pur » que si le rang est défini sur la dispersion entre flux, avec une tolérance, qui est elle-même un paramètre.
2. **KiDS r < R_sp, « rang 3 par construction ».** La convention 832 met σ = 0 entre R200 et R_sp (7 points), ce qui donne un rang 0 et contredit l'énoncé. Je donne les deux lectures : 100 % dégénéré (convention 832) et 90,6 % (Jeans prolongé). Le protocole ne fixe pas de seuil pour KiDS, donc B n'en dépend pas.
3. **Dégénérescence d'un halo entier.** Le protocole fixe σ = v_c(R200)/√2 mais pas ρ. Principal : ρ̄ = 200 ρ_c(z). Variantes : ρ_NFW(R200) au bord, ρ(r_s). M_deg varie de 10^12,25 à 10^14 à z = 0. Effet sur C : principal −11,8 %, variante bord −10,3 %.
4. **Lyman-α, rang 3 = halos ≥ M_min au sens de M200** (Sheth–Tormen). La partie C pondère par F = M(<R_sp)/M200 ≈ 1,3, comme en 839.
5. **« ε comme en 839 » à z élevé.** Ma convention 839 garde des halos de z = 0 (Moster z = 0, M200c sur ρ_c(0)). À z ≥ 3, R200m(z) tombe alors à l'intérieur de R200c, d'où l'élargissement de l'intervalle de recherche. La variante cohérente, avec le halo défini à z, rend C bien pire (fσ8 −29 %).
6. **μ au-delà de z = 5** : non fixé par le protocole. Principal : μ = 1. Prolonger avec ε̄(7, 10, 15) ou maintenir ε̄(5) aggrave légèrement le résultat (−12,5 % et −13,2 %).
7. **Interpolation de ε̄(z)** sur les 6 époques du protocole : linéaire. Une grille fine à 11 points donne le même résultat à 0,2 point près.
8. **M_b des petits halos** : 1,3 M_*(Moster z = 0) extrapolé jusqu'à 1e8 M☉, avec M_* ≈ 1e2 M☉. Ce choix décide de C (voir le verdict). Je le signale comme le point le plus fragile.
9. **Naines.** Le fichier est « non fiable par principe ». J'ai contrôlé σ et M_* sur mes souvenirs de McConnachie 2012 ; ils coïncident. b vient de Hayashi (grand axe) et diffère de McConnachie pour UMi, Sextans et Fornax. La prédiction de σ n'utilise que M_*, et ne prend en compte ni l'effet de champ extérieur ni le gaz.
10. **Statut du mécanisme** : O. Rien dans l'action ne réalise (R) ni (B) (840 : MICRO-NON pour la thermalisation de KiDS).

---

## Résumé (10 lignes)

1. m = 3,4 eV donne s* = 1,908e-40 SI ; n λ³ = 2,612 a été vérifié.
2. A1 : rang ≤ N − 1 démontré (D) ; « rang = nombre d'axes croisés » seulement indicatif (I). Un mur générique est de rang 2, et l'effondrement radial donne un halo de rang 1.
3. A2 : bord multi-flux = R_sp en modèle sphérique (D) ; bord de rang 3 = R_sp indicatif (I), à démontrer en 3D (O). A3 : flux unique ⇒ rang 0 (D), mais une dispersion microscopique rendrait tout de rang 3 (O).
4. B : SPARC dégénéré à 100 % (minimum 4,2 s*) ; X-COP non dégénéré à 100 % (maximum 0,78 s*) ; groupes à 100 % (maximum 0,92 s*). **B tenu**, dans toute la fenêtre de m.
5. KiDS r < R_sp : 100 % dégénéré (convention 832) ou 90,6 % (Jeans prolongé) ; r > R_sp et univers linéaire : rang 0, figés.
6. Lyman-α, z = 2–5 : 34 % à 13 % de la masse en halos ≥ 1e8 (28 % à 8 % pour ≥ 1e9), dégénérés à ≥ 98,6 % ; le reste (66 à 87 %) est figé.
7. M_deg(z) = 10^12,9 (z = 0) à 10^13,9 (z = 5). ε(M) vaut de −0,96 (1e8) à +0,96 (10^11,5) ; ε̄ = −0,003 / −0,089 / −0,128 / −0,127 / −0,096 / −0,044 à z = 0 / 0,5 / 1 / 2 / 3 / 5.
8. Croissance : σ8/σ8,ΛCDM = 0,932 (C1 tenu) ; fσ8 = 0,882 et 0,883 à z = 0,3 et 0,5 (C2 violé, −12 %). Le résultat est robuste à Γ, à la grille, au prolongement en z et au critère au bord ; seule M_min = 1e9 passe.
9. D : les 8 naines sont dégénérées (×4e6 à ×2,5e8) ; σ⁴ = (4/81) G M_* a0 sous-prédit σ d'un facteur 1,06 (Fornax) à 2,5 (UMi), et l'effet de champ extérieur aggraverait l'écart.
10. **Verdict V : INCOHÉRENT**, par le critère C. Les naines de 1e8 à 1e10,5 M☉, souples et dégénérées (ε ≈ −0,6 à −1), affaiblissent la croissance de 12 % en fσ8. Le résultat dépend fortement de la convention M_b des petits halos.
