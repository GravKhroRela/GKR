# Dossier 1140 — Rapport du vérificateur V

11 déc. 2026. Travail fait uniquement dans `V/`, sans lire `E/`.

**Sources lues.**
- `PROTOCOLE.md`.
- `gkr_v26_2.tex` :
  - éq. `eq:L2` ;
  - §« Loi constitutive », « Potentiel commun » et « Principe d'équivalence de la charge » ;
  - §`sec:causal` et §`sec:equations` ;
  - §`sec:phases` en entier (loi, Proposition n_vac ≡ 0, loi d'aire, épuisement, sélection, membres, satellites, « Une seule polarisation par milieu », frottement, barres, K_z) ;
  - §`sec:cosmo` ;
  - annexes `app:selection` (parois), `app:charge`, `app:coeurs`, `app:obs` (cœurs d'amas, réflexe du Grand Nuage) et `app:hamilton`.
- Bilans 1108, 1109, 1112, 1115, 1119 et 1138.
- Pour 1115 et 1138, les rapports V (`V/RAPPORT_V.md`, `V/out_gkr_torque.txt`, `V/out_family.txt`, `V/out_q3_scaling.txt`), dont je reprends les profils de la Voie lactée. Aucun dossier `E/` n'a été ouvert.

**Scripts** (`python3 -I`, dans `V/`) :
- `v_linear.py` → `out_linear.txt` : réponse linéaire, forme fermée contre résolution vectorielle complète ;
- `v_bar.py` → `out_bar.txt` : freinage de la barre en fonction de ℓ_v ;
- `v_scaling.py` → `out_scaling.txt` : ν∥ et ν⊥ selon g/a0, transposition aux barres de forte brillance ;
- `v_side.py` → `out_side.txt` : frottement sur les satellites, découplage en champ extérieur.

---

## 0. Cadre et notations

- **Unités de champ.** On note x = 4πG|X| la polarisation totale (le champ fantôme), q celle de la charge, v celle du vide, et N = 4πG n_vac. On écrit ρ̂ = 4πGρ_c.
- **Énergie de l'Étage II.** On divise par 4πG. La modification remplace μ_vac n_vac par le coût (K_v/2)·4πG·n_vac², soit (ℓ_v²/2)N² avec **ℓ_v² = K_v**.
- **Couplage au champ.** Le couplage −P_vac·g_T s'intègre par parties en ∫n_vac Ξ : le vide ne lit g_T que par sa charge.
- **Condition d'optimalité du vide** (forme vectorielle ; la partie transverse de P_vac reste libre, comme dans la v26) :

  ∂𝒰/∂X − g_T + ℓ_v² ∇N = 0.

  Elle remplace ∂𝒰/∂X − g_T = Dμ_vac. Dictionnaire : μ_vac ↔ −ℓ_v² N.
- **Équilibre de la charge au repos** (Étage I, force ∇Λ_ρ̄) : (∂𝒰/∂X)_long = g_int, champ dans le référentiel en chute libre de la charge.
- **Hessien de 𝒰 au fond.** H = I + V, avec V = ν∥ p̂p̂ + ν⊥(I − p̂p̂), ν∥ = 𝒱''(q) et ν⊥ = 𝒱'(q)/q (1108).

---

## Q1 — Statique

### 1.1 Équilibre froid de la loi, galaxie isolée : n_vac ≡ 0 (D)
- **Pour un système isolé** (g_T = g_int), la loi au repos donne ∂𝒰/∂X = g_T sur la partie longitudinale.
- La condition du vide se réduit alors à ℓ_v²∇N = 0. Le coût étant fini, v est continu et nul à la paroi (P_vac = 0 en phase non polarisable). On a donc ∫N dV = 0, d'où N ≡ 0.
- **Le multiplicateur de la v26 est inactif à l'équilibre isolé** (μ_vac = 0). Le relâcher n'y change rien.
- **Unicité.** L'énergie statique jointe charge + vide (λ = 1),

  E(q, v) = ∫[𝒱(q + v) − g_b·(q + v) + ½ ℓ_v² N_v²] dV/4πG,

  est convexe. Elle est strictement convexe sur les champs longitudinaux pour ℓ_v > 0 : la seule direction plate de la v26 « sans coût » (δq = −δv) coûte ℓ_v²(D·δv)².
  - Le minimum est unique : v = 0 et q = loi.
  - Limites : ℓ_v → ∞ redonne la v26 ; ℓ_v → 0 rend le partage dégénéré (« vide porteur », 1138).
- **Ce qui ne change pas** pour un système isolé et froid : la loi, Tully–Fisher, l'approche du plateau (5/8), la loi d'aire (n_vac = 0, donc |λP_c| = |X| ≤ a0/4πG), Donato et la couche du disque.

### 1.2 Hors de l'équilibre froid : le vide comble l'écart (D, C)
Avec ℓ_v fini, le vide n'est plus nul dès que la charge ne porte pas la loi. En symétrie sphérique, on a ℓ_v² N' = 𝒰'(x) − g. Linéarisée autour de la charge, l'équation s'écrit

ℓ_v² N' = 𝒱''(q) v − F, avec F = g_b − 𝒱'(q) (le déficit).

C'est une équation d'écran de longueur **L = ℓ_v/√ν**, qui vaut L ≈ ℓ_v (a0/2q)^½ en champ faible. Trois cas :

- **Charge épuisée** (r > r_ex). Là où L ≪ r, le vide porte la loi (𝒱'(x) = g_N, comme pour une loi « QUMOND »). La compensation ∫N = 0 se fait par une **charge de vide négative** à la paroi, étalée sur L ou sur la couche K_u (en λ < 1, le vide libre ne peut porter qu'un fantôme ≈ λg_b/2(1−λ)).
  - Pour la Voie lactée à 300 kpc : x ≈ 0,03 a0, ν∥ ≈ 0,06, donc L ≈ 4 ℓ_v.
  - La coquille négative vaut −(M_loi(R) − M_b − M_c), soit ~10¹² M⊙ pour la Voie lactée.
- **Charge tiède** (σ² = τV²/2). La charge a pour poids w = −∇P/ρ = −ℓ_v²∇N. L'écart à la loi est w :
  - pour r ≪ ℓ_v/√τ, w ≈ τg, comme dans la v26 (la loi décroche sous g ≈ τa0) ;
  - pour r ≫ ℓ_v/√τ, la charge s'aplatit, le vide porte le fantôme, et **la loi redevient exacte à 2(ℓ_v/r)² près**. Une charge tiède est donc permise à grande échelle (la contrainte SPARC τ < 0,03 tombe pour r ≫ ℓ_v/√τ).
- **Masse vue de l'extérieur.** Elle vaut **exactement M_b + M_c** (∫n_vac = 0, Gauss).
- **Lentilles et loi d'aire.**
  - À l'intérieur de la paroi, la masse enclose est relevée vers la loi entre r_ex (ou le bord de la couche) et ~0,7 R_paroi. On voit ensuite un saut à travers la coquille négative.
  - La loi d'aire ne borne plus que la charge totale (charge + vide).
  - L'énoncé « les écarts à la loi sont toujours vers le bas » devient faux là où L ≪ r.

### 1.3 Champ extérieur uniforme : le résultat décisif (D)
Prenons un membre d'amas, ou un domaine plongé dans le champ g_e d'un hôte ou d'un voisin. Le vide lit g_T = g_int + g_e, ce qui inclut g_e : l'horloge ne tombe pas librement.

- **Dans la v26**, une polarisation uniforme du vide sur le domaine exigerait une charge de surface des deux signes à la paroi, ce qui est interdit par n_vac ≥ 0. μ_vac = cste − g_e·r absorbe g_e. C'est pourquoi « le champ uniforme de l'amas s'efface ».
- **Avec ℓ_v fini**, le mode uniforme δX_v = V⁻¹g_e n'a pas de divergence dans le volume. Il ne coûte qu'une double couche à la paroi, d'énergie relative ~ L/R. **Il est donc libre dès que L ≪ R.**
- **Bilan sur la charge** : ξ̈_rel = −Vδx = −g_e. Le soutien porte le champ extérieur, et **la charge ne tombe plus avec ses étoiles** sur les échelles > L. La v26 retrouve en même temps l'effet de champ extérieur de MOND (|X| contient le terme extérieur).
- **Décalage étoiles–charge** (estimation linéaire, `out_side.txt`) : d/r ~ (g_e/g)(r/ℓ_v)².
  - Voie lactée dans le champ de M31 (g_e ≈ 3×10⁻³ a0), ℓ_v = 1 kpc : d/r ≈ 0,2 à 10 kpc et ≈ 7 à 30 kpc, c'est-à-dire un régime non linéaire et un halo de charge détaché.
  - Pour que l'effet soit négligeable (d/r < 0,1), il faut :

| Système | ℓ_v minimal |
|---|---|
| Voie lactée jusqu'à 50 kpc | ≳ 18 kpc |
| Voie lactée jusqu'à 300 kpc | ≳ 300 kpc |
| UDG de Coma | ≳ 140 kpc |
| Naine polarisée dans un champ de 0,1 a0 | ≳ 130 kpc |

  - En pratique, il faut **L ≳ R_domaine**.

**Réponse Q1.**
- Pour un système isolé, l'équilibre froid de la loi est inchangé : n_vac ≡ 0, unicité renforcée, masse extérieure M_b + M_c exacte.
- Partout ailleurs, la statique change : charge tiède, régions épuisées, coquille négative et lentilles, et surtout **tout système en champ extérieur** (effet de champ extérieur et découplage de la charge). Ces changements disparaissent seulement si ℓ_v ≳ 10²  kpc.

---

## Q2 — Réponse linéaire de la charge au repos (D)

On prend une charge homogène localement, au repos, à la loi, forcée par δΦ_ext de nombre d'onde k (WKB), avec un vide instantané.

**Les équations :**
- vide : Vδx + ℓ_v²∇δN = δg_ext (δg = δg_ext + δx ; la gravité propre de la charge et celle du vide sont comptées) ;
- charge : ξ̈ = δg − Hδx = δg_ext − Vδx = **ℓ_v²∇δN**. La force sur la charge est le gradient de la charge du vide.

Éliminons δN et la polarisation transverse du vide. On pose s = densité de charge perturbée (unités de champ) et ν_k = 1/(k̂·V⁻¹·k̂) ; sans vide transverse, ν_k = k̂·V·k̂, la forme de 1108. On obtient :

**s̈ = −ρ̂ ε(k) [ν_k s + k²δΦ_ext], avec ε(k) = k²ℓ_v²/(ν_k + k²ℓ_v²) = (kL)²/(1 + (kL)²).**

Contrôle : forme fermée contre résolution vectorielle complète, 20 000 tirages, écart relatif ≤ 1×10⁻⁹ (`out_linear.txt`).

| Quantité | v26 (ℓ_v → ∞) | vide souple |
|---|---|---|
| Force motrice sur la charge | F | **ε F** |
| Raideur de rappel | ρ̂ν_k | **ε ρ̂ν_k** |
| Fréquence propre ω² | ρ̂ν_k (oscillateurs locaux) | ρ̂ν_k ε : acoustique pour kL ≪ 1, ω = k c_v avec **c_v = ℓ_v√(4πGρ_c)** (≈ 23 km/s par kpc de ℓ_v à 10⁷ M⊙/kpc³) ; locale pour kL ≫ 1 |
| Réponse statique de la charge | −k²δΦ/ν | **inchangée** ; δN_stat = 0 (cohérent avec Q1) |
| Réponse du vide | 0 | −(1−ε)k²δΦ/ν : en phase, sans dissipation, de type MOND (rapport fantôme/réel = 1/(ν + k²ℓ_v²)) |
| Partie dissipative (sillage, absorption) | ∝ 1 | **∝ ε²** |

**Lecture.**
- Aux échelles > L, le vide, sans inertie, prend la réponse à la place de la charge. C'est exactement la « masse fantôme sans inertie » que 1109 désignait comme la seule issue.
- k → 0 est le mode uniforme de Q1.3 : la suppression de la force motrice est **monotone en k**. Aucun ℓ_v ne peut réduire le freinage à l'échelle d'une barre sans écranter davantage les champs à l'échelle du domaine.
- Pour l'absorption résonante d'oscillateurs (Lynden-Bell–Kalnajs, 1115), T ∝ ε² ρ|F|²/|dω_eff/dr|, avec ω_eff = ω0√ε. À géométrie fixe, cela fait **T ∝ ε^{3/2}**. La résonance se déplace vers l'intérieur, où ω0 est plus grand, et y rencontre un forçage et une densité plus forts : cela compense en partie.
- Avec la dispersion, le milieu propage des ondes lancées en ω0√ε(k⊥) = 2Ω_p, qui s'accumulent au point de la v26 où ω0 = 2Ω_p (k → ∞). L'absorption ne sature donc pas en linéaire. Les ondes pourraient piéger une partie de l'énergie dans la cavité, ce qui n'a pas été traité.

---

## Q3 — Barres : ordres de grandeur (C)

### Modèle
- Profils de la Voie lactée du modèle E de 1115 V : ω∥, ω⊥, ν∥ ≈ 7–8, ν⊥ ≈ 1,9–2, Φ2, et la couche. La forme 1115 est reprise telle quelle.
- Chaque résonance reçoit le facteur ε², la fréquence √ε et le déplacement de la résonance. On prend k = c/r avec c = 2–4 (k⊥ ≈ √6/r pour l = 2). Pour la couche, ε_couche = √ε, ce qui correspond à la réponse du vide intégrée sur k_z.
- Le rapport S = Ω̇(ℓ_v)/Ω̇_v26 pondère les familles comme dans 1115 : résonances externes ∥ (ronde + couche) ≈ ½ du total v26 −15 à −22 ; résonances internes ⊥ ≈ ½.

### Limites (à garder en tête)
- WKB avec kr ≈ 2–4 seulement.
- Résonances internes non linéaires (on applique le taux linéaire relatif).
- Pas d'autogravité du disque, et pas l'amplification de type MOND de la gravité propre de la barre par la réponse en phase du vide.
- Profils extrapolés sous 1 kpc.
- Incertitude totale : facteur ~2 sur ℓ_v.

### Résultats (`out_bar.txt`, c = 2,5)

| ℓ_v (kpc) | 0,3 | 0,5 | 0,7 | 1,0 | 1,5 | 2,0 | 3,0 | 5,0 | ≥ 8 |
|---|---|---|---|---|---|---|---|---|---|
| S | 0,036 | 0,072 | 0,11 | 0,19 | 0,31 | 0,44 | 0,55 | 0,82 | ≈ 1 |
| Ω̇ (km/s/kpc/Gyr) | −0,6 | −1,3 | −2,1 | −3,6 | −5,8 | −8 | −10 | −15 | −15 à −22 |

- Les résonances externes ∥ (5 kpc) s'éteignent dès ℓ_v ≲ 1,5 kpc. Les internes ⊥ (1–1,6 kpc) résistent : ce sont elles qui fixent S.
- **Fenêtre de Chiba à 2σ** (−7,3 ≤ Ω̇ ≤ −1,7) : ℓ_v ≈ 0,5–2,6 kpc (c = 2,5) ; 0,3–3,3 kpc sur c = 2–4.
- Pour ℓ_v → 0, on retrouve Ω̇ → 0, la limite « vide porteur » (MOND, −3σ).

### Barres rapides (ℛ ≲ 1,4)
- Avec η → Sη dans ℛ = ℛ0(1 + ηΩ0t)^β (famille de 1115), il faut S ≲ 0,05–0,13 pour β = 1 et S ≲ 0,12–0,3 pour β = ½ (ℛ0 = 1,2 ou 1,0).
- **Transposition à d'autres galaxies.** ℓ_v équivalent Voie lactée = ℓ_v·(6,6 kpc/R_CR)·√(ν_VL/ν) (`out_scaling.txt`) :

| Cas | Facteur | Effet par rapport à la Voie lactée |
|---|---|---|
| Barres de forte brillance (g = 3–5 a0, R_CR = 5–8 kpc) | 0,4–1,1 | suppression égale ou plus forte |
| Barres compactes (R_CR ≈ 3 kpc, type NGC 4264) | 1,4–1,7 | suppression plus faible |
| Galaxies de faible brillance (g ≲ 0,5 a0) | 2,8–4,8 | barres lentes, comme la v26 |

- **Fenêtre commune** : ℓ_v ≈ 0,5–1 kpc (c = 2,5).
  - Voie lactée : Ω̇ ≈ −1,3 à −3,6, dans la moitié basse de la fenêtre de Chiba.
  - Barres de forte brillance : S ≈ 0,03–0,2, donc ℛ ≲ 1,4 pour β = ½ et à la limite pour β = 1.
  - Les barres compactes restent plus lentes.
- La fenêtre est étroite et dépend du modèle (facteur ~2). Elle n'existe que sur la partie basse des mesures de Chiba (et serait plus à l'aise avec Archer et al., −2,2).

**Réponse Q3.** Dans ce modèle grossier, un ℓ_v ≈ 0,5–1 kpc ramène la Voie lactée dans 2σ de Chiba et rend rapides la plupart des barres de forte brillance. **Mais ce ℓ_v est inférieur de deux ordres de grandeur à ce qu'exige Q1.3** (ℓ_v ≳ 10²  kpc).

---

## Q4 — Effets secondaires (pour ℓ_v ≈ 0,5–2 kpc)

| Point | Effet | Statut |
|---|---|---|
| **Champ extérieur, membres, satellites polarisés** | Retour de l'effet de champ extérieur de MOND, et la charge ne tombe plus avec ses étoiles au-delà de L (Q1.3). Les UDG de Coma suivent la loi isolée ; un tel effet y multiplierait le χ² par ~5 (acquis de l'article). Halos de charge décalés ou détachés en groupe ; Voie lactée dans le champ de M31 : d/r ≫ 1 au-delà de ~20 kpc | **D, rédhibitoire** |
| Frottement sur les satellites, fusions (1108) | ln Λ_eff = ∫ε² dk/k ≈ ln(L/b_min) − ½. À 50–100 kpc, avec ℓ_v = 1 kpc (L ≈ 1,8–2,5 kpc) : facteur 0,08–0,12 pour b = 1 kpc, ≤ 0,02 pour b ≥ 3 kpc (`out_side.txt`). Les fusions de rapport 1/3–1/30 perdent le frottement de la charge (régime MOND) : l'acquis « fusions de type ΛCDM, plus de ~1/30 en moins d'un temps de Hubble » tombe | **C, contraire à l'acquis** |
| Grand Nuage | Frottement de la charge ≈ 0, ce qui détend la tension d'Oehm & Kroupa. Réflexe : le fantôme du vide accompagne le Grand Nuage (rapport ~1/ν ≈ 2–4 à 50 kpc), d'où un possible facteur ~3–5 sur 2–8 km/s. Mais l'article trouve 3–12 km/s pour une loi lue sur le champ total : la tension n'est pas levée de façon démontrée | C, mitigé |
| Moment angulaire des disques (1112) | Le frottement des grumeaux sur la charge baisse, et la part du halo (4–22 %) aussi. Fall et la taille des disques restent passants, voire mieux. Mais la réponse en phase du vide amplifie la gravité propre du disque à kL ≲ 1, à la manière de MOND : la formation et la stabilité des barres seraient à refaire | C, passe ; O |
| Force verticale (1113) | Statique, équilibre froid du disque : couche Σ_c inchangée, K_z/2πG ≈ 82–100 contre 68 ± 4. La tension reste | D |
| Cœurs | Naines isolées et Donato : statique isolée inchangée. Cœurs d'amas : phase non polarisable, P_vac = 0, inchangés (l'échec reste). Une charge tiède devient admissible à r ≫ ℓ_v/√τ, mais pas au centre | D, C |
| Convexité et unicité | Étage II strictement convexe sur la partie longitudinale (mieux que l'obstacle de la v26). Équilibre isolé unique. Couche K_u : non convexe, comme avant | D |
| Énergie, causalité | Coût ≥ 0, \|X\| ≤ a0, donc énergie bornée. Spectre de la charge ω² = ρ̂ν ε ≥ 0, sans instabilité de gradient, c_v ≪ c | D |
| Cosmologie | Fond non polarisable : P_vac = 0, le terme est nul ; aucune contribution linéaire. Inchangée | D |
| Système solaire, amas globulaires, binaires larges | Réponse du vide ~ (r/ℓ_v)² ≲ 10⁻³ pour Pal 14 ; nulle sous ℓ_Ψ | C, sans effet |

---

## Verdicts

- **C1 : NON.**
  - Ce qui reste inchangé et devient même plus robuste (D) : l'équilibre froid de la loi d'un système **isolé** (n_vac ≡ 0, μ_vac était inactif), la loi d'aire à l'équilibre, la masse M_b + M_c vue de l'extérieur (exacte, ∫n_vac = 0) et l'unicité.
  - Ce qui change : la loi en champ extérieur (effet de champ extérieur, découplage de la charge), les régions épuisées et tièdes (le vide porte la loi), une coquille négative à la paroi, et les lentilles sous la paroi.
  - Seul ℓ_v ≳ 10²  kpc rend la statique inchangée.
- **C2 : PARTIEL (au sens strict), NON en pratique.**
  - Dans un modèle linéaire grossier, ℓ_v ≈ 0,5–1 kpc place la Voie lactée dans 2σ de Chiba (Ω̇ ≈ −1,3 à −3,6, moitié basse) et donne ℛ ≲ 1,4 à la plupart des barres de forte brillance. Les barres compactes restent plus lentes ; incertitude ~2 sur ℓ_v.
  - Cette fenêtre est disjointe de ℓ_v ≳ 10²  kpc (C1, C3, C4).
- **C3 : NON.**
  - Respecté : terme uniforme sans effet propre à une phase, énergie bornée, unicité (améliorée), masse inerte de la charge égale à sa masse grave **au sens littéral**.
  - Violé : le principe d'équivalence opérationnel de la charge (« elle tombe avec ses étoiles »). Sur les échelles > L, le soutien transmet le champ extérieur (force motrice ×ε → 0 pour k → 0), et la charge ne tombe plus avec les baryons.
  - La Proposition « n_vac ≡ 0 dans un domaine borné » (D) n'est plus qu'un énoncé d'équilibre isolé. C'est la porte « masse fantôme du vide » de 1109 A4, avec son prix.
- **C4 : NON.** L'effet de champ extérieur et le découplage contredisent l'acquis « membres sans effet de champ extérieur » (UDG de Coma). Les fusions perdent le frottement de la charge. Fall, Donato, cosmologie et K_z (tension inchangée) passent ; le Grand Nuage est mitigé.

## Lecture
- La raideur ℓ_v agit en filtre passe-haut sur la réponse de la charge : ε(k) = (kL)²/(1+(kL)²). Le freinage des barres (k ~ 2/r) ne peut être réduit que si les champs à l'échelle du domaine (k ~ 1/R) sont écrantés beaucoup plus fortement.
- Or c'est précisément la contrainte dure n_vac ≥ 0, ∫n_vac = 0 qui assure, dans la v26, que la charge tombe avec ses étoiles et qu'il n'y a pas d'effet de champ extérieur.
- Une version qui ne relâcherait la contrainte qu'à grand k (par exemple un coût qui pénalise la double couche de paroi, c'est-à-dire le mode uniforme) ne serait plus uniforme, et donc hors des règles.

**Réserves.**
- WKB local, et non-linéarité des résonances internes non traitée.
- Le décalage étoiles–charge n'est estimé qu'en linéaire : dans le régime d/r ≫ 1, seul le sens est sûr.
- Le réflexe du Grand Nuage n'a pas été calculé.
- La réponse transverse du vide (ν_k en moyenne harmonique plutôt qu'arithmétique) change les nombres de ~×1,5, pas les conclusions.
