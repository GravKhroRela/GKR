# 1101 — Rapport du vérificateur V (calcul indépendant)

Je n'ai rien lu dans E/. Le code est dans `V/` (python3 -I, numpy/scipy) :
- `v1101_core.py` : fonctions ;
- `v1101_q1.py`, `v1101_q2q3.py`, `v1101_q4.py`, `v1101_q5.py`, `v1101_q6.py` ;
- sorties dans `sortie_q*.txt`.

Constantes et conventions :
- a0 = 3493 (km/s)²/kpc ; 𝒱'(q) = 2q[(1−q/a0)^−½ − 1], qui vérifie 𝒰1' − p = 𝒱' à 3e-9 près ;
- σ/m = 1,477e15 (m/eV)⁵ cm²/g (1096/1099) ;
- ρ̄_c = densité moyenne de la charge = Ω_c h² = 0,120 (Planck 2018), soit 33,3 M☉/kpc³ = 2,25e-30 g/cm³. Si ρ̄_c désignait la densité critique, m_min serait multiplié par 0,77.

## Q1 — Force avec soutien par domaine (D, contrôle numérique 3D)

**Force.** Elle s'écrit **f_k = g_b + Σ_{j≠k} p_j − 𝓛[𝒱'(|p_k|) p̂_k]**, avec 𝓛 = ∇Δ⁻¹∇·. Le soutien du domaine k annule seulement l'autogravité de sa propre charge. Les étoiles sentent g_b + Σ p_j.

- **Pas de flottaison.** Un champ extérieur uniforme agit à l'identique sur la charge et sur les étoiles du satellite, et il sort des équations internes. L'équilibre interne est 𝒱'(p_s) = g_b,s : c'est la loi isolée, **sans effet de champ extérieur**.
- **Contrôle sur une grille 3D périodique de 96³** (hôte et satellite gaussiens), accélération induite par l'hôte :
  - soutien par domaine : charge du satellite −0,01190, étoiles −0,01205 ; l'écart de 1,2 % est un effet de marée, car les deux composantes n'ont pas la même taille ;
  - soutien commun (v25) : charge −0,0028 contre −0,0120 pour les étoiles. On retrouve la flottaison de 1100.
- **Bilan d'impulsion.** Chaque énergie de domaine ∫𝒱(|p_k|) est invariante par translation. La force propre d'un domaine sur lui-même est donc nulle, et les forces entre domaines sont newtoniennes, donc réciproques. La force totale sur toute la matière est nulle à 1e-8 près (numérique) dans les deux versions. **Réponse à la réserve de 1100 : l'impulsion se conserve.**
- **Principe d'équivalence.** L'égalité masse inerte = masse grave tient domaine par domaine. En revanche, l'énoncé « la même force pour tous les flots en un point » devient « pour tous les flots **d'un même domaine** » : deux charges de domaines différents tombent différemment au même point. Par ailleurs, l'Étage II lit alors une étiquette de domaine, en plus de la densité au repos. Il faut donc réécrire la phrase \st{P} de l'article.
- **Plancher (D, calcul).** Deux domaines superposés sans mélange sont à l'équilibre quand 𝒱'(p₁) = g_b + p₂ et 𝒱'(p₂) = g_b + p₁, ce qui impose p₁ = p₂ = p avec 𝒱'(p) − p = g_b :

  | g_b/a0 | p par domaine | champ total g | un seul domaine : g |
  |---|---|---|---|
  | 0 | 5/9 a0 | 10/9 a0 | 0 |
  | 0,01 | 0,56 a0 | 1,13 a0 | 0,11 a0 |
  | 0,1 | 0,60 a0 | 1,30 a0 | 0,38 a0 |

  Le plancher est confirmé : g ≥ 1,11 a0 même sans baryons, ce qui dépasse a0 et forcerait, d'après l'article, la phase non polarisable.
- **Dynamique linéaire de deux domaines co-mobiles.** On a δρ̈ᵢ = 4πGρᵢ(δρⱼ − νᵢδρᵢ), avec ν = 𝒱''(p) = 0,04–0,5 en champ faible. Le mode symétrique croît comme Γ² = 4πGρ(1−ν). Temps d'e-folding (ν = 0,2) : **815, 258 et 81 Myr** pour ρ = 1e3, 1e4 et 1e5 ρ̄_c. C'est 10 à 15 fois plus court que la période des oscillateurs d'un domaine unique (1–10 Gyr à ces densités).
- **Deux faisceaux.** Avec une vitesse relative V, le mode n'est instable que pour kV < 2,3 √(4πGρ). Une superposition en mouvement relatif est donc stable aux échelles < V/√(4πGρ), soit ~100–300 kpc à V = 300 km/s. L'emballement attend l'arrêt relatif.

**Réserve de fond (D).** Avec un seul champ Ψ, « deux domaines superposés en un point » ne sont pas représentables : |ψ₁ + ψ₂|² ne se décompose pas de façon locale. Il y a deux issues, et aucune ne marche sans ajout :
- Introduire des champs Ψ_k par domaine ajoute 2 degrés de liberté par domaine. Les collisions élastiques conservent N_k : elles **arrêtent** les fluides sans les **fusionner**. L'emballement reprend donc après l'arrêt, sauf si l'on ajoute un couplage qui convertit les espèces (de type Josephson ε Ψ₁*Ψ₂), ce qui ajoute une constante.
- Définir un domaine comme un mode condensé macroscopique est non local, et ce n'est pas dans l'action.

Autre point : l'orbite des sphéroïdes reste dans le domaine u = 1 de la Voie lactée (annexe D). Le « domaine » de la proposition est donc une lignée de charge, pas une région de phase.

**Q1 : pas de flottaison (OUI). Plancher confirmé. Énoncé d'équivalence à affaiblir. La proposition n'est pas encore une action (\st{P}).**

## Q2 — Longueur d'arrêt ℓ = 1/(ρ σ/m), en kpc

| m (eV) | 1e3 ρ̄_c | 1e4 ρ̄_c | 1e5 ρ̄_c |
|---|---|---|---|
| 4e-3 | 95 | 9,5 | 0,95 |
| 6e-3 | 12,5 | 1,25 | 0,125 |
| 1e-2 | 0,97 | 0,097 | 0,0097 |
| 2e-2 | 0,030 | 3e-3 | 3e-4 |
| 0,1 | 1e-5 | 1e-6 | 1e-7 |
| 1,8 | 5e-12 | 5e-13 | 5e-14 |

m_min pour ℓ < 0,1 R :
- R = 10 kpc : 3,96e-3 à 9,95e-3 eV (de 1e5 à 1e3 ρ̄_c) ;
- R = 50 kpc : 2,9e-3 à 7,2e-3 eV ;
- R = 200 kpc : 2,2e-3 à 5,5e-3 eV.

**m_min ≤ 1,0e-2 eV dans tous les cas, donc dans la fenêtre.** Seul le bas de la fenêtre (4e-3 à 1e-2 eV, 15 % de la fenêtre en log) échoue, pour les faibles densités et les petits R.

**Condensat, Landau, Bose.**
- L'écoulement est supersonique : c_s = (4πGκρ)^½ = 0,4–4,2 km/s, soit V/c_s = 24–940. Le critère de Landau est violé, et il n'y a pas de protection superfluide.
- Au niveau du champ moyen, deux condensats se traversent de façon cohérente : la déflexion vaut δV ~ c_s²/V ≤ 0,2 km/s, avec des franges de longueur h/mV. L'arrêt vient donc entièrement des collisions incohérentes en onde s (régime de Born, ka ≤ 2e-7), au taux classique nσV, puisque les états finals sont vides au départ.
- L'amplification stimulée (mélange à quatre ondes) ne croît que si le gain dépasse l'unité sur la taille, c'est-à-dire déjà quand ℓ < R. Elle raccourcit ℓ là où il est déjà court, sans déplacer m_min de plus d'un facteur de quelques unités (soit ≤ 0,1 dex sur m, puisque ℓ ∝ m⁻⁵).
- Une fois thermalisée, la composante normale reste dégénérée (nλ_T³ ~ 5e2 à 1e15), mais son occupation à E ~ kT est d'ordre 1. Le gain de Bose y est donc d'un facteur de quelques unités au plus.

**Le ℓ classique est la bonne échelle, à un facteur de quelques unités près vers le bas.** Q2 : **OUI** pour m ≳ 1e-2 eV, limite entre 4e-3 et 1e-2 eV.

## Q3 — Temps

Rapport t_arrêt · Γ (t_arrêt = ℓ/V, V = 400 à 100 km/s, ν = 0,2) :

| m (eV) | 1e3 ρ̄_c | 1e4 ρ̄_c | 1e5 ρ̄_c |
|---|---|---|---|
| 4e-3 | 0,29–1,14 | 0,09–0,36 | 0,03–0,11 |
| 6e-3 | 0,04–0,15 | 0,01–0,05 | ≤ 0,015 |
| ≥ 1e-2 | ≤ 0,012 | ≤ 4e-3 | ≤ 1e-3 |

- t_arrêt = Γ⁻¹ pour m = 2,0–4,1e-3 eV. **t_arrêt ≪ Γ⁻¹ pour m ≳ 6e-3 eV.**
- J'ai pris comme référence l'e-folding de l'emballement, et non la période des oscillateurs (0,1–5 Gyr), qui est 10 à 15 fois plus longue et donc moins sévère.
- Pendant le passage, l'emballement est de toute façon bloqué par la stabilisation en deux faisceaux.
- Réserve : aux bords des domaines (ρ ~ 12–25 ρ̄_c), ℓ ≈ 4–8 Mpc à 4e-3 eV, alors que Γ⁻¹ ≈ 5 Gyr. Des lignées superposées et non mélangées y subsisteraient, et s'emballeraient en moins d'un temps de Hubble, pour m ≲ 1e-2 eV.
- Le point de Q1 demeure : avec des espèces Ψ_k, l'arrêt ne vaut pas mélange.

Q3 : **OUI pour m ≳ 6e-3 eV** (93 % de la fenêtre en log), **limite au bas de la fenêtre**.

## Q4 — Satellites (Υ_V = 2 ; 2,5 ; hôte à la loi avec M_b = 6e10 : V_c(50 kpc) = 182 km/s, ρ_h(50) = 6 700 ρ̄_c)

**Loi isolée, cœur intact (sans effet de champ extérieur) : 4/8 (Υ = 2), 5/8 (Υ = 2,5).**

σ prédit (Υ = 2) contre σ observé, en km/s :

| | Dra | UMi | Car | Sex | Leo I | Leo II | Scl | For |
|---|---|---|---|---|---|---|---|---|
| prédit | 4,88 | 4,85 | 5,57 | 4,64 | 10,11 | 5,73 | 7,74 | 14,21 |
| observé | 9,55 | 8,86 | 6,60 | 7,90 | 9,29 | 7,53 | 9,20 | 12,10 |

Dra, UMi et Sex restent à −0,21 à −0,29 dex, comme le cas isolé de 1100 (je retrouve ses valeurs).

**Rétention du cœur : plus difficile qu'en 1099.** Avec le soutien par domaine, la charge du satellite ne sent pas son autogravité : la charge intérieure **repousse** les couches externes (terme 𝒱'), et seuls les baryons la retiennent. J'ai calculé la force maximale de rappel d'une coquille arrachée : elle vaut ~g_b/4 en régime profond, contre g_tot pour une poussière.

r_d/r_1/2 au péricentre (Pace+2022), charge donnée par la loi :

| critère | Dra | UMi | Sex | Car | Leo II | Scl | Leo I | For |
|---|---|---|---|---|---|---|---|---|
| poussière (type 1099) | 0 | 0 | 0 | 1,0–1,2 | 1,0–1,1 | 0,8–1,0 | 1,2–1,4 | 2,2–2,4 |
| par domaine | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0,4–0,6 |

1099 trouvait r_d ≳ r_1/2 parce qu'il prenait la charge à σ_obs, plus dense. Avec r_d par domaine, σ tombe à 0,8–10,6 km/s : **0–1/8**.

**La charge arrachée rejoint l'hôte.** Oui, dans les conditions de Q2 : elle est arrêtée sur ℓ ≪ R et s'y mélange.

**Problème nouveau : la traînée.** Un cœur opaque (τ ≥ 5 dans toute la fenêtre, 1099) qui traverse la charge de l'hôte reçoit ρ_h V² π r². Même avec r = r_1/2 retenu et les masses de Wolf observées :
- le chemin nécessaire pour balayer sa propre masse au péricentre vaut 460–950 kpc ;
- la perte d'énergie orbitale vaut **0,6–2 fois l'énergie cinétique par orbite**.

Les orbites se dégraderaient en 1–3 périodes radiales (2–10 Gyr). L'action ne donne rien contre cela, et il faut le confronter aux orbites de Gaia.

**Q4 : en tension forte** (4–5/8 au mieux avec un cœur intact, que le soutien par domaine ne protège pas, plus la traînée).

## Q5 — Grand Nuage

**Valeurs de littérature de V** (de mémoire, non revérifiées en ligne) :
- M* = 2,7e9 M☉ (van der Marel et al. 2002/2009) ;
- HI = 4,4e8 M☉ (Staveley-Smith et al. 2003), ×1,33 pour l'hélium, d'où **M_b ≈ 3,3e9 M☉** ;
- disque de longueur d'échelle R_d = 1,5 kpc ;
- V_c(8,7 kpc) = 91,7 ± 18,8 km/s (van der Marel & Kallivayalil 2014) ;
- d = 49,6 kpc (Pietrzyński et al. 2019) ;
- V = 321 ± 24 km/s, dont v_t ≈ 314 km/s (Kallivayalil et al. 2013) ;
- M_tot = 1,38e11 M☉ (Erkal et al. 2019), 1,5e11 M☉ (Vasiliev et al. 2021) ;
- réflexe 32 ± 4 km/s (Petersen & Peñarrubia 2021).

**Loi isolée.** Elle donne V_c(8,7 kpc) = 89 km/s (accord) et V_f = 84 km/s. Masses de charge : M_c(<10 kpc) = 1,5e10, M_c(<50 kpc) = 8,1e10 M☉.

**Décapage le long de la chute** (150 → 50 kpc, orbite dans le potentiel de l'hôte à la loi, V = 179 → 320 km/s) :
- r_d ≈ 11 → 7 → 3,6 kpc selon le critère par domaine (force ou énergie) ;
- r_d ≈ 49 → 25 → 9,6 kpc selon le critère poussière, plus généreux.

Masse retenue à 50 kpc : 6,4e9 à 7,1e9 M☉ (par domaine), 1,8e10 M☉ (poussière).

**Réflexe.** J'ai repris l'échelle de l'article (21–25 km/s pour le halo entier), proportionnelle à la masse attachée et pondérée par ∫ M_att/d² dt le long de la chute :

| hypothèse sur le halo entier | critère par domaine | critère poussière |
|---|---|---|
| 1,4e11 M☉ | **1,6–2,0 km/s** | 4,9–5,8 km/s |
| 1,0e11 M☉ | 2,2–2,8 km/s | 6,8–8,1 km/s |

- Pour atteindre 20 km/s, il faudrait M_att ≈ 0,9–1,2e11 M☉, donc r_d ≈ 52–73 kpc. C'est au-delà même du rayon de Jacobi à 50 kpc (24 kpc pour 1,2e11 M☉).
- Point favorable : avec le soutien par domaine, la charge centrale de la Voie lactée sent le Grand Nuage (charge comprise) et tombe avec le disque. Le mécanisme de « retenue en 18 Myr » disparaît. Le réflexe est alors fixé par la seule masse attachée, et c'est elle qui manque.

**Q5 : 2–8 km/s contre 32 ± 4 → NON** (critère ≥ 20).

## Q6 — Fusion de deux galaxies polarisables

Pour m ≳ 1e-2 eV (ℓ ≪ R), les charges s'arrêtent au centre de masse au premier passage, et les étoiles continuent à ±V_rel/2.

**Décalage charge–étoiles** (montée dans le potentiel à cœur de la charge fusionnée, r_c = 3–10 kpc) :
- V_c = 180, V_rel = 300–600 km/s : **3–40 kpc**, atteint en 55–140 Myr ;
- V_c = 120, V_rel = 450 km/s : 17–57 kpc ;
- borne par le temps de réponse de la charge : (V_rel/2) t_rép = 3–5 kpc (18 Myr) à 15–30 kpc (100 Myr).

Ordre de grandeur : **5–30 kpc pendant ~0,1–0,3 Gyr après le premier péricentre**, avec le pic de masse de lentille entre les deux corps stellaires (comme le gaz dans l'amas du Boulet, mais ici pour des galaxies de M < 1e13 M☉).

Conséquences secondaires :
- fusion rapide, car les étoiles sont liées à une charge déjà freinée ;
- queues de marée sans halo co-mobile.

**Énergie.** L'énergie V_rel²/8 par unité de masse, thermalisée dans un gaz de Bose très dégénéré, se concentre dans une petite fraction normale chaude :
- m = 1–1,8 eV : f_n ≈ 0,03–0,12, σ_T ≈ 470–920 km/s ;
- m = 1e-2–0,1 eV : f_n ≈ 2e-5 à 1e-3, σ_T ≈ 5e3–4e4 km/s (sous c).

Cette fraction s'évapore au-dessus de la vitesse d'échappement. Cela emporte l'énergie, ce qui est favorable à une charge froide, mais coûte une fraction f_n de la charge.

## Verdict

| question | résultat |
|---|---|
| Q1 | pas de flottaison (D, vérifié en 3D) ; impulsion conservée ; plancher confirmé (10/9 a0) ; équivalence à restreindre à « même domaine » |
| Q2 | m_min = 2,2e-3–1,0e-2 eV, dans la fenêtre |
| Q3 | t_arrêt ≪ Γ⁻¹ pour m ≳ 6e-3 eV ; limite au bas de la fenêtre |
| Q4 | 4–5/8 avec un cœur intact, mais le cœur n'est pas retenu (0–1/8) et la traînée dégrade les orbites |
| Q5 | 2–8 km/s, très loin de 20 |

**Verdict selon les critères : PARTIEL** (Q1–Q3 tiennent, Q4 et Q5 échouent nettement, et Q5 au niveau NON).

**Réserve qui peut faire basculer vers NON.** La proposition n'est pas une action. Avec un seul Ψ, les domaines superposés ne sont pas définis. Avec des Ψ_k, les collisions arrêtent sans fusionner, et l'emballement revient, sauf si l'on ajoute un couplage de conversion, donc une constante.
