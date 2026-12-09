# 1105 — Rapport de V (vérificateur indépendant)

Codes dans `V/` (python3, numpy, scipy) : `q1_retention.py` (marée, orbite de première chute), `q1_calib2.py` (sensibilité au décapage et à la normalisation), `q2_q4.py` (transparence, Bose, couche de bord), `q3_ku.py` (K_u et SPARC), `q4_inclusion.py` et `q4_calib.py` (Grand Nuage non polarisé dès son entrée). Sorties dans les fichiers `out_*.txt`. Je n'ai rien lu dans `E/`.

**Verdict : NON.** Aucun réglage permis n'atteint 10 km/s dans la lecture de l'article (masse attachée rigide). La lecture la plus généreuse, que je ne défends pas, monte à 10–12 km/s. Le réglage qui donne ≥ 20 km/s fait tomber SPARC sous 95 %, et il demande en plus un ingrédient que la v26 n'a pas.

## Valeurs de la littérature utilisées
- **Grand Nuage** :
  - étoiles 2,7e9 M⊙ dans un disque exponentiel de R_d = 1,5 kpc (van der Marel et al. 2002) ;
  - gaz 0,6e9 M⊙ (H I 4,4e8 × 1,36, Kim et al. 1998), soit M_b = 3,3e9 M⊙ ;
  - V_c(8,7 kpc) = 92 ± 19 km/s (van der Marel & Kallivayalil 2014). La loi (forme paramétrique de l'article) donne 89 km/s, donc le profil de charge à la loi est cohérent avec l'observation ;
  - D = 50 kpc, x = (−1, −41, −28) kpc, v = (−57, −226, 221) km/s, |v| = 321 km/s (Kallivayalil et al. 2013).
- **Voie lactée** : NFW de M200 = 0,8 à 1,3e12 M⊙ (c = 10), plus 6e10 M⊙ de baryons. Cela donne V_c(50 kpc) = 175–202 km/s et M(< 50 kpc) = 3,6–4,7e11 M⊙ (Watkins et al. 2019 : 4,4e11 M⊙ dans 39,5 kpc).
- **Orbite de première chute** (intégrée à rebours) : péricentre de 48 kpc il y a 42–48 Myr. Le Grand Nuage était à 170–210 kpc il y a 1 Gyr, et à 190–350 kpc il y a 2 Gyr (Besla et al. 2007).
- **Réflexe observé** : 32 ± 4 km/s (Petersen & Peñarrubia 2021). Référence de l'article : 21–25 km/s pour 1,4e11 M⊙ attachés.

## Q1 — Rétention par les seuls baryons (cas transparent)
Rayon de marée (formule de King, avec Ω et Φ'' instantanés), lorsque seul g_b rappelle la charge :

| Réglage | r_t | Masse attachée (baryons + charge) | Réflexe (∝ masse, 21–25 km/s pour 1,4e11) |
|---|---|---|---|
| Aujourd'hui, orbite circulaire, V_c = 180–230 km/s | 6,7–8,0 kpc | 1,2–1,5e10 M⊙ | 1,8–2,6 km/s |
| Aujourd'hui, au péricentre (v_t ≈ 310 km/s) | 5,9–6,2 kpc | 1,1e10 M⊙ | 1,6–2,0 km/s |
| Rappel g_b/4 (1101 V) | 3,4 kpc | 5e9 M⊙ | ≈ 0,8 km/s |
| Histoire de l'orbite (∫ M_att/D² dt sur 1–2 Gyr, décapage cumulatif, retard de 0–600 Myr), comparée à un Grand Nuage rigide de 1,4e11 | — | M_eff = 1,6–4,3e10 M⊙ | **2,4–7,6 km/s** (1,4–4,9 avec g_b/4) |
| Même calcul, normalisé par une référence ΛCDM décapée de la même façon (lecture la plus généreuse) | — | — | 5–12,5 km/s (3–8 avec g_b/4) |

Pour comparaison, avec l'autogravité de la charge à la loi, r_t = 11–17 kpc et 2–3e10 M⊙ restent attachés. Mes valeurs retrouvent celles de 1101 V (1,6–2,8 km/s) et les 4–5 kpc de l'article.

La lecture la plus généreuse cumule trois hypothèses favorables :
- le rappel vaut g_b entier, alors que 1101 V donne g_b/4 ;
- la charge décapée reste près du Grand Nuage pendant 600 Myr, alors qu'en v26 elle change de domaine (1102) ;
- la référence ΛCDM est elle-même décapée par le même modèle sommaire.

Même ainsi, elle reste sous 12,5 km/s.

## Q2 — Fenêtre de transparence
**Profondeur optique de la charge du Grand Nuage** (σ/m = 1,48e15 (m/eV)⁵ cm²/g, λ = 1, charge dans r_t = 6–7,5 kpc, M_c ≈ 0,8–1,1e10 M⊙) :
- colonne moyenne Σ ≈ 6–7e7 M⊙/kpc² (0,013–0,015 g/cm²) : τ = 1 à σ/m ≈ 55–80 cm²/g, soit **m ≈ 2,0–2,2e-3 eV** ;
- colonne centrale (0,09 g/cm²) : τ = 1 dès **m ≈ 1,5e-3 eV**.

**Colonne de charge de la Voie lactée balayée de 300 à 50 kpc** (1,2e7 M⊙/kpc²) : chaque quantum du Grand Nuage subit une collision à m ≈ 3,1e-3 eV.

Le Grand Nuage est donc transparent pour **m ≲ 1,5–2e-3 eV**.

**Tension avec la thermalisation.** Sans amplification de Bose, la thermalisation demande :
- m ≳ 2,4–2,9e-3 eV pour la Voie lactée jusqu'à 300 kpc (1096) ;
- m ≳ 4e-3 eV pour les naines (1096) ;
- m ≳ 5e-3 à 1e-2 eV pour l'arrêt et la fusion des fluides (1101).

Il manque un facteur ≈ 2 en m, soit environ 30 en σ/m : **la fenêtre est fermée sans amplification de Bose**.

**Amplification de Bose (ordres de grandeur).** Hypothèses :
- occupation f = n (2πħ/mσ_v)³/(2π)^{3/2}, avec les valeurs locales de ρ et σ_v ;
- taux de relaxation multiplié par F, avec F entre 1 et f (régime cinétique d'ondes, Semikoz & Tkachev).

Valeurs de f :
- f ≈ 1e14 (m = 4e-3 eV) à 3e16 (m = 1e-3 eV) dans une naine ou à 50 kpc dans la Voie lactée ;
- jusqu'à 1e18 dans le Grand Nuage.

Seuil de thermalisation des naines selon F :

| F | Seuil en m |
|---|---|
| f | ~1e-17 eV (aucune contrainte en pratique) |
| √f | ~2e-5 eV |
| 1e3 seulement | ~1e-3 eV |

Pour les collisions entre flots à 320 km/s, les états finaux (|Δp| ~ m × 160 km/s) sont hors des deux flots : la fraction occupée de l'espace des phases est ~(σ_v/V)² ~ 4e-3. L'amplification ne gagne donc rien sur l'opacité, ce qui rejoint 1101 (≤ 0,1 dex).

**Conclusion Q2.** Avec un gain de Bose même modeste (≳ 1e3), la fenêtre [m_th ; 2e-3 eV] s'ouvre. Le prix à payer :
- sous ~5e-3 eV, deux domaines superposés ne s'arrêtent plus l'un sur l'autre, et l'emballement de 1101 (e-folding de 0,08–0,8 Gyr) revient pour le Grand Nuage ;
- de toute façon, Q1 plafonne alors le réflexe à 2–8 km/s.

**Ambiguïté de l'article, à trancher.** La section 2 dit que « la cohésion d'un domaine ne lit que sa propre charge », ce qui n'implique aucun contact entre domaines. L'annexe dit au contraire que « le contact agit entre la charge du satellite et celle de l'hôte ». Sans terme croisé, le Grand Nuage est transparent pour tout m, mais Q1 s'applique toujours.

## Q3 — Grand Nuage non polarisé
Il faut V_∞ ≥ 28–51 km/s (seuil du Grand Nuage, 1102 V), soit :
- **K_u = 1,8–5,8e13 M⊙(km/s)²/kpc = 1,1–3,7e30 J/m**, c'est-à-dire 2,9 à 9,6 fois la valeur retenue.

**Coût pour SPARC** (seuils K_sp de 1103 V, Q1–2, 163 galaxies ; simple comptage des seuils, donc borne haute) :

| V_∞ (km/s) | Fraction de SPARC polarisée |
|---|---|
| 28 | 93 % |
| 35 | 91 % |
| 40 | 88 % |
| 51 | 76 % |

- Avec le critère strict (λ ≥ 0,9 sur ≥ 90 % des rayons), on tombe à 83 % (1102 V).
- **Toujours sous 95 %.**

**Coût pour les irrégulières isolées :**
- à V_∞ = 28 km/s, 5/8 ne sont plus polarisées (Aquarius, CVnIdwA, WLM, DDO 87, DDO 52) ;
- dès 32 km/s, aucune ne l'est. Cela contredit 855 et DDO 154 dans SPARC.

**Coût pour les lentilles** (1104 est déjà NON avec K_u = 6,1e12) : la couche de transition (épaisseur 4,4 V_∞/V en ln r) s'épaissit d'un facteur 1,7 à 3,1. Le rayon r_0,9 des galaxies de M_b ≲ 3e10 M⊙ descend bien sous 50–90 kpc.

**Même non polarisé, le Grand Nuage ne suffit pas toujours.** Avec le seul inventaire de charge à la loi (profil plat à ~88 km/s), le réflexe vaut 5–17 km/s rapporté à un Grand Nuage rigide de 1,4e11 M⊙, ou 11–33 km/s dans la lecture généreuse (`out_q4_*.txt`). Pour atteindre 1,1–1,3e11 M⊙, ce profil demande 67–80 kpc de charge liée, bien au-delà de tout rayon de Jacobi. Les 21–25 km/s de l'article supposent le halo hérité conservé comme poussière.

## Q4 — Existe-t-il un réglage permis donnant ≥ 20 km/s ?
**Non.**

| Réglage | Réflexe | Statut |
|---|---|---|
| Polarisé et transparent (m ≲ 2e-3 eV) | 2–8 km/s (≤ 12,5 dans la lecture la plus généreuse) | permis seulement si l'amplification de Bose sauve la thermalisation |
| Polarisé et opaque | 2–8 km/s (1101) | permis |
| Couche de bord u = 0, avec λ < 1 près de R_J (V_∞ = 16,5–28) | 3–5 km/s (R_J = 11–15 kpc, 2–2,7e10 M⊙) | permis |
| Non polarisé par K_u | 21–25 km/s avec le halo hérité | SPARC tombe à 76–93 %, et les lentilles se dégradent : non permis |

**Ingrédient manquant.** Une sélection de phase qui lit l'**environnement**, et non la masse. Concrètement :
- un domaine satellite doit redevenir non polarisable dès qu'il entre dans le domaine de l'hôte (D ≲ r_ex de la Voie lactée, soit dès 1,5–2 Gyr avant aujourd'hui), quelle que soit sa vitesse propre (90 km/s) ;
- sinon le halo hérité est perdu avant le péricentre ;
- cela demande un gain de 1,7 à 3,1 sur V_∞ pour les satellites seuls. La troncature à R_J n'en fournit que 1,2–1,45 (1103) ;
- deux formes possibles : une énergie de sélection d'un domaine emboîté qui lit le champ de l'hôte p_h (coût anisotrope ν∥ = 𝒱''(p_h), ν⊥ = 𝒱'(p_h)/p_h), ou une règle d'inclusion (pas de domaine polarisable à l'intérieur d'un autre) ;
- la charge doit en plus garder sa répartition héritée, plus concentrée que le profil à la loi.

**Côté hôte.** L'article v26 maintient que la charge du centre de la Voie lactée se rééquilibre en ~18 Myr et retient le disque (0–8 km/s). Or, avec un soutien propre à chaque domaine, un domaine tombe librement dans un champ extérieur (1101 Q1). Cette phrase date du soutien commun et doit être refaite (statut I). Si elle tient, aucun réglage du Grand Nuage ne passe.
