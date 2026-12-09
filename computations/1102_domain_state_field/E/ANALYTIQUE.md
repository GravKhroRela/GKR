# 1102 — E : analyse

Code : E/e1102_lib.py (minimisation radiale de F[u], u = 0 au bord du domaine ; K_sp par problème aux valeurs propres généralisé de la variation seconde en u = 0). Sorties : e1102_dwarfs.csv, e1102_sparc_Ksp.csv, e1102_sparc_lambda.csv. Unités : K_u en M⊙ (km/s)²/kpc, 1 unité = 6,45e16 J/m.

## Q1 (D) — Halo isotherme
Autour de u = 0, λ ≈ (πu/2)². La variation seconde s'écrit −K_u∇² − (π²/2)|A| avec |A| ≈ ρσ*² = σ*²V²/(4πGr²) : c'est un potentiel en 1/r². L'inégalité de Hardy (seuil 1/4) donne une instabilité si et seulement si K_u < K_th = πσ*²V²/(2G), quelle que soit la taille. C'est un seuil en vitesse : V > V_th = √(2GK_u/πσ*²).
- Un cœur ou une troncature finie abaissent K_sp. Numériquement, K_sp/K_th vaut 0,6 pour une naine isolée à cœur et ~0,3 pour une naine tronquée au rayon de Jacobi.
- **La troncature par les marées double environ le seuil effectif** : c'est l'ingrédient d'environnement qui sépare satellites et isolées.

## Q2–Q3 (Ca) — Tri par un seul K_u
K_sp (1e12 unités) :
- Sphéroïdes tronqués : 3,0–8,2 (Fornax 8,2). Non tronqués : 5,7–17,8.
- Isolées « non polarisées » (855) : Leo T 4,9, Tucana 5,1, Aquarius 7,8, Cetus 8,2, Antlia B 8,5 ; mais Phoenix 11,6.
- Isolées « loi » : Leo A 10,2, SagDIG 11,8, UGC 4879 12,1, IC 1613 12,5, Pegasus 18,6, WLM 37,6, NGC 6822 60,8.
- SPARC Q1–2 (163 galaxies) : 95,7 % ont K_sp > 9e12. Les sept en dessous sont toutes de toutes petites naines, presque toutes sans V_f.

**Fenêtre : K_u ≈ 8,5–10e12 unités, soit ≈ 6e29 J/m, et V_th ≈ 21 km/s.** Elle est étroite, d'un facteur ~1,2.

À K_u = 9,5e12, minimisation non linéaire :
- **Sphéroïdes : 8/8 non polarisés** (F_min > 0, u = 0 stable).
- **Isolées : 12/13 dans leur classe.** Seule Phoenix est prédite polarisée, contre « non polarisée » en 855.
- **SPARC : 90,2 %** ont λ ≥ 0,9 sur au moins 90 % des rayons observés, sous le critère de 95 %. Les 16 échecs :
  - 11 très petites naines (CamB, D564-8, UGC 7577, UGC 4483, UGC 7559, UGC 7866, UGC 9992, UGC 6628, KK98-251, NGC 4068, D512-2), prédites non polarisées ou en partie. Il faudra vérifier si une lecture non polarisée (halo hérité) les décrit, ce qui n'est pas fait ici ;
  - UGC 2487 (V_f = 332), sans doute un artefact du profil de charge reconstruit, à vérifier ;
  - 4 polarisées en partie (UGC 7232, UGCA 444, UGC 8837, UGC 5918).

## Réserve d'histoire (D/Ca)
- Les sphéroïdes tronqués gardent une branche polarisée **métastable** (minimum local avec λ_max jusqu'à 1, F > 0) pour Draco, Ursa Minor, Carina et Leo II.
- Non tronqués (avant la chute), Draco, Ursa Minor, Leo I, Sculptor et Fornax ont K_sp > K_u : ils auraient été polarisés.
- Le retour à l'état non polarisé après la troncature n'est donc pas garanti. Il faut que la barrière soit franchie (marées répétées, chocs) ou que la naissance ait eu lieu tronquée.
- C'est le point faible du mécanisme.

## Q4 (D) — Satellite non polarisé, avec u par domaine
- Le soutien est nul et l'autogravité ordinaire : il se comporte comme un sous-halo de type ΛCDM, retenu par sa propre gravité. La flottaison disparaît (la charge non polarisée tombe avec les étoiles).
- Le terme de contact croisé est ∝ λ_s λ_h = 0 : aucune collision avec la charge de l'hôte, donc pas de décapage par pression dynamique (1099–1101), seulement les marées.
- Le Grand Nuage (V ≈ 90 km/s ≫ V_th) reste polarisé : la tension de 1101 sur son réflexe demeure.

## Q5 — Largeur des transitions
- Dans un halo isotherme, la couche de transition au bord vaut Δln r ≈ V_th/V, soit ~10 % du rayon pour V = 200 km/s : une paroi de 40–60 kpc d'épaisseur vers 400–600 kpc pour la Voie lactée.
- Elle n'est plus « mince » au sens de l'article. Ses effets se limitent aux grands rayons (lentilles au-delà de 300 kpc), à évaluer.

## Verdict E
**PARTIEL.** Le tri sphéroïdes / isolées / galaxies fonctionne avec un seul K_u déjà présent dans l'action (8/8 et 12/13). Mais SPARC n'atteint que 90 % au critère (95 % requis), et la réserve d'histoire (métastabilité des satellites nés polarisés) reste ouverte.
