# Protocole 809c — σ observé : un seuil σ* garde-t-il souples les galaxies SPARC et figés les groupes X et les amas, au cœur compris ?

Ce protocole a été écrit le 1er décembre 2026, avant tout calcul. Les critères ne seront pas modifiés ; tout écart sera déclaré « hors protocole ».

## Données

**Galaxies SPARC (175), population S.**
- σ_S = V_flat/√2, avec V_flat lu dans la table MRT, champ 16 (index 15).
- Si V_flat = 0, on prend σ_S = max(V_obs)/√2 (déclaré).

**Groupes X, population F_g.** Gastaldello et al. 2007, tableau 4, fichier `donnees/donnees_web/gastaldello07_table4.csv`.
- Ces données sont non fiables : extraction web, et les colonnes du deuxième lot ont été lues dans l'ordre.
- Pour chaque groupe :
  - on construit un profil NFW de concentration c_Δ et de rayon r_Δ, normalisé par M_Δ (masse totale) ;
  - H0 = 70 pour r_Δ, sans conversion.

**Amas X-COP (12), population F_a.** NFW (c200, MHSE200, R200), conventions 807.

**Fichier « milgrom10 ».** Il n'est plus utilisé : il est non fiable et incohérent (gaz trop faible, M_dyn trop élevées, NGC 5371 en double).

## Contrôle « figé requis » pour les groupes

- On calcule la masse MOND enclose en r_Δ :
  - M_b = f_gas,Δ M_Δ + M*, avec M* = 1,0 × L_K (en M☉) ;
  - g = glaw(G M_b / r_Δ²) ;
  - M_MOND = g r_Δ² / G.
- Un groupe « exige le figé » si M_MOND/M_Δ < 0,8.
- Les autres groupes sont exclus de F_g et déclarés.

## Dispersion du condensat dans les objets figés

- σ_J(r) est la dispersion de Jeans isotrope du NFW total, prolongé sans troncature jusqu'à 100 r_Δ.
- Elle est évaluée sur r ∈ [10 kpc ; r_Δ] pour les groupes et sur [10 kpc ; R500] pour les amas.
- **Variante (information) :** on ajoute la galaxie centrale, modélisée par un profil de Hernquist de masse M* = 1,0 L_K et de paramètre a = 5 kpc ; la Jeans est calculée dans le potentiel total.

## Critère

1. **Valeur figée la plus basse.** σ*_F = min sur F_g ∪ F_a de min_{r ∈ [10 kpc ; R]} σ_J(r).
2. **Galaxies compatibles.** N_S,ok = nombre de galaxies avec σ_S < σ*_F × 10^(−0,02).
3. **Si N_S,ok ≥ 158 :** **PASSE**. Tous les objets figés restent au-dessus du seuil hors du cœur de 10 kpc.
4. **Sinon,** on prend σ* = le 158ᵉ σ_S par ordre croissant, multiplié par 10^0,02. On compte alors :
   - N_a : nombre d'amas dont r_s > 10 kpc, où r_s est le plus grand r tel que σ_J(r) < σ* ;
   - N_g : nombre de groupes dont r_s > 10 kpc.

**Verdicts (convention principale, NFW seul) :**

| Verdict | Condition |
|---|---|
| **PASSE** | point 3 rempli |
| **PARTIEL** | N_a = 0 et N_g ≤ 2 |
| **ÉCHOUE (critère d'abandon de la piste σ locale)** | dans tous les autres cas |

**Information :** on donne les 6 galaxies et les objets figés qui fixent les seuils, ainsi que les r_s.

## Organisation

- E et V travaillent indépendamment, dans 809_depairage/E et 809_depairage/V, avec des fichiers suffixés _c.
- python3 -I -B, numpy et scipy.
- Rien n'est écrit dans /tmp ; aucun processus n'est tué.
