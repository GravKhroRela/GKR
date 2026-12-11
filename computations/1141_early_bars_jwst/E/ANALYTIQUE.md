# 1141 — E : analyse (e1141.py, out_e1141.txt)

## Q1 — Régime de la charge pendant la formation d'une barre (D/C)
- Fréquence des oscillateurs de charge (1108) : ω0² ≈ 4πGρ_c ν. À 2,2 R_d de M1149-BSG-z5, ω0/Ω ≈ 0,54–0,78.
- La charge est donc un milieu massif lent, pas un fantôme instantané. Elle ne suit pas la perturbation du disque comme la loi statique le ferait.
- La gravité propre de la barre n'est pas amplifiée par la loi sur ce temps court. La charge se comporte comme un réservoir froid qui absorbe le moment cinétique, ce qui favorise la croissance d'une barre une fois lancée. C'est le même mécanisme qui la freine trop ensuite.

## Q2 — La loi d'aire plafonne la composante sombre au centre (D)
- q ≤ a0 partout. Là où g_b ≫ a0, la part de la charge dans le champ vaut q/g ≤ a0/(g_b + a0).
- Pour une galaxie compacte et massive, la charge ne peut donc pas dominer à l'échelle du disque : celui-ci est forcément auto-gravitant.
- Cette part ne dépend que de g_b/a0, ni du décalage spectral, ni de l'histoire, ni de la concentration du halo. C'est la RAR appliquée à l'échelle du disque.

## Q3 — M1149-BSG-z5 (log M* = 10,45 ; R_e = 2,61 kpc ; R_d = 1,56 kpc)
| f_gaz | bulbe | g_b(2,2R_d)/a0 | V_max | ε_ELN | fraction de disque | part de la charge | T_rot |
|---|---|---|---|---|---|---|---|
| 0 | 0 | 2,5 | 202 | 0,72 | 0,75 | 0,25 | 105 Myr |
| 0 | 0,3 | 2,5 | 201 | 0,86 | 0,52 | 0,25 | 105 Myr |
| 0,3 | 0 | 3,6 | 233 | 0,70 | 0,80 | 0,20 | 91 Myr |
| 0,3 | 0,3 | 3,6 | 232 | 0,78 | 0,63 | 0,20 | 91 Myr |
| 0,6 | 0 | 6,3 | 295 | 0,67 | 0,87 | 0,13 | 71 Myr |
| 0,6 | 0,3 | 6,3 | 295 | 0,71 | 0,76 | 0,13 | 71 Myr |

- **ε < 1,1 partout** : le disque est instable aux barres dans toute la fourchette.
- **T_rot ≈ 70–105 Myr** : 10 à 15 rotations en 1,1 Gyr. Une barre se forme en quelques rotations dans un disque froid.
- **Ce qui dépend des baryons** : un disque chaud et turbulent (V/σ faible à z ~ 5) est stabilisé quelle que soit la gravité. C'est cohérent avec une fraction de barres basse (3–7 % vers z ≈ 3,5), et avec des barres là où le disque est assez froid.

## Q4 — Prédiction distinctive
- **(P1)** À l'échelle du disque, la part de la composante sombre est une fonction universelle de g_b/a0, la même à z = 5 qu'à z = 0. Elle ne dépend ni de la masse ni de la concentration du halo.
- Les disques compacts (g_b(2,2R_d) ≳ 2a0) sont donc toujours dominés par leurs baryons. Leur stabilité ne dépend que de leur état thermique (V/σ).
- **Prédiction testable** sur un échantillon JWST (cinématique IFU + photométrie) : la présence de barre devrait être fonction de g_b(2,2R_d)/a0 et de V/σ seulement, sans dépendance résiduelle en masse de halo ni en z à g_b et V/σ fixés.
- **(P2)** Croissance rapide, puis ralentissement rapide : le milieu froid absorbe le moment cinétique. Les barres précoces devraient vite devenir lentes et longues. C'est testable par la vitesse de rotation des barres à z ~ 1–2, mais c'est le même défaut qu'à z = 0.

## Verdicts E
- **C1 OUI**, sous réserve d'un disque assez froid (physique des baryons).
- **C2 OUI** : 10 à 15 rotations disponibles.
- **C3 OUI** (P1), conditionnel : la prédiction est nette, mais elle teste la loi elle-même à l'échelle du disque plutôt qu'un mécanisme propre aux barres.
