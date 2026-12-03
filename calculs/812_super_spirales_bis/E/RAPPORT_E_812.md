# Rapport E — dossier 812 (810bis, super-spirales)

Calcul conforme à `PROTOCOLE_812.md`. Script : `e_812.py`. Sortie brute : `e_812_sortie.txt`.

## Contrôles internes
- **Disque de Freeman.** Pic de V/√(GM/R_d) = 0,6221 à r = 2,150 R_d. La valeur « 0,6232 » imprimée dans le script comme référence était une erreur de mémoire de ma part : la valeur exacte est √0,3870 = 0,622. Le calcul est donc conforme.
- **Loi.** V⁴/(G M a0) = 1,014 pour une masse ponctuelle de 1e11 M☉ à 1 Mpc. C'est l'écart attendu à l'ordre O(y) : g = B(y + 3y² + …), avec y ≈ 2e-3. L'asymptote est correcte.

## Convention principale (M1, R×1, B/T = 0,2, fenêtre [4 ; 8] R_d)

Résultats complets dans la sortie brute.

| | Résultat |
|---|---|
| **T1** | ⟨Δ_L⟩(L) = −0,015 ± 0,015 dex : satisfait. Les baryons étendus font disparaître le « LOI EN DIFFICULTÉ » de 810 ; l'écart venait de l'asymptote ponctuelle. |
| **T2** | 2/3 : NGC5635 (Δ_L = +0,115, Δ_F = +0,010) et UGC12591 (+0,120 / −0,081) passent en figé. UGC12811 (+0,020 / −0,234) est décrit par la loi. |
| **T3** | 11/12. NGC5440 préfère légèrement le figé. |
| **Verdict principal** | **SOUTENU** |
| **Contrôle de chaîne** | 14/15 : la famille F retrouve le log M_h de la table 3. La chaîne est validée. |

## Robustesse

| Variante | T1 | T2 | T3 | Verdict |
|---|---|---|---|---|
| M2 (W1, Υ = 0,6) | oui | 2/3 | 10/12 | SOUTENU |
| **M3 (W1, Υ = 0,9)** | **non (−0,061)** | **1/3** | 9/12 | **RÉFUTÉ** (UGC12591 et UGC12811 décrits par la loi) |
| R×1,4 | oui | 2/3 | 11/12 | SOUTENU |
| B/T = 0 | oui | 2/3 | 11/12 | SOUTENU |
| B/T = 0,4 | oui | 2/3 | 11/12 | SOUTENU |
| Fenêtre [3 ; 6] | oui | 2/3 | 9/12 | SOUTENU |
| Fenêtre [6 ; 12] | oui | 2/3 | 10/12 | SOUTENU |

D'où le verdict au sens du protocole : **SOUTENU FRAGILE**.

## Informations (sans effet sur le verdict)
- **Sans NGC5635 ni UGC12591** (décompositions « extrêmement incertaines » selon les auteurs) : T2 = 0/1, verdict NON SOUTENU. Les deux seuls objets qui passent en figé sont précisément ceux que les auteurs jugent les moins fiables.
- **Tendance de Δ_L sur les objets L.** L'ajustement donne Δ_L = +0,036 + 0,45 log(V/V_seuil). Résidus des objets H par rapport à cette extrapolation :

| Objet | Résidu |
|---|---|
| NGC5635 | +1,9 σ |
| UGC12591 | +0,6 σ |
| UGC12811 | −0,3 σ |

  On ne voit aucun saut significatif au seuil : l'excès des objets H est compatible avec la tendance continue des objets L.
- **Famille F** : « capable » pour 15 objets sur 15. Un halo libre reproduit tout, ce qui laisse la phase figée sans pouvoir discriminant sans la contrainte de Moster.

## Lecture (I)
Le verdict « SOUTENU » est porté uniquement par les deux objets les moins fiables. Il bascule avec un M/L stellaire plausible (Υ_W1 = 0,9), et les données ne montrent pas de marche au seuil. Le test ne réfute pas σ*, mais il ne lui apporte pas de soutien significatif.
