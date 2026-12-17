# 1195 — E : la charge est-elle défavorisée dans un domaine polarisé ? (conditions 1 et 4)

17 décembre 2026. Code : e1195.py et cellules du noyau de calcul (résultats ci-dessous). Unités a0 pour les champs.

## Q1 — Dichotomie

### (a) Sous chute libre stricte : impossibilité nette [D]
Soit E[ρ_b, ρ_c] l'énergie potentielle totale, fonctionnelle invariante par translation, et les accélérations a_b = −∇μ_b, a_c = −∇μ_c avec μ_i = δE/δρ_i. La chute libre de la charge pour toute configuration et toute variation impose ∇(μ_b − μ_c) = 0 partout, donc μ_b − μ_c = C uniforme dans chaque région connexe d'une même phase. Alors δE = ∫μ_b δ(ρ_b + ρ_c) − C∫δρ_c : E = F[ρ_b + ρ_c] − C·N_c. L'énergie ne dépend que de la masse totale, au terme linéaire près (c'est l'obstruction « b + h » de l'auteur, sans symétrie sphérique). Conséquences :
- aucun terme ne peut favoriser les baryons et défavoriser la charge en volume ;
- la seule sélection permise est une constante par phase, C_pol ≠ C_non : un saut de potentiel chimique de la charge **à la paroi**, avec une force sur la charge seule dans la couche de transition (donc une violation locale de la chute libre à la paroi). C'est exactement la chaleur latente de la v26, avec le signe qui **attire** la charge (C_pol − C_non = −σ*²). Le signe inverse la repousserait, mais la sélection de phase de la v26, qui repose sur ce gain, serait à refaire entièrement.

### (b) Dans la branche polarisée de la réduction (h < p) : Δμ_c > 0 [D, Ca]
g_bar − g_mob = (b − v′(h)) + (p − h) > 0 pour h < p (car v′ croît et v′(p) = b). Par rapport à la phase fermée, où la charge sentirait b + h, la charge polarisée sent h + v′(h) : elle perd la quasi-totalité de l'attraction des baryons (v′(h) ≈ h² en champ faible). **Les baryons suivent la loi, la charge n'est plus tenue que par elle-même.** Δμ_c(r) = ∫_r^R a0[b − v′(h)] dr′ (nul au bord), Voie lactée (M_b = 6e10, halo plafonné M200 = 1,7e12) :

| Dilution D | Fraction polarisée (h < p), 0,1–300 kpc | Δμ_c à 1 / 10 / 50 kpc ((km/s)²) | Δμ_c(10 kpc)/V_f² | (g_bar − g_mob)/g_bar à 10 kpc |
|---|---|---|---|---|
| 1 | 0,61 | 14 700 / 39 / 12 | 0,00 | 0,03 |
| 2 | 1,00 | 60 200 / 16 800 / 2 560 | 0,56 | 0,68 |
| 3 | 1,00 | 67 300 / 21 000 / 3 540 | 0,70 | 0,81 |

**C1 : OUI.** Impossibilité nette sous chute libre stricte (hors saut à la paroi) ; Δμ_c > 0 dans la branche polarisée, au prix de la chute libre de la charge (déjà établi en annexe I : chute libre ⇔ h ≥ p).

## Q2 — Conservation [D pour le principe, C numérique en sphérique, O en 3D]
- Les accélérations de la réduction sont exactement les dérivées de la densité d'énergie (théorème de l'enveloppe sur X = max(h, p)) : −∂ε/∂b = g_bar et −∂ε/∂h = g_mob, vérifié sur 600 points (b de 1e-3 à 30, h de 1e-3 à 1, hors du pli h = p) à 1,5e-8 et 1,2e-4 près (différences finies). Les forces sont continues au pli (en h = p, h + v′(h) = b + h) : seule leur dérivée y saute.
- Donc la dynamique radiale (coquilles) dérive de E = (a0²/G)∫ε r² dr + énergie cinétique, indépendante du temps : **l'énergie est conservée** [D].
- **Impulsion** : pour toute énergie E[ρ_b, ρ_c] invariante par translation, Σ_i ∫ρ_i ∇μ_i dV = 0 (Noether) : l'impulsion totale de la matière est conservée **bien que g_mob ≠ g_bar** ; la différence est un échange entre baryons et charge par le milieu, qui se compense globalement [D]. En symétrie sphérique le contrôle est trivial ; la forme 3D de ε (champ vectoriel X, angle entre champ des baryons et champ de la charge, contrainte X ≥ h) n'est pas écrite : **C2 PARTIEL** (principe démontré, réalisation 3D ouverte).

## Q3 — Dilution à l'ouverture du domaine [Ca]
Charge héritée NFW, baryons fixes, orbites circulaires, invariant r³g conservé, sans croisement de coquilles :

| Galaxie | max h/p sur 1–100 kpc avant → après | expansion médiane r_f/r_i | fraction h ≤ p après |
|---|---|---|---|
| M* = 6e10, plafonné | 1,38 → 1,38 | 2,92 | 0,61 |
| M* = 6e10, Moster | 1,94 → 1,94 | 1,00 | 0,00 |
| M* = 1e10, plafonné | 1,09 → 1,09 | 1,90 | 0,68 |
| M* = 1e9, plafonné | 0,82 → 0,78 | 1,44 | 1,00 |

La charge des régions h < p se dilate fortement (elle perd l'attraction des baryons), mais **les régions en excès (h > p) ne bougent pas** : elles sont newtoniennes (« pas de cliquet par le haut », annexe I, structurel). Le découplage dilue là où ce n'est pas nécessaire et pas là où il le faudrait. **C3 : NON.** Pendant la formation, une charge découplée des baryons s'effondre comme une matière noire sans baryons (sa gravité propre, h + v′(h) ≥ h) : on obtient au mieux le profil sans contraction adiabatique, pas la dilution d'un facteur ~2.

Préparation de la condition 2 : avec g_bar = b + max(h, p) et la charge non diluée (D = 1), SPARC (153) donne **51 %** des galaxies à 5 % de la loi avec des halos plafonnés (écart max médian 4,7 %, q90 32 %), 20 % avec Moster. Il manque toujours un facteur de dilution ~2 dans les régions en excès.

## Q4 — Où la non-chute libre se voit [D, I]
- **Baryons** : rien tant que h ≤ p (la loi est exacte quelle que soit la charge).
- **Satellites dans l'hôte** : non polarisés (une polarisation par milieu) ; leur charge tombe avec leurs étoiles : rien.
- **Risque principal : galaxies polarisées dans un champ extérieur** (membres de groupes et d'amas, galaxies qui tombent dans un groupe). Dans la branche h < p, la charge ne sent presque pas les baryons, y compris, si la forme 3D le confirme, ceux de l'hôte : elle se séparerait de ses étoiles pendant la chute. La v26 rend les membres polarisés au-dessus de V ≈ 30–55 km/s. Or les lentilles galaxie–galaxie dans les amas détectent des sous-halos attachés aux galaxies membres. Test à faire en priorité, avec la forme 3D (le choix du centre et la lecture de h incluant la charge de l'amas décident du résultat).
- **Fusions** : la charge des deux galaxies, découplée des baryons, devrait se comporter comme une composante sans collisions qui ne suit les étoiles que par sa propre gravité.
**C4 : pas de contradiction établie ; un risque identifié (membres d'amas).**

## Verdict E
- **Condition 1** : réponse nette. Sous chute libre stricte, impossible (seul un saut de potentiel chimique à la paroi est permis, de signe opposé à la chaleur latente actuelle). Dans la branche polarisée de la réduction, Δμ_c > 0 existe déjà : la charge perd l'attraction des baryons pendant que ceux-ci suivent la loi.
- **Condition 4** : énergie conservée (forces = dérivées exactes) ; impulsion conservée pour toute énergie invariante par translation ; la forme 3D reste à écrire.
- **Mais la dilution ne vient pas** : les régions en excès sont newtoniennes et ne se vident pas. La condition 2 ne passe pas sans un ingrédient de plus qui agisse **du côté de l'excès** (h > p) — exactement le manque identifié en annexe I (« un terme sensible à l'écart du côté de l'excès »).

## Ce que ce dossier ne doit pas affirmer
1. Que la branche polarisée respecte la chute libre de la charge.
2. Que la conservation est démontrée en 3D (principe oui, réalisation non).
3. Que le découplage dilue la charge là où SPARC l'exige.
4. Que les membres d'amas sont compatibles (non calculé ; risque).
5. Qu'un saut de chaleur latente inversé est compatible avec la sélection de phase de la v26 (non examiné).
