# 1279 — BILAN : la cohésion portée par le gap (GL-B), et contrôle de trois pépites

22 décembre 2026. E : E/ANALYTIQUE.md, E/e1279.py (solveur C E/glb.c). V : V/V_1279.md, solveur et ajustements propres, E/ jamais lu.

## Verdict

GL-B (coût de gradient sur le gap, w = q/s = 6a₀y) ajuste SPARC un peu mieux que la cohésion constante, mais **ne résout pas** la tendance de κ avec la masse [C], et l'analytique lui est défavorable : seule la cohésion portée par q est un contact entre quanta et garde la preuve de convexité du théorème de sélection [D]. **La cohésion de la v28 est maintenue.** Les trois pépites contrôlées sont confirmées.

## Analytique [D]

1. Famille w = q + μ𝒱'(q) : μ = 0 (v28), 1/2 (GL-B), 1 (g = 𝒰₁'(q)). L'égalité w = (g + q)/2 vaut avec g = 𝒰₁'(q), donc pour le champ réel seulement sans cohésion (V).
2. Contact local en densité ⇔ w ∝ q (en sphère, 4u²w_uu + 2u w_u − 2w = 0 dans le vide, solutions u et u^{−1/2}).
3. Le terme de gradient n'est convexe sur tout [0, a₀] que pour μ = 0. GL-B n'est convexe ni en w ni en q (E et V) ; V établit néanmoins l'unicité sur ses 765 équilibres (4 590 départs).
4. Un échange entre couches voisines donne un gradient sur la polarisation, donc sur q ; sur le gap complet, il ajouterait un contact charge–baryons.
5. Raideurs GL-B : K_L = κ(1+s²)²/4s⁶, K_T = κ/s² ; longueur longitudinale croissante en champ fort (κ/4s³), décroissante pour la v28 (κs³).

## SPARC (critères fixés d'avance)

| | E (149 gal.) | V (153 gal.) |
|---|---|---|
| Δχ² à la loi : κ constant / GL-B / n = 2 | −502 / −636 / −771 | −696 / −957 / −1180 |
| GL-B − κ constant (pire dans) | −134 (8,8 %) | −261 (1,4 %) |
| GL-B − n = 2 (pire dans) | +135 (87,6 %) | +223 (93,6 %) |
| ρ(κ, M_b) : κ constant / GL-B / n = 2 | 0,67 / 0,58 / 0,35 | 0,67 / 0,60 / 0,34 |

- GL-B PRÉFÉRÉE à κ constant : E et V d'accord, de justesse pour E. Le gain de V est concentré (NGC 2403 : −112, contre +15 chez E ; écart non élucidé).
- TENDANCE : NON (seuil 0,52), E et V d'accord.
- GL-B contre n = 2 : indécis pour E, n = 2 devant pour V ; les deux sont près du seuil de 90 %.

## Hypothèse sur la tendance [I, O]

L'ajustement sphérique d'un disque mince absorbe un déficit q_disque/q_sphère = (1 + t²)^{−1/4}, t = 2πGΣ/g_b, par une cohésion apparente ∝ R_d²(q/a₀). Contrôle E (60 galaxies) : ρ(κ/R_d², M_b) = −0,18 contre 0,67 pour κ ; mais à masse fixée la corrélation avec R_d est nulle, et l'amplitude observée dépasse la prédiction de plusieurs fois. À trancher par la cohésion résolue en disque (dossier 1280 proposé).

## Pépites contrôlées

- **Deux groupes de même masse [C]** : seuils 352,76 et 304,85 km/s (b_P = 10 et 20 kpc), frontière b_P = 18,06 kpc à 311 km/s, cœur de 12,1 kpc et 0,19 % de la charge. E = V. Équilibre unique (convexité).
- **Borne des systèmes compacts [D, C]** : ⟨S⟩/(κ⟨1/S⟩) en distances projetées équivaut à ⟨s⟩/(2κ⟨1/s⟩) en distances 3D, la forme de V (projection : ⟨S⟩ = (π/4)⟨s⟩, ⟨1/S⟩ = (π/2)⟨1/s⟩) ; 8a²/3κ pour Plummer dans les deux cas, atteinte à 0,1 % près par le calcul direct de V. Le protocole ne définissait pas S.
- **Le ⅝ mesure la rigidité [D, C]** : 5/8 (fond fixé), 7/8 (une amplitude libre, l'autre fixée), 1 (deux libres). E = V.

## Ouvert [O]

Énergie W(w) − g_b w + (κ/2)|Dw|², strictement convexe et portée par le gap, signalée par V, non ajustée ; cohésion en disque mince.
