# 1210 — BILAN : freinage de la barre par la charge soutenue — FAVORABLE sous conditions, mais la charge freine trop peu à elle seule

18 décembre 2026. E : E/ANALYTIQUE.md, e1210.py (Q0 à Q3). V : V/V_1210.md et quatre scripts (code propre, n'a pas lu E ; Q0 à Q5). E et V s'accordent sur Q0 à Q3 à 10 – 30 % près (deux modèles de baryons voisins).

## Image
La barre tourne comme une cuillère dans un liquide. La charge soutenue ne se laisse pas remuer n'importe comment : chaque petit élément est retenu par un ressort (le soutien) et il ne peut absorber qu'une énergie limitée avant de toucher la paroi |q| = a0. La question était : ce plafond suffit-il à empêcher la charge de freiner la barre comme le ferait un halo ?

## Résultats
- **Q0 [N] — les fréquences de 1179 ne sont pas reproduites.** Avec s = 4πGρ_c (définition écrite), E et V trouvent des fréquences 30 à 45 % plus basses que le tableau de 1179 (par exemple ω_⊥ = 61 contre 111 km/s/kpc à 4 kpc). Les champs q0 sont proches ; c'est s qui diffère d'un facteur ≈ 3. La définition utilisée en 1179 reste à retrouver [O]. Conséquence : la résonance ⊥ tombe à 3,2 – 3,5 kpc (dans la barre), la résonance ∥ à 5,5 – 6,3 kpc.
- **Q1 [D] — plafonds confirmés** : ε_⊥ = [5a0²/3 − 𝒱(q0)]/s ≈ 9,2e3 (km/s)², ε_∥ = ε_⊥ − 𝒱'(q0)(a0 − q0)/s ≈ 1,9e4 (km/s)². Forme close de 𝒱 vérifiée par V.
- **Q2 [D] — bilan confirmé**, avec deux corrections de V : (a) le critère d'arrêt porte sur la somme des canaux ⊥ + ∥, pas sur ⊥ seul ; (b) I doit être le moment d'inertie effectif de la barre, étoiles piégées comprises (≈ 2,4e11 M☉ kpc², estimation indirecte, Chiba 2023).
- **Q3 [N]** : Λ_⊥ ≈ 2 / 1 / 0,5 et Λ_∥ ≈ 6 / 3 / 1,6 pour I = 5e10 / 1e11 / 2e11. Le plafond du canal ⊥ mord pour une barre lourde ; celui du canal ∥ ne mord presque jamais.
- **Q4 [D pour la classification, Ca pour les nombres] — traversée non linéaire (V)** :
  - ⊥ est raidissant ; Ω_b décroît, la traversée est anti-autorésonante : pas de capture, l'énergie absorbée sature à 0,2 – 0,5 fois le plafond de paroi. **Le canal ⊥ prend donc beaucoup moins que prévu** ;
  - ∥ est adoucissant, donc autorésonant, mais au forçage réel la traversée reste presque linéaire ;
  - l'exposant 0,7 – 0,85 de 1179 n'est qu'une valeur de transition.
- **Q5 [Ca] — pression (V)** : le déplacement ⊥ est un cisaillement que la pression ne rappelle pas ; la résonance ⊥ ne fuit pas sous forme d'ondes. Seul ∥ fuit, et il ne saturait pas. La saturation ⊥ survit, sauf dissipation à petite échelle dans la charge [O].
- **Incohérence relevée par V** : les taux linéaires −94/−101 de 1179 exigent une barre deux fois plus forte que la valeur standard (A ≈ 0,04 au lieu de 0,02, Chiba, Friske & Schönrich 2021). Ils ne doivent plus être combinés avec les Λ de ce dossier.

## Critères
- **C1 (Λ_⊥ < 1)** : OUI pour I ≥ 2e11 (donc pour I_eff), limite à 1e11, NON à 5e10. Insuffisant seul, puisque Λ_∥ > 1.
- **C2 (freinage ≤ 8,7 km/s/kpc/Gyr)** : OUI dès I ≥ 1e11. Freinage final, forçage standard : 1,8 – 2,9 à I = 1e11, 0,2 – 0,75 à I_eff ; avec l'Ω̇_lin de 1179 : 2,8 – 8,9. À I = 5e10 : 5 – 25, défavorable.
- **C3 (pression)** : oui pour ⊥, sauf dissipation interne ; la fuite d'ondes ne concerne que ∥.

## Verdict
**Favorable au sens du protocole : la charge soutenue ne freine pas la barre comme un halo.** La raison n'est pas l'image d'un superfluide traversé sans interaction, mais un mélange de deux effets : le canal ⊥ (le plus fort) se désaccorde de lui-même avant d'avoir pris beaucoup d'énergie, et le canal ∥ est faible parce que sa résonance tombe à l'extérieur, où le forçage est cinq fois plus petit.

**Mais le freinage par la charge seule (≈ 1 – 3) est en dessous de la valeur déduite du courant d'Hercule (−4,5 ± 1,4, Chiba, Friske & Schönrich 2021).** Ce n'est pas un échec : cette valeur suppose un modèle, et le disque, le gaz et les étoiles freinent aussi la barre. Mais il faut maintenant le freinage par les baryons seuls, dans la même géométrie, pour comparer à l'observation [O].

## Statuts
Plafonds et bilan [D] ; classification Duffing [D] ; nombres [N, Ca] ; I_eff [I] ; s de 1179 [O] ; dissipation interne [O].

## Suites
1. Retrouver la définition de s utilisée en 1179 et corriger son tableau.
2. Freinage par le disque et le gaz seuls (calcul de Tremaine–Weinberg ou équivalent), à ajouter à la part de la charge.
3. Borne sur une dissipation interne de la charge (elle supprimerait la saturation ⊥).
