# 1265 — BILAN : une GKR minimale — criticalité + sélection thermodynamique, sans parois

20 décembre 2026. Mode à temps limité : le rapport de V (V/V_1265.md ; lib1265.py, v1_frontiere, v2_amas_fond_bord, v3_bord_B et sorties) tient lieu d'analyse. V reproduit les chiffres de 1136 (m_crit = 4,59 eV à 300 kpc pour 10⁹ M☉). E a recalculé la frontière de cohérence (D = 2,612, s = V/√2, ρ de la loi) : 319–783 kpc à 3 eV, 460–1 127 kpc à 2,5 eV, 2,9–7,0 Mpc à 1 eV pour V = 300–50 km/s, conforme à r_f ∝ m⁻²V^(−1/2) ∝ m⁻²M_b^(−1/8) ; la masse de bascule M_sw ∝ m⁻⁴ redonne 3,2×10¹² M☉ à 3 eV à partir de 6,6×10¹² à 2,5 eV.

## Verdict
**Une formulation plus simple garde P1 (criticalité) et P2 (sélection thermodynamique) et fait disparaître la paroi — mais seulement si mc² ≈ 2,5–3 eV (fenêtre honnête 2–3,4 eV).** Elle ne règle pas l'inventaire du premier Mpc ni la rotation héritée.

## Résultats
1. **Inventaire [D]** : P1 et P2 n'utilisent ni u, ni K_u, ni σ*, ni Π₀ comme tension, ni étiquettes, ni rotation interne ; ces ingrédients ne servent qu'à la sélection et à la paroi. Peuvent tomber : K_u, u_k, σ*, Ĉ, les 4 règles d'étiquettes, η/χ/K_⊥, γ ; les rotors et trios deviennent une lecture [I]. Sans couche λ < 1, la criticalité est exacte dans tout le domaine.
2. **Variante A pure** (loi là où la charge est condensée) : échoue — charge froide condensée partout (fond actif) ; bord portant la tension q_b²/8πG = ρV²/2 qu'un gaz de Bose isotherme ne porte pas [D] (le front recule et se referme en 3–16 Gyr).
3. **Variante B** (expansion des tranches) : ne distingue rien (K − 3H/c ~ 10⁻⁶ H/c) ; en version énergétique (Π₀), le sac revient.
4. **Ce qui marche : A′ ∧ B cinématique [P]** : le vide est critique là où la charge a rebroussé chemin (θ_c ≤ 0) ; il ne soutient que le mode condensé dominant de chaque domaine connexe ; bord du condensat lisse ; bord cinématique (0,7–3,8 Mpc) portant seulement 2×10⁻³–10⁻² Π₀.
5. **Galaxies [N]** : frontière de cohérence centrée par construction (aucun mode propre de paroi) ; 0,30–0,94 Mpc à 3 eV, 0,43–1,35 Mpc à 2,5 eV, 2,7–8,4 Mpc à 1 eV ; SPARC porté à 100 % jusqu'à 5 eV ; si la chaleur reste dans le cœur, r_f est 3,7 fois plus petit.
6. **Amas [C]** : la condensation fait le tri : M_sw ∝ m⁻⁴, 6,6×10¹² M☉ à 2,5 eV, 3×10¹² à 3 eV (observé : M500 = 5×10¹²–1,2×10¹³). À 1 eV, rien n'est éteint sous 3×10¹⁴ M☉ : il faudrait garder σ*, donc le sac. Les amas pauvres (10¹⁴ M☉) gardent une coquille condensée au cœur.
7. **Paramètres [A]** : m est ajusté sur la bascule et remplace σ*.
8. **Inchangé ou déplacé** : inventaire du premier Mpc (×0,4–5 selon M*/M_b, ordre de 1254) ; rotation héritée (1264) inchangée ; chaleur (1257) déplacée vers l'enveloppe, pas résolue ; satellites : une règle « un mode soutenu par domaine » [P] remplace les 4 règles d'étiquettes ; P2 devient conditionnel en A′ (la composante normale ressent la gravité) ; a₀ = c²√(Λ/72) gardé comme postulat de forme (géométrie du faisceau).

## Proposition v28 (non appliquée)
Cœur P1 + P2 à domaine donné ; une seule section « Où la loi vaut » (A′ ∧ B cinématique) ; rotors et trios en annexe, comme lecture. Bloc LaTeX dans V/V_1265.md.

## Décision demandée à l'auteur
Passer de mc² ≈ 1 eV à ≈ 2,5–3 eV (compatible avec 1136, 1252, 1257).

## Références
Mistele et al. 2024 (arXiv:2406.09685) vérifiée ; Moster 2013, Dutton–Macciò 2014, Penrose–Onsager de mémoire.
