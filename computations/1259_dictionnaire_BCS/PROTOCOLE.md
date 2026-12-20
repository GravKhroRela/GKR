# 1259 — PROTOCOLE : dériver K_u, Π₀ et σ* par un dictionnaire BCS à paramètre d'ordre tensoriel (³He)

Écrit le 20 déc. 2026 avant tout calcul. Lire V/CONTEXTE.md, V/CONTEXTE_HE3.md, V/ref_V_1242.md (voie NJL, rejetée par l'auteur parce qu'elle ne dérive ni σ*, ni K_u, ni Π₀), le hamiltonien de cellule V/H_cell_auteur.tex (privé), la note V/note_rotation_auteur_v2.tex (§3–4, §30–33, §45) et la v27.

En BCS, trois grandeurs macroscopiques sortent de N(0), v_F, Δ (ou T_c) avec des rapports sans dimension fixés : énergie de condensation f_c = N(0)Δ²/2, raideur de gradient K ∝ N(0)ħ²v_F²/T_c² (³He : K₁ = K₂ = K₃ en couplage faible), longueur de cohérence ξ₀ = ħv_F/πΔ, saut de chaleur spécifique 1,43, Δ = 1,76 k_BT_c, coefficients β₁…β₅ de ³He dans les rapports −1:2:2:2:−2.

## Questions
1. **Dictionnaire.** Proposer, **avant toute comparaison numérique**, une ou plusieurs identifications GKR ↔ BCS (qu'est-ce qui joue N(0), v_F, Δ, T_c, la densité superfluide ?) motivées physiquement (la chaleur latente σ*² par unité de masse, Π₀ comme énergie de condensation ∝ H², K_u comme raideur, ℓ = √(K_u/Π₀) = 349 kpc comme longueur de cohérence). Les écrire dans PROPOSITIONS.md horodaté avant les calculs.
2. **Comptage.** Pour chaque dictionnaire : combien d'entrées, combien de sorties ? Une relation ne compte que si elle prédit une grandeur à partir des autres sans paramètre libre (ex. ℓ = ħ_eff v/πΔ avec v et Δ fixés ailleurs ; ou un rapport sans dimension K_u/(ρσ*²ℓ²), Π₀/(ρ_nais σ*²), etc.).
3. **Test.** Confronter aux valeurs GKR (K_u = 4×10²⁹ J/m avec fenêtre ×0,125–0,42 ; Π₀ = 3,45×10⁻¹⁵ Pa ; σ* = 248 km/s ; ρ_nais = Π₀/σ*² = 6,6 ρ_crit ; a₀ ; H). Rappels d'erreurs passées à ne pas refaire : « ℓ ≈ σ*/(10H) » n'est que K_u réécrit (1243) ; « σ*²ρ_nais = Π₀ » n'est pas une pression (1250).
4. **Anti-numérologie.** Pour toute coïncidence trouvée, estimer la probabilité d'une coïncidence aussi bonne avec des combinaisons au hasard des mêmes constantes (comptage des combinaisons essayées). Lister toutes les combinaisons essayées.
5. **Synthèse franche** : un dictionnaire dérive-t-il au moins une des trois grandeurs ? Sinon, dire ce qui manque (quelle échelle microscopique devrait être fixée).

## Critères
Statuts ; code ; références vérifiées en ligne (BCS 1957, Leggett 1975 RMP, Vollhardt–Wölfle) sinon « de mémoire ». Ne rien forcer.
