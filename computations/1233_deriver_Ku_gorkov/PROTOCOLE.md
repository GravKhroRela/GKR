# 1233 — PROTOCOLE : dériver K_u à la Gor'kov

Écrit le 19 décembre 2026, avant tout calcul. Accord de l'auteur : « ok pour Dériver K_u à la Gor'kov ». Référence : v27 du 19 déc. (`V/gkr_v27_ref.tex`) ; rapport du dossier 1232 (`V/ref_V_1232.md`). **Analytique d'abord.** Vocabulaire : « charge temporelle » / « la charge » ; jamais « matière noire/sombre », « énergie sombre », « écrantage ».

## Constat
- K_u ≃ 4×10²⁹ J/m est ajusté [A] sur le tri des naines (V_∞ = (2GK_u/πσ*²)^{1/2} ≈ 16,5 km/s). Sa forme (métrique de Fisher–Rao de λ) est géométrique [D] ; sa valeur ne l'est pas.
- La relation du dossier 1173, κ = (2/27)σ*²V_∞²/a₀², équivaut exactement à **K_u = (3π²/4) κ ε_Λ**, avec ε_Λ = B²/4πG (B = 6a₀) l'énergie du vide portée par les rotors [P] et κ = 0,1 kpc² la cohésion [A] ; numériquement 3,88×10²⁹ J/m contre 4×10²⁹ (accord ~3 %). 2/27 = 2⟨Δ²⟩ (moyenne uniforme des couches).
- Gor'kov (1959) : le coefficient de gradient de Ginzburg–Landau vaut, à normalisation près, (énergie de condensation) × ξ². La relation ci-dessus a cette forme, avec √κ comme longueur de cohérence et ε_Λ comme densité d'énergie.
- Obstacles connus (1232) : à champ nul, rotor actif et rotor bloqué sont le même état (𝓕(0, u) = 0) ; ε_Λ est présente dans les deux phases ; la cohésion seule, à travers la polarisation 𝐗, ne donne qu'une raideur ∝ q², 10⁻⁴–10⁻⁶ de K_u ; le contraste « microscopique » |S_a − S_b|² = 2Δ²(1 − Δ/E) entre rotor actif et bloqué s'annule en champ nul et tend vers 2Δ² en champ fort.

## Questions
1. **Que distingue un rotor actif d'un rotor bloqué ?** Dans la réalisation à quatre états et dans la représentation géométrique (vecteur interne 𝐒 = (𝐝, z) de norme Δ ; bloqué : 𝐝 = 0, z = Δ), quel degré de liberté interne porte l'activité ? Existe-t-il un contraste d'état *à champ nul* entre actif et bloqué (une contrainte, un nombre quantique, une projection Γ₄) qui puisse coûter quand deux rotors voisins diffèrent ? Si non, le dire franchement : la dérivation est alors impossible dans la construction actuelle.
2. **Modèle sur réseau.** Construire un réseau de rotors (pas d, cohésion entre voisins de raideur κ, couches Δ ∈ [0, 1/3] en unités de B, énergie du vide des rotors ε_Λ = B²/4πG portée par site [P]). Calculer l'énergie d'une frontière plane libre/bloqué (tension, profil, largeur) et la raideur effective du champ d'activité à grande échelle, K_eff. Vérifier si K_eff = c × κ ε_Λ et calculer c ; comparer à 3π²/4. Distinguer ce qui est déduit (de la cohésion telle qu'écrite dans l'action, κ|D𝐗|²) de ce qui demande une hypothèse nouvelle (couplage entre les vecteurs internes 𝐒 de voisins, et non seulement entre leurs polarisations), et dire si cette hypothèse est la même cohésion lue au niveau microscopique ou un terme nouveau.
3. **Le facteur 3π²/4 et le 2/27.** Si un coefficient sort, retrouver 2⟨Δ²⟩ et π²/… par le calcul ; sinon, dire quel facteur sort et l'écart.
4. **Conséquences.** Si K_u se déduit : prédiction V_∞² = 2GK_u/πσ*² = (3π/2)Gκε_Λ/σ*² (chiffrer), lien entre les cœurs des naines (κ) et leur tri (V_∞) ; ce que cela change aux statuts (K_u de [A] à [D] conditionnel) ; ce que cela ne change pas (la paroi : raideur constante). Vérifier que la raideur dérivée ne dépend pas du champ (ou, si elle en dépend, comment), et ce que cela fait au tri des naines et au bilan de paroi.
5. **Gor'kov, vérifié.** Écrire précisément la relation de Gor'kov (coefficient de gradient de GL en fonction de N(0), v_F, T_c ; ou H_c²ξ²) avec références vérifiées en ligne, et dire honnêtement jusqu'où l'analogie tient (dans un supraconducteur la différence d'énergie entre phases existe à champ nul ; ici non).

## Critères
Verdict par question ; statuts [D]/[N]/[C]/[Ca]/[I]/[O]/[P] ; chiffres vérifiés numériquement ; références vérifiées en ligne. Ne rien forcer : « impossible dans la construction actuelle » est une réponse acceptable si c'est le cas.

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
