# 1228 — BILAN : chasse aux pépites dans le modèle complété par l'analogie supraconductrice

19 décembre 2026. V seul (V/V_1228.md, scripts et sorties dans V/), relu par E. E a revérifié à la main la solution exacte y₀ = (λ² − 1)/6λ (de y + λG̃′(y) = 0, avec G̃′ = 3y² − y√(1+9y²)), ainsi que les relations de Widom et de Rushbrooke.

## Pépites retenues (par importance)
1. **Les exposants du point de Dirac [D, N], NOUVELLE.** Les trois lectures de « Une raideur critique » sont les exposants de champ moyen du point critique de Dirac :
   - le champ résiduel |ε_G|a₀ donne β = 1 ;
   - la constante G_N(1 + 1/ε_G) donne γ = 1 ;
   - la loi profonde, q ∝ g_b^{1/2}, est l'isotherme critique, δ = 2 ;
   - l'énergie du vide polarisé spontanément, −|ε_G|³a₀²/6, donne α = −1.
   - Ces exposants vérifient γ = β(δ − 1) et α + 2β + γ = 2.
   - La fin des plateaux en r_M/ε_G est le croisement g_b ~ ε_G²a₀. Au premier ordre, g_b = ε_G q + q²/a₀ : l'écart à la criticité n'agit que par g_b/ε_G²a₀, ce qui redonne exactement le seuil ε_G ≲ 1,3×10⁻⁴ de l'article.
2. **La loi comme équation de gap avec source [D, N], NOUVELLE.** y = g_b/2B + λy∫N/E.
   - Le champ des baryons joue le rôle d'un champ de paires extérieur, et q celui de l'amplitude de paires induite, saturée à a₀ = B∫N.
   - Pour λ > 1 et sans source, la solution est exacte : y₀ = (λ² − 1)/6λ, d'où q₀ = a₀(λ² − 1)/λ, avec ε_G = 2(1 − λ)/λ.
   - Le champ résiduel |ε_G|a₀ est le gap BCS, de coefficient B/2N′(0), fixé par la seule pente de N (vérifié en dimensions 2, 3 et 4).
3. **Le vide de la GKR est un point critique quantique [D, N], NOUVELLE.**
   - T_c = 0 à λ = 1, et Δ(0)/k_BT_c → 2 ln 2 ≈ 1,386 au voisinage critique (1,764 en BCS). Le calcul est fait ici ; que ce soit le résultat connu des densités d'états linéaires est cité de mémoire.
   - **Correction de l'article** : la température n'agit pas comme un ε_G uniforme, l'effet est confiné aux champs y ≲ θ. Pour la cohérence avec ε_G ≲ 1,3×10⁻⁴, il faut θ ≲ 6×10⁻⁴ (écart linéaire) et 3×10⁻⁷ (quatre états), au lieu de 2×10⁻³ et 5×10⁻⁶. θ et D′ sont à définir dans le texte.
   - a₀ ne dépend pas de θ.
4. **Le coefficient 5/8 [D, N].** C'est un moment négatif régularisé, 5/8 = ½ − ½ pf⟨z⁻²⟩ (partie finie d'Hadamard), dont la part ½ est universelle. Pour une mesure quelconque des couches : a_sat/a_prof = 2ρ(0)⟨Δ⟩ et C = ½ − pf⟨Δ⁻²⟩/8ρ(0)².
5. **a₀ est constant avec le décalage spectral [D], prédiction énoncée.** a₀ = c²√(Λ/72) ne dépend pas de z ; une échelle liée à H(z) serait 1,8 fois plus grande à z = 1 et 3 fois à z = 2. Avec Planck seul, a₀ = (1,105 ± 0,011–0,015)×10⁻¹⁰ m/s² ; la valeur adoptée est 2,4 % plus haute (1,8–2,5σ de l'erreur Planck seule).
6. **La longueur de cohérence [D, N], nouveauté faible.**
   - ℓ = √(K_u/Π₀) = 349 kpc est la longueur de cohérence du champ d'état à la densité de naissance, avec Gρ_naiss ℓ² = πV_∞²/2 exactement (σ* s'élimine).
   - Le « 4,4 » de l'article vaut exactement π√2.
   - Loin de toute charge, un domaine uniforme ne naît que si son rayon dépasse √2 ℓ (ρ/ρ_naiss − 1)^(−1/2).
7. **Le facteur a = 1 du triplet [D, N, P] : l'accord avec Clogston–Sarma reste une coïncidence.** a est exactement le rapport des coefficients de la pénalité et du terme K² de l'horloge, et a = 1 est posé. L'équation de gap des couches donnerait un autre triplet : le triplet 1 : ½ : ¼ appartient au secteur de sélection.

## Écartés
- **P5 fausse.** Au point critique, l'énergie de condensation est nulle (elle varie comme |λ − 1|³) : ε_Λ n'est que l'unité d'énergie des rotors.
- **Coïncidence :** ℓH₀/V_∞ ≈ √2, qui équivaut à α = (2πσ*/3c)² et varie de 1,04 à 1,48 sur les fenêtres admises.

## Réserves
- Les exposants de champ moyen du point de Dirac et le rapport 2 ln 2 sont rapprochés de la littérature de mémoire.
- Une borne ε_G ≲ 1,4×10⁻³ tirée des lentilles faibles serait une interprétation [I], car l'épuisement et la paroi coupent la loi avant ces rayons.

## Pour l'article (à proposer à l'auteur)
- Insérer les pépites 1, 2, 3, 6 et la précision sur 5/8 (phrases LaTeX prêtes dans V_1228.md) dans l'annexe A, après « La loi des rotors, une équation de gap critique » ; une phrase sur a₀ indépendant de z dans les constantes ou la cosmologie.
- Corriger les seuils thermiques de la réalisation à quatre états (2×10⁻³ → 6×10⁻⁴ ; 5×10⁻⁶ → 3×10⁻⁷) et y définir θ et D′.
