# 1273 — CONTEXTE pour V (autonome ; tiré de la v28 de la GKR et de la revue de la phase polaire)

## Couches et équation de gap (v28)

L'équation d'état du vide se décompose en couches d'énergie ξ ∈ [0, 1/3], de densité d'états N(ξ) = 3ξ. Chaque couche est un pseudo-spin BCS d'énergie E = √(ξ² + y²), y étant le champ réduit (gap) ; le champ des baryons g_b est un champ de paires extérieur, B = 6 a₀.
Énergie : F(y) = y²/2 + G(y), G(y) = ∫₀^{1/3} N(ξ)(ξ − √(ξ² + y²)) dξ. Criticité : F″(0) = 1 − ∫N dξ/ξ = 0.
Équation de gap avec source : y = g_b/(2B) + y K(y), K(y) = ∫₀^{1/3} N(ξ)/√(ξ² + y²) dξ = √(1 + 9y²) − 3y (θ = 0).
Loi : g_b = 2B y[1 − K(y)], q = B y K(y) ; en champ faible q ≈ √(a₀ g_b).
Écart à la criticité : avec un couplage ν = 1/(1 + ε_G/2), F_ν = y²/2 + νG ; ε_G > 0 donne en champ faible une dynamique newtonienne de constante G_N(1 + 1/ε_G) et termine les plateaux vers r_M/ε_G ; ε_G < 0 polarise le vide spontanément (champ résiduel |ε_G| a₀). Garder 99 % du supplément profond jusqu'à g_b = 4×10⁻⁵ a₀ exige |ε_G| ≲ 1,3×10⁻⁴. Déformation non renormalisée N = 3ξ(1 + εξ) : ε_G ≃ −ε/3. Densité N ∝ ξ^p : réponse q ∝ g_b^{1/(p+1)}.
Température des couches θ (écart linéaire) : noyau ∫N tanh(E/θ)/E dξ, ε_G(θ) = 6θ ln 2.

## Les rotors (annexe A de la v28)

Un rotor de la couche Δ est un vecteur interne S = (d, z) de norme Δ, dont la partie d est tangente aux tranches de l'horloge (feuilletage) et z la composante selon la normale. Dans un champ réduit y (tangent), son énergie ½|y − d|² + ½(Δ − z)² a pour minimum ½(√(Δ² + y²) − Δ)². La distribution uniforme des Δ sur [0, 1/3] découle de Δ = |n·m|/3, avec n et m deux directions indépendantes dont l'une au moins est isotrope (théorème d'Archimède ; 1/3 = 1/d est la trace du projecteur vectoriel). Le gap Δ s'annule sur l'équateur n ⊥ m : ligne de nœuds de la phase polaire, gap Δ_P|m̂·k̂|, Δ_P = 1/3. La construction utilise la norme euclidienne de l'espace interne, que fournit le feuilletage ; avec la seule métrique lorentzienne, la minimisation n'aurait pas de borne inférieure (« la norme vient de l'horloge »). Réalisation quantique : chaque couche est l'état fondamental d'un système à quatre états (algèbre de Clifford Cl₄), M = y·Γ + Δ Γ₄.

## Hélium 3 (revue `revue_phase_polaire_he3.md`)

- Fomin 2018 : brins infinis parallèles, potentiel ne dépendant que de la projection transverse ; la diffusion conserve k_z (réflexion spéculaire). T_c de la composante polaire (l_z = 0) inchangé ; les composantes l_z = ±1 sont abaissées, T_c0 − T_c1 = (3π²/16)(ħ²/m*) n₂ R k_F.
- Kamppinen et al. 2023 : gap polaire en T³ (exposant 2,9–3,2) ; chaque tranche de p_z se comporte comme un superfluide s bidimensionnel ; la protection tombe avec une diffusion magnétique, le désordre d'orientation des brins (qui ne conserve plus p_z), une couverture insuffisante d'hélium 4. Ce qui peut remplir le nœud : ouverture d'un gap, changement d'exposant de la densité d'états (Nersesyan, exclu), densité finie à énergie nulle, localisation.
- Autti et al. 2020 : un écoulement v_s décale E(p) = ε(p) + p·v_s ; la ligne de nœuds devient des poches de Bogoliubov ; N(0) = N_F v_s/c, c = Δ_P/p_F ; gap réduit de −v_s³/(3c³) à T = 0.
- Dmitriev et al. 2018 : une couche paramagnétique d'hélium 3 solide sur les brins (diffusion magnétique) fait disparaître la phase polaire.
