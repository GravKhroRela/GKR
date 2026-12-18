# 1213 — E : analyse (18 déc. 2026)

Source : article v26.2 (L2, équations de champ, annexe Hamilton).

## Q1 — Conservation [D sous conditions]
- Si T est un champ scalaire de l'action et que l'action totale (Étage I + Étage II) est invariante par difféomorphismes, l'identité de Noether donne ∇_μ T^μν_total = 0 dès que tous les champs autres que la métrique satisfont leurs équations ; l'équation de T est alors une conséquence de Bianchi et des autres équations (comme en théorie khronométrique).
- L'Étage II est écrit sur les tranches de T (dérivées D, laplacien Δ_h, lissages 𝒲 sur la tranche, K̄ courbure extrinsèque) : ce sont des objets covariants dès que T se transforme avec les coordonnées. L'Étage II est donc admissible dans une action covariante. Ses multiplicateurs (Λ_ρ̄, Λ, μ_vac) et champs sans dynamique (P_vac, φ_c, Ξ) sont fixés par leurs équations de contrainte : la conservation demande que ces contraintes soient satisfaites sur chaque tranche (« sur couche »).
- Contrainte d'inégalité n_vac ≥ 0 : sur un ensemble actif fixé, la contrainte est une égalité et Noether s'applique ; aux surfaces où l'ensemble actif change, la complémentarité μ_vac n_vac = 0 annule le terme de bord si μ_vac et n_vac sont continus (l'annexe dit le problème d'obstacle convexe, solution continue) [C].
- Marche de chaleur latente : λ(u) est un champ dynamique (L_u) ; l'énergie libérée quand u change passe dans T^(u) et dans le mouvement de la charge (potentiel −σ*²𝒲†[λ]). Conservation tant que u obéit à son équation ; l'hystérésis n'est pas une perte, c'est un état métastable [C].
- Lacune déjà signalée par l'article : « le terme issu de la dépendance de P_c en la métrique spatiale reste à écrire » dans T^(II) [O]. Tant qu'il manque, la conservation n'est démontrée qu'en principe, pas vérifiée terme à terme.

## Q2 — Raccord d'Einstein [D, C]
- Domaine polarisé borné, champ faible : n_vac = 0, Λ ≃ c²𝒲[n_vac] = 0, et l'énergie de l'Étage II hors vide constant vaut ~U_u ≈ 𝒰1(q)/4πG ≈ q²/8πG. Rapport à ρ_c c² dans la zone plate (ρ_c ≈ q/2πG r) : q r/4c² ≈ 1e-7 (q = 1e-10 m/s², r = 100 kpc) : ordre post-newtonien, négligeable. Donc ∇²Φ = 4πG(ρ_b + ρ_c) [D au premier ordre].
- Le vide constant A_pol c_d = B²/4πG est l'ε_Λ des équations : c'est Λ, pas une source locale.
- PPN : pour la famille khronométrique (β = 0), γ = β_PPN = 1, α₁ = −4α, α₂ d'ordre α² sur le fond non polarisé ; dans le domaine polarisé de la Voie lactée, la pénalité modifie α₂ local, que le lissage ℓ_Ψ doit atténuer (cf. v26, à vérifier). G_cos/G = 1 − 2α.

## Q3 — Impulsion de la charge soutenue [C, point délicat]
- La force de soutien sur la charge vient du multiplicateur Λ_ρ̄ (potentiel dans l'équation du condensat, ΔΛ_ρ̄ = −D·S). L'Étage II n'a pas d'impulsion propre ; l'invariance de L_II par difféomorphismes de la tranche donne, sur couche, ∂_j T^(II)_ij = −ρ∂_iΛ_ρ̄ + (forces sur u par D λ, sur l'horloge par g_T, cohésion). La réaction du soutien est donc une contrainte dans le milieu des rotors.
- Force totale sur la charge d'un domaine : F = ∫ρ∇Λ_ρ̄ dV = −∮_paroi T^(II)·dS. Si T^(II) s'annule hors du domaine, la réaction aboutit à la paroi (gradient de u), qui la transmet au champ d'état (T^(u)). Les baryons ne la reçoivent pas.
- En symétrie sphérique, F = 0 par symétrie. Hors symétrie (charge décalée des baryons, satellite), F ≠ 0 est possible : le système fermé est {charge + rotors + paroi}, pas {charge + baryons}. Conséquence à vérifier : un domaine peut exercer une force nette sur sa paroi, et la chute libre de l'ensemble galaxie n'est assurée que si la paroi suit (lien avec la remarque des pépites p. 12 et avec 1100–1101).

## Q4 — Comptage unique [D]
- q = 4πG P_c avec Δφ_c = ρ − ρ̄ : q est exactement le champ newtonien de la charge réelle. La loi g = g_b + q avec 𝒱'(q) = g_b dit comment la charge se répartit, pas qu'un champ s'ajoute à la masse.
- Régime profond : q ≈ √(a0 g_b), g ≈ √(a0 G M_b)/r ⇒ V⁴ = G M_b a0. La masse de charge enclose vaut M_c(r) = q r²/G ∝ r : c'est la « masse fantôme », réelle ici. Dynamique et lentilles voient M_b + M_c(r) ; Tully–Fisher porte sur M_b seule. Pas de double comptage.
- La mise en garde des pépites (V_f⁴ = Ga∗(M_b + M_c)) vise une construction où l'on ajouterait la gravité de la charge par-dessus une loi déjà écrite pour le champ total : ce n'est pas la v26.
- Cosmologie : la charge compte une fois dans Friedmann (Ω_c) ; le vide via ε_Λ ; la pénalité est nulle sur le fond (λ = 0).

## Q5 — Points de fuite
Parois (réaction du soutien, Q3) ; terme métrique manquant de T^(II) ; hystérésis (métastabilité, pas perte) ; évaporation (énergie emportée par les quanta, conservée) ; saturation q → a0 (bascule forcée) ; chute de l'ensemble galaxie si la paroi ne suit pas (Q3).
