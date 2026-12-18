# 1213 — PROTOCOLE : étape 2, fermer les équations — conservation, raccord d'Einstein, comptage unique de la masse

Écrit le 18 décembre 2026, avant tout calcul. Demande de l'auteur : « on passe vite à l'étape 2 ». Cadre : action v26.2 (/home/claude/gkr/article_v26_2/gkr_v26_2.tex : L_I, L_II éq. L2, équations de champ, annexe Hamilton, T^(II)), charge soutenue, postulat U''_pol(0) = 4πG (= tangence, 1211), α ∈ [3 ; 5]e-6 (G_cos ≠ G accepté, 1212). Le point « comment la charge rejoint son équilibre de soutien » fera l'objet du dossier suivant (1214).

## Questions
- **Q1 (D) — conservation.** À quelles conditions ∇_μ T^μν_total = 0 sur couche ? Examiner : (a) l'invariance par difféomorphismes de l'action quand T est un champ scalaire (l'équation de T découle-t-elle alors de Bianchi ?) ; (b) l'Étage II, sans dérivée temporelle, avec ses multiplicateurs (Λ_ρ̄, Λ, μ_vac) : variationnel ? ses équations de contrainte suffisent-elles ? (c) les lissages 𝒲_ℓΨ sur les tranches (non locaux en espace mais covariants sur la tranche) ; (d) la contrainte d'inégalité n_vac ≥ 0 (conditions de Kuhn–Tucker, complémentarité μ_vac n_vac = 0) et les surfaces où l'ensemble actif change ; (e) la marche de chaleur latente à la paroi (λ(u) dynamique) et l'hystérésis. Lister ce qui est démontré et ce qui reste à vérifier.
- **Q2 (D) — raccord d'Einstein.** Champ faible et lent dans un domaine polarisé borné : retrouver ∇²Φ = 4πG(ρ_b + ρ_c), Φ_s = Φ (pas de glissement), lentilles par le potentiel total ; paramètres post-newtoniens (γ, β, α₁ = −4α, α₂) ; G_cos/G = 1 − 2α ; vérifier que le terme d'Étage II (énergie de polarisation, ~q²/8πG) ne source Φ qu'à un ordre négligeable (chiffrer).
- **Q3 (D) — impulsion de la charge soutenue.** Dans une galaxie statique polarisée, la charge est au repos : −ρ_c∇Φ + f_s = 0. Où va la réaction du soutien ? Montrer (ou réfuter) que f_s = −∂_j T^(II)_ij (contrainte de la polarisation) et que l'impulsion totale est conservée ; dire si cette contrainte est transmise à la paroi, aux baryons, ou à rien (et si « rien » viole la conservation).
- **Q4 (D) — comptage unique.** La masse qui gravite est-elle M_b + M_c (+ énergie de champ négligeable) ? La charge est-elle exactement la masse « fantôme » (q = 4πG P_c, Δφ_c = ρ − ρ̄) ? Montrer que Tully–Fisher s'écrit V⁴ = G M_b a0 et non G(M_b + M_c)a0 (cf. pépites p. 15 : « l'ajout direct donnerait V_f⁴ = Ga∗(M_b + M_c) »). Cosmologie : la charge compte une fois dans Friedmann (Ω_c), le vide via ε_Λ = B²/4πG.
- **Q5 (C) — points de fuite.** Où la conservation ou le comptage peuvent-ils échouer : parois, hystérésis, évaporation, saturation q → a0, chute du corps entier (pépites p. 12 : écart initial ≥ 10 % entre les accélérations des centres de charge et des baryons à l'échelle du réseau) ?

## Critères (fixés maintenant)
- C1 : conservation démontrée sous des conditions explicites (OUI / PARTIEL / NON).
- C2 : limite newtonienne et PPN cohérentes avec les bornes (OUI/NON).
- C3 : bilan d'impulsion de la charge soutenue fermé (OUI/NON).
- C4 : masse comptée une seule fois (OUI/NON).
Limites : analytique ; ordres de grandeur seulement pour les termes négligés.

## V
Agent indépendant, code ou calcul symbolique propre, ne lit jamais E/.
