# 1237 — PROTOCOLE : le tri des naines exige-t-il une raideur K_u ? (branche « ℓ plus petite » du dilemme de la paroi)

Écrit le 19 décembre 2026, avant tout calcul. Mandat de l'auteur : « fais tout et trouve une solution » (paroi). Références : v27 (`V/gkr_v27_ref.tex`, « Satellites et petites naines », tableau des constantes, annexe « Sélection des phases ») ; rapports 1230, 1232, 1234 (`V/ref_V_*.md`). Vocabulaire : « charge temporelle » / « la charge » ; jamais « matière noire/sombre », « énergie sombre », « écrantage ». Interdit : « poser la paroi ».

## Contexte
Dilemme (1234) : ℓ = √(K_u/Π₀) ≈ 350 kpc n'a aucune liberté (K_u fixé par le tri des naines via V_∞ = (2GK_u/πσ*²)^{1/2} ≈ 16,5 km/s ; Π₀ fixé par α) ; avec des énergies ~Π₀, aucun domaine plus petit que ~ℓ ne tient ; la voie « activité conservée » tient au-delà de ~1,25 ℓ. Si le tri des naines pouvait se faire sans K_u (ou avec un K_u bien plus petit), ℓ diminuerait et la paroi deviendrait tenable (voie C de 1234, à source d'activité près).

## Questions
1. **Les données [C].** Reconstituer, depuis Read et al. 2019 (MNRAS 484, 1401 ; arXiv:1808.06634 ; vérifier en ligne) et les sources de l'article, la classification : sphéroïdes non polarisables (Draco, UMi, Sextans, Carina, Leo I, Leo II, Sculptor), Fornax (polarisable), irrégulières (6/8 polarisables ; Aquarius et CVnIdwA non ; WLM polarisée), 97 % de SPARC polarisables. Pour chaque objet : vitesse, rayon, densité centrale et moyenne de la charge, champ q, densité relative au seuil de naissance.
2. **Quels critères séparent les classes ?** Tester un seuil en vitesse (Hardy, K_u), en taille, en densité (ρ/ρ_nais, déjà présente dans la sélection), en champ q, en masse, en environnement (satellite vs isolé, troncature de Jacobi). Lequel sépare le mieux, et avec quelle marge ? Les sphéroïdes étant des satellites dans le domaine de l'hôte, la v27 dit déjà que leur charge est une poussière (« une seule polarisation par milieu », u_s = 0 tant que V_s < 360 km/s) : le tri des satellites ne dépend-il alors pas du tout de K_u ? Ne reste-t-il que les irrégulières isolées (Aquarius, CVnIdwA) pour fixer K_u ?
3. **K_u minimal compatible.** Si le tri ne demande pas V_∞ = 16,5 km/s, quelle borne inférieure sur K_u reste (cœurs ? relation κ ? lentilles ? autre) ? Quel ℓ en résulte ?
4. **Conséquence pour la paroi.** Avec ce K_u minimal et Π₀ inchangé : déficit de paroi (bilan de 1216/1230, famille de parois) et taille minimale tenue par la voie C (activité conservée, μ ≤ 0,96 Π₀, R_eq ≈ 1,25 ℓ). La paroi devient-elle tenable vers 300–550 kpc ? Que demande encore la voie C (source d'activité) ?
5. **Ce qui casse** si K_u baisse : tri des irrégulières, transitions (épaisseur ≈ 4,4(V_∞/V)r), lentilles sous 300 kpc, pépites (σ*⁴/4πGK_u ≈ 11), relation à κ.

Critères : verdict par question ; statuts ; chiffres vérifiés ; références vérifiées en ligne. Ne rien forcer.
V : agent indépendant, code dans V/, ne lit jamais E/.
