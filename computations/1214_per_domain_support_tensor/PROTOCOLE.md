# 1214 — PROTOCOLE : le soutien par domaine dans l'action, et le tenseur complet de l'Étage II

Écrit le 18 décembre 2026, avant tout calcul. Demande de l'auteur (« va y »). Point de départ : 1213 (V) — l'équation L2 n'a qu'un seul multiplicateur Λ_ρ̄ pour un seul champ Ψ ; le potentiel de soutien agit sur toute la charge en un point. Or la v26 exige un soutien propre à chaque domaine (« une seule polarisation par milieu », 1106 : un satellite entré dans le domaine de son hôte est non polarisable, sa charge est une poussière qui tombe avec ses étoiles ; avec un soutien commun, charge et étoiles d'un sphéroïde se séparent en 40–150 Myr, 1100). La v26 écrit X = P_vac + Σ_k λ_k P_c,k sans définir la décomposition |Ψ|² = Σ_k ρ_k.
Cadre : action v26.2 (/home/claude/gkr/article_v26_2/gkr_v26_2.tex), charge soutenue, U''_pol(0) = 4πG_N, α ∈ [3 ; 5]e-6.

## Questions
- **Q1 (D) — options.** Pour chaque option, écrire l'action, dire si elle est bien définie (variationnelle, covariante, nombre de champs fixe) et si Noether s'applique :
  - **A** : un seul Ψ, contrainte pondérée par λ (par ex. Λ_ρ̄[λ(|Ψ|² − ρ̄) − Δ_hφ_c]) : la charge hors des domaines n'est plus soutenue ; et les satellites ?
  - **B** : condensat à deux composantes, Ψ = (Ψ_s, Ψ_n) — une étiquette interne « soutenue / non soutenue » portée par chaque quantum (de même masse, donc principe d'équivalence intact), le soutien n'agissant que sur Ψ_s ; conversion entre composantes réglée par l'énergie (couplage de conversion ou collisions). Les rotors du vide (λ(u)) restent un champ de l'espace ; l'étiquette dit seulement si une charge est soutenue.
  - **C** : soutien limité à la partie cohérente, verrouillée sur l'horloge (L_TΨ) : la charge d'un satellite en mouvement n'est pas en phase. Examiner l'invariance (vitesse relative à l'horloge = vitesse absolue dans le référentiel privilégié) et le principe d'équivalence.
  - **D** : un champ Ψ_k par domaine : rejeté d'avance si le nombre de domaines varie (à confirmer en une ligne).
  - **E** : un seul Λ_ρ̄ sans décomposition : rappel de l'échec observationnel (1100).
- **Q2 (D, C) — satellites.** Pour les options retenues (A, B, C) : la charge d'un satellite entré dans le domaine de l'hôte reste-t-elle non soutenue, et pourquoi (énergie de conversion, phase, règle) ? En particulier pour B : convertir la charge du satellite en charge soutenue, à rotors déjà actifs (la chaleur latente est libérée une fois par le milieu), coûte-t-il ou rapporte-t-il de l'énergie ? Calcul à charge et champ de l'hôte donnés (ordres de grandeur pour un sphéroïde typique dans la Voie lactée).
- **Q3 (D) — invariants.** Les options retenues gardent-elles : la loi et SPARC pour une galaxie isolée (identique à la v26) ; le comptage unique (1213 Q4) ; le principe d'équivalence ; la conservation (Noether) dans l'échange hôte–satellite ?
- **Q4 (D, N) — tenseur complet.** Écrire T^(II)_ij complet dans le cas général (P_vac ≠ 0, cohésion κ, λ(u) variable, multiplicateurs), en partant du résultat de V_1213 : T^(II)_ij = −τ_ij + δ_ij Λ_ρ̄(ρ − ρ̄), τ_ij = U'(p)P_iP_j/p − δ_ij(pU' − U) (λ = 1, κ = 0, P_vac = 0). Vérifier numériquement ∂_j(T^(II) + T^(Ψ)_stat)_ij = −ρ∂_iΦ sur une configuration statique non sphérique (par ex. disque ou deux masses, problème 2D ou axisymétrique léger). Fixer les modes zéro (ρ̄ = moyenne de tranche, Λ_ρ̄ univoque).

## Critères (fixés maintenant)
- C1 : au moins une option est une action bien définie où Noether s'applique (OUI/NON).
- C2 : cette option rend la charge d'un satellite non soutenue dans le domaine de l'hôte, par un mécanisme et non par une règle (OUI/NON).
- C3 : la charge hors des domaines n'est pas soutenue (OUI/NON).
- C4 : loi, SPARC, comptage unique et principe d'équivalence inchangés pour une galaxie isolée (OUI/NON).
- C5 : tenseur complet écrit et conservation vérifiée numériquement hors symétrie sphérique (OUI/NON).
Limites : analytique d'abord, ordres de grandeur pour Q2, calcul numérique léger pour Q4.

## V
Agent indépendant, code propre, ne lit jamais E/.
