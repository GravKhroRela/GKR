# 1214 — E : analyse (18 déc. 2026)

## Q1 — Options
- **A (contrainte pondérée par λ)** : Λ_ρ̄[λ(|Ψ|² − ρ̄) − Δ_hφ_c] donne au condensat le potentiel λΛ_ρ̄ : hors des domaines (λ = 0), aucun soutien ✓ (corrige la fuite relevée par V en 1213). Mais dans le domaine de l'hôte, λ = 1 aussi à l'endroit du satellite : la charge du satellite est soutenue ✗. A ne règle que C3. Action bien définie, Noether ✓.
- **B (deux composantes)** : Ψ = (Ψ_s, Ψ_n), même masse. Le soutien et la contrainte ne portent que sur ρ_s = |Ψ_s|². Action bien définie, nombre de champs fixe, symétrie U(1)×U(1) brisée seulement par le terme de conversion ; Noether ✓ ; principe d'équivalence ✓ (mêmes masses inerte et grave). La question décisive est énergétique (Q2).
- **C (partie verrouillée sur l'horloge)** : avec α ≠ 0, l'horloge est raide et définit un référentiel privilégié cosmique. La Voie lactée s'y déplace à ~370 km/s : sa propre charge ne serait pas « en phase » non plus. Soutenir la seule charge au repos par rapport à l'horloge revient à lire une vitesse absolue : contraire au principe d'équivalence de la charge ✗.
- **D** : un champ par domaine, nombre variable : pas une action ✗.
- **E** : un seul soutien commun : échec observationnel (1100) ✗.

## Q2 — Option B : où s'attache la chaleur latente ? [D, qualitatif]
Deux lectures possibles du gain σ*² :
1. **Attaché aux rotors (à l'espace)** : gain λρ_W σ*² sur toute la charge présente, soutenue ou non. Alors, à rotors actifs, retirer l'étiquette « soutenue » à la charge de l'hôte garde le gain et supprime le coût 𝒰1/4πG : toute la charge deviendrait une poussière sous des rotors actifs ✗. Lecture exclue.
2. **Attaché à la charge soutenue** : gain σ*² par unité de masse soutenue. Alors convertir la charge d'un satellite rapporte σ*² ≈ 6,2e4 (km/s)² par unité de masse, et coûte : (i) la perte de l'attraction de la charge soutenue de l'hôte (le soutien annule le champ de la charge soutenue sur la charge soutenue) ; (ii) la perte de l'autogravité de la charge du satellite (pour un sphéroïde dominé par sa charge, ~3σ_sat² ≈ 300 (km/s)² pour Draco) ; (iii) le terme 𝒱 de la loi de l'hôte. Le signe du bilan n'est pas évident : le terme (i) dépend du potentiel de la charge soutenue de l'hôte entre le satellite et la paroi (ordre V_h² ln(R_paroi/r) ~ 1e5 (km/s)²), comparable à σ*². **À chiffrer (V).** Si le bilan est défavorable, la règle « une seule polarisation par milieu » devient un résultat énergétique ; s'il est favorable, B échoue comme E.
Remarque : la lecture 2 change la sélection de phase de la v26 (le gain ne lit plus la densité totale mais la densité soutenue) ; il faudra revérifier la stabilité du fond et la bascule à 1–2,5e13 (1212) dans cette lecture.

## Q3 — Galaxie isolée
Si toute la charge d'une galaxie isolée est soutenue (Ψ_n = 0), B redonne exactement la v26 : loi, SPARC, comptage unique inchangés [D].

## Q4 — Tenseur
Point de départ (V_1213) : T^(II)_ij = −τ_ij + δ_ij Λ_ρ̄(ρ − ρ̄), τ_ij = U'(p)P_iP_j/p − δ_ij(pU' − U). Généralisation et contrôle numérique hors symétrie : laissés à V (E n'a pas refait le calcul).
