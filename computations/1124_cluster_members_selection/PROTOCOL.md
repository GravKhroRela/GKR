# Dossier 1124 — Sélection v26 dans les amas et état des galaxies membres (analytique d'abord)

Écrit le 11 déc. 2026, avant tout calcul. E = calcul de Claude (E/). V = vérificateur indépendant (V/), qui ne lit jamais E/.

## Contexte
L'article v26.2 affirme, avec le statut [I] : « Une galaxie qui entre dans un amas massif y redevient newtonienne avec sa propre charge. » Ce statut est hérité de versions antérieures, avant :
- le soutien propre à chaque domaine (« le soutien et la cohésion d'un domaine ne lisent que sa propre charge, pondérée par λ_k », P) ;
- la chaleur latente lue sur la densité totale ρ_W (P1, 1106) ;
- le principe d'équivalence de la charge (m_i = m_g, consigne de l'auteur).
1106 a traité un satellite dans un hôte POLARISÉ (il devient poussière). Le cas d'un membre dans un hôte FIGÉ (λ_h = 0 : groupes > ~2,5e13 M☉, amas) n'a jamais été traité en v26. Tous les tests d'amas à refaire (inventaire `claude/amas_inventaire_v26.md`) en dépendent.

## Ingrédients de la v26.2 (fixés)
- Sélection : E(λ) = λ[𝒰1(q) + q²/2 − ρ_Wσ*² + pen] − λ²q²/2, polarisable si Δ = 𝒰1(q) − ρ_Wσ*² + pen < 0 (densités d'énergie après division par 4πG pour 𝒰1).
- 𝒰1(p) = p²[4(2+s)/(3(1+s)²) − 1/2], s = √(1−p/a0), p ≤ a0 ; 𝒰1(a0) = 13a0²/6 ; infini au-delà.
- a0 = 1,132e-10 m/s² = 3493 (km/s)²/kpc ; σ* = 248 km/s ; G = 4,30091e-6 kpc (km/s)²/M☉.
- pen : seuils de naissance / coexistence / retour à 25,1 / 12,6 / 6,3 fois la densité moyenne de la charge aujourd'hui (ρ̄_c = Ω_c ρ_crit, Ω_c = 0,26, h = 0,7).
- Champ d'état par domaine : ℒ_u = −(K_u/2)Σ(∂u_k)², u_k = 0 au bord du domaine (rayon de Jacobi pour un membre), λ = sin²(πu/2), K_u = 6,1e12 M☉(km/s)²/kpc (V_∞ = (2GK_u/πσ*²)^½ ≈ 16,5 km/s).
- Une seule polarisation par milieu : Λ = Σλ_k ≤ 1, chaleur latente −σ*²ρ_WΛ avec ρ_W totale.
- Domaine polarisable borné : n_vac ≡ 0, seules les masses réelles gravitent ; en phase non polarisable P_vac = 0.
- Charge : m_i = m_g ; en phase polarisable, force de soutien 𝒰1'(q_k) opposée au champ propre q_k du domaine ; contact entre quanta g ∝ λ³ (croisé ∝ λ_sλ_h).

## Questions
- **Q1 (cohérence).** Dans un halo hérité NFW (Dutton & Macciò 2014), rayons où Δ < 0 pour M500 = 5e12, 1,2e13, 2,5e13 M☉, et rayon où le champ de la charge atteint a0 pour M = 1e14, 1e15 M☉. Comparaison aux chiffres de l'article (1,9 R500 ; 0,24 R500 ; nulle part ; 65 et 455 kpc).
- **Q2 (sélection d'un membre).** Dans un hôte figé (λ_h = 0), quel champ q entre dans le coût du domaine membre (le sien, ou le total) ? Quel gain (ρ_W total) ? Seuil de vitesse V_min(M_amas, R_orbite, r_c) au-dessus duquel un membre à charge isotherme de cœur r_c, tronqué à son rayon de Jacobi, est polarisable (instabilité de u = 0, problème aux valeurs propres radial). Grille : M200 = 1e14 et 1e15 M☉ ; R = 0,2, 0,5, 1 R200 ; r_c = 1 et 3 kpc.
- **Q3 (effet du champ extérieur).** Pour un membre polarisé, la loi de sa charge dépend-elle du champ uniforme de l'amas (baryons + charge figée) ? Démonstration, et taille du résidu de marée à R_e.
- **Q4 (galaxie centrale).** Pour la galaxie centrale d'un amas ou groupe figé, quelle source entre dans la loi de sa charge ? Rayon où la charge de l'amas commence à dominer, et sens de variation avec la masse du groupe.
- **Q5 (exposition observationnelle, ordre de grandeur).** Conséquences testables pour les UDG de Coma, les naines des amas, les galaxies centrales ; ce que disent qualitativement les données publiées (Freundlich et al. 2022 pour Coma).

## Critères fixés avant calcul
- C1 : l'action v26.2 détermine-t-elle l'état d'un membre sans règle ajoutée ? (OUI / NON)
- C2 : la loi d'un membre polarisé est-elle indépendante du champ extérieur uniforme ? (OUI / NON ; résidu chiffré)
- C3 : Q1 reproduit les chiffres de l'article à ±20 % en rayon (sinon : écart signalé et article à corriger).
- C4 : sens de variation du rayon de Q4 avec la masse : décroissant attendu par les données (galaxies centrales de groupes) ; noter s'il est contraire.
- C5 : la prédiction pour les UDG de Coma est-elle compatible qualitativement avec le constat publié (loi isolée préférée, champ extérieur défavorisé) ?
- Verdict : OUI si C1, C2, C4, C5 favorables ; PARTIEL si l'un échoue ou reste conditionnel ; NON si C2 ou C5 échoue franchement.
- Sortie attendue : la phrase [I] de l'article est confirmée ou remplacée.
