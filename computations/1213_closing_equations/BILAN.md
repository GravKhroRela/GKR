# 1213 — BILAN : fermer les équations — conservation PARTIEL, Einstein OUI, impulsion OUI, comptage unique OUI ; un point structurel : un seul Λ_ρ̄

18 décembre 2026. E : E/ANALYTIQUE.md. V : V/V_1213.md et trois scripts (dérivations à la main, contrôles numériques ; n'a pas lu E). E et V concordent sur Q2 et Q4 ; V tranche Q3 (E ne l'avait que posé) et ajoute le point structurel de Q5.

## Image
Le soutien est comme la pression d'une étoile : il pousse la charge vers l'extérieur, et la réaction reste dans le milieu qui pousse. Elle ne va pas aux baryons, qui ne lisent que la métrique. Si les rotors varient (λ non uniforme), le surplus va à la paroi.

## Résultats
- **Q1 — conservation : PARTIEL.** [D] si l'action est covariante (Étage II, lissages 𝒲 et multiplicateurs construits à partir de g, T et des champs) : second théorème de Noether, l'équation de T découle de Bianchi (Q_T > 0). La contrainte n_vac ≥ 0 est compatible (problème d'obstacle strictement convexe, solution unique ; théorème de Danskin : pas de saut d'énergie quand l'ensemble actif change). La marche λ(u) conserve l'énergie (chaleur latente → énergie cinétique de la charge) ; l'hystérésis n'est que de la métastabilité. [O] : T^(II) complet, termes de T_μν des lissages, modes zéro des équations elliptiques (constante et gradient uniforme de Λ_ρ̄ : fixer ρ̄ = moyenne de tranche), terme K̄ (dérivée temporelle), rang des contraintes. La conservation peut échouer partout où une règle est appliquée à la main au lieu d'être résolue (seuils, « une seule λ_k », soutien propre à chaque domaine).
- **Q2 — Einstein : OUI.** Domaine borné : n_vac ≡ 0 (argument de flux vérifié), ∇²Φ = 4πG_N(ρ_b + ρ_c), Φ_s = Φ. Corrections ≲ 1e-6 (polarisation/énergie au repos V²/2c² ≈ 2e-7 ; défaut de masse de chaleur latente σ*²/c² = 6,8e-7 ; glissement ~1e-7). PPN : γ = β = 1, α₂ = 0, α₁ = −4α [C, littérature]. Écrire G_N = G/(1 − α̂/2) : il diffère de 1,5e-6 entre l'intérieur et l'extérieur d'un domaine.
- **Q3 — impulsion de la charge soutenue : bilan fermé [D].** Avec le tenseur complet, ρ_c f_s = −∂_j(T^(II) + T^(Ψ)_stat)_ij (vérifié à 5e-7) ; avec la gravité, ∇Λ_ρ̄ = ∇Φ exactement. La partie newtonienne du soutien annule exactement la contrainte gravitationnelle du champ propre ; la partie 𝒱 équilibre l'attraction des baryons sans leur être transmise. À λ uniforme, aucune force nette du soutien sur la charge (1e-13) ; si λ varie, la force nette passe au champ u, donc à la paroi (somme nulle à 1e-12). Contrainte normale à la paroi : 𝒱(q_b)/4πG (recoupe l'article ; que la paroi la tienne reste ouvert).
  - **Erreur de l'article** : le T^(II) écrit en annexe a la partie anisotrope de signe opposé (rapport −1,000). Le terme laissé [O] (variation métrique du terme en Λ_ρ̄ et Δ_hφ_c) est indispensable, pas une petite correction.
- **Q4 — comptage unique : OUI [D].** La charge est exactement la masse fantôme, comme masse réelle (structure de type AQUAL) ; P_vac ne porte que la partie transverse, sans masse. Contrôles numériques : V⁴/(G M_b a0) → 1 ; approche du plateau 5/8 ; M_c(<r) = V_f² r/G − 3M_b/8. L'« ajout direct » V⁴ = Ga0(M_b + M_c) compterait la charge deux fois (remarque des pépites confirmée). Cosmologie : la charge compte une fois dans Friedmann ; ε_Λ = B²/4πG donne a0 = cH_Λ/√24 si l'on fixe le mode zéro de Λ_ρ̄.
  - Postulat : la criticité exacte porte sur 4πG_N du domaine ; avec le G nu, ε ≈ −3 à −5e-6, sans effet pratique (bien sous 1,35e-4, 1211), mais à écrire ainsi.
- **Q5 — points de fuite.**
  1. **Structurel (le plus sérieux) : un seul Λ_ρ̄ pour un seul champ Ψ.** Le potentiel de soutien agit sur toute la charge en un point. Hors du domaine, Λ_ρ̄ n'est pas constant pour une configuration non sphérique : la charge non polarisée y sentirait le soutien ; dans le domaine de l'hôte, la charge d'un satellite serait soutenue au lieu d'être une poussière. Le « soutien propre à chaque domaine » de la v26 demande une décomposition de Ψ que l'action ne définit pas : Noether n'est pas garanti pour l'échange hôte–satellite.
  2. Parois : pas de paroi libre statique stable (rejoint 1114).
  3. Hystérésis et sélection traitées comme des règles : pas de garantie de conservation.
  4. Évaporation : conservative (les quanta échappés restent dans Ψ et dans Ω_c).
  5. Saturation q → a0 : contrainte inactive à g_b fini.
  6. Chute du corps entier : dans l'action continue, charge, baryons et paroi tombent ensemble ; l'écart ≥ 10 % des pépites (p. 12) vient d'un réseau à support fixe qui brise l'invariance par translation. S'il est physique, il faut une inertie aux rotors.

## Critères
C1 PARTIEL ; C2 OUI ; C3 OUI (formel ; réserves : tenue de la paroi, signe du T^(II) de l'article) ; C4 OUI.

## Corrections à porter dans la v27
1. T^(II) : corriger le signe de la partie anisotrope et écrire le terme métrique manquant (variation de Λ_ρ̄[|Ψ|² − ρ̄ − Δ_hφ_c]).
2. G_N = G/(1 − α̂/2) dans l'équation de Poisson et dans le postulat (U''_pol(0) = 4πG_N).
3. G_cos/G_N = 1 − 2α (et non G_cos/G).
4. Fixer les modes zéro (ρ̄ = moyenne de tranche, Λ_ρ̄ univoque).
5. Le point structurel du soutien par domaine (un seul Λ_ρ̄) : à résoudre avant de fermer l'action.

## Suites
- 1214 : soutien par domaine dans une action (comment écrire un Λ_ρ̄ par domaine, ou montrer qu'un seul suffit) — c'est le point qui bloque Noether pour hôte et satellite.
- 1215 : comment la charge rejoint son équilibre de soutien, et tenue des parois.
