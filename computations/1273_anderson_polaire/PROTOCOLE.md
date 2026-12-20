# 1273 — PROTOCOLE : le théorème d'Anderson polaire traduit dans la GKR ; quelles perturbations brisent la criticité, et de combien

Écrit le 20 décembre 2026, avant tout calcul. V lit ce fichier et V/CONTEXTE.md ; jamais E/.

## Question

Dans l'hélium 3 en aérogel nématique, des brins parallèles, lisses et non magnétiques conservent p_z : chaque tranche de p_z est un superfluide s protégé (théorème d'Anderson), la composante polaire et sa ligne de nœuds sont intactes, tandis que la diffusion qui mélange les tranches, la diffusion magnétique et un écoulement (décalage Doppler) remplissent le nœud ou abaissent T_c. La GKR identifie la couche Δ = |n·m|/3 à une tranche de p_z. Ce dossier vérifie ce dictionnaire, identifie dans l'action de la GKR l'analogue de l'axe des brins, et chiffre, dans le modèle de couches, l'écart à la raideur critique ε_G produit par chaque classe de perturbation, pour en tirer des bornes avec |ε_G| ≲ 1,3×10⁻⁴ (v28).

## Modèle (fixé ; voir V/CONTEXTE.md)

Couches ξ ∈ [0, 1/3], N(ξ) = 3ξ, point critique ν = 1, θ = 0. Susceptibilité de champ nul : ε_G ≡ 2[1 − K(0)] au premier ordre (convention de la v28 : ν = 1/(1 + ε_G/2)), où K(0) est le noyau de l'équation de gap en y → 0 sous la perturbation. Perturbations à traiter :
- (P0) champ de paires uniforme (le champ des baryons) ;
- (P1) mélange des couches : élargissement lorentzien de demi-largeur Γ de chaque niveau de pseudo-spin, de la forme d'Abrikosov–Gor'kov pour une brisure de paires (préciser la forme retenue du noyau et la justifier) ;
- (P2) brisure du renversement du temps : décalage ±h des énergies des pseudo-spins (analogue d'un champ Zeeman ou d'une diffusion magnétique moyenne), noyau à T = 0 avec états vides/pleins selon E ≶ h ;
- (P3) décalage Doppler : E → E + v·k avec la distribution angulaire de la phase polaire (densité d'états N(0) = N_F v/c chez Autti et al. 2020 ; ici en unités des couches) ;
- (P4) déformation de la densité d'états N = 3ξ(1 + εξ) et N ∝ ξ^p (déjà dans la v28 : ε_G ≃ −ε/3 ; exposant g_b^{1/(p+1)}) : à retrouver comme contrôle.

## Questions

1. **Dictionnaire [D/I]** : montrer à partir de la construction des rotors (annexe A de la v28 : S = (d, z), d tangent aux tranches, z selon la normale) que l'étiquette de couche joue le rôle de p_z et que la direction normale aux tranches (l'horloge) joue le rôle de l'axe des brins m. Dire quelles composantes sont « polaires » et lesquelles « transverses ». Statut à justifier.
2. **Classement [D]** : montrer que (P0) ne déplace pas la criticité (K(0) inchangé), quelle que soit son amplitude, et énoncer la condition générale pour qu'une perturbation la laisse intacte (conservation de l'étiquette de couche, invariance par renversement du temps, ∫N dξ/ξ conservé).
3. **Chiffrage [D ou Ca, puis N]** : pour (P1), (P2), (P3), donner ε_G au premier ordre non nul en Γ, h, v (coefficient exact si possible), la densité d'états induite à énergie nulle, et la conséquence sur la loi profonde (domaine de g_b où elle cède). En déduire les bornes Γ_max, h_max, v_max (en unités de l'énergie des couches) pour |ε_G| ≤ 1,3×10⁻⁴.
4. **Contrôle (P4) [N]** : retrouver ε_G ≃ −ε/3 et l'exposant 1/(p+1).
5. **Lecture [I]** : quels effets physiques de la GKR tombent dans chaque classe (champ des baryons uniforme ; gradients du champ et cohésion ; mouvement des galaxies par rapport au feuilletage ; température des couches) ? Lesquels sont protégés par le théorème traduit, lesquels sont des menaces à chiffrer ailleurs ?

## Critères

- Un coefficient [D] est confirmé numériquement à 10⁻⁵ relatif en au moins trois amplitudes.
- Les bornes sont données à un facteur 1,2 près.
- Si (P1)–(P3) donnent des ε_G de signes différents (sous- ou sur-critique), le dire : cela change la physique (Newton renforcé ou polarisation spontanée).

## Livrables

E : E/. V : V/V_1273.md, scripts V/v1273_*.py, sorties. Statuts [D], [C], [Ca], [N], [P], [I], [O]. Ne rien forcer ; signaler toute erreur du protocole.
