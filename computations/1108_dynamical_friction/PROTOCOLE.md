# 1108 — Frottement dynamique dans un halo polarisé : qui fusionne, qui survit ?

Écrit avant tout calcul, le 10 décembre 2026 (« va y » de l'auteur).

## Contexte
Depuis 1106–1107, tout satellite plus petit que son hôte devient une poussière à autogravité ordinaire en entrant dans le domaine polarisé de l'hôte. Il fusionnera, ou non, selon le freinage par le sillage qu'il creuse dans la charge de l'hôte. Or cette charge est polarisée : tenue au repos par son soutien, propre au domaine, elle répond comme un milieu à force de rappel (oscillateurs locaux, article v26), et non comme les orbites d'un halo de ΛCDM.

## Questions
- **Q1 (D). Réponse linéaire.** Charge de l'hôte, froide et au repos, soumise au champ d'un satellite : déplacement ξ, perturbation δρ = −∇·(ρξ). On écrit l'équation de mouvement avec le soutien linéarisé (coefficients ν∥ = 𝒱''(p_h), ν⊥ = 𝒱'(p_h)/p_h, comme en 1100), la gravité propre de la perturbation et la cohésion κ. On en tire la relation de dispersion ω²(k) et la fréquence propre ω0 à grande longueur d'onde.
- **Q2 (D/Ca). Force de freinage.** Pour un milieu d'oscillateurs (formule de type Bohr, dépôt d'énergie seulement pour les rencontres impulsives, b ≲ V/ω0) :
  - F = 4πG²M²ρ/V² × ln Λ_GKR, avec Λ_GKR = min(r, V/ω0)/b_min ;
  - comparer à Chandrasekhar dans un halo de ΛCDM (dispersion isotrope, facteur erf(X) − 2X e^{−X²}/√π) ;
  - valeurs à 20, 50, 100 et 200 kpc dans la Voie lactée (V_c = 200 km/s, M_b = 6e10 M⊙, charge = densité fantôme isotherme).
- **Q3 (Ca). Temps de fusion** sur orbite quasi circulaire, t = 1,17 r² V_c/(G M ln Λ), dans les deux cas :
  - pour M_sat/M_hôte = 1/3, 1/10, 1/30, 1/100, 1/1000 ;
  - pour le Grand Nuage (1,4e11), le Petit Nuage (~5e9–2e10), Sagittaire et Fornax ;
  - comparaison au temps de Hubble et à la formule ΛCDM de Boylan-Kolchin et al. 2008.
- **Q4. Observations.**
  - Barres rapides : rapport de freinage au niveau des résonances (2–8 kpc).
  - Histoire des Nuages de Magellan : le freinage de ΛCDM pose problème selon Oehm & Kroupa 2024.
  - Taux de fusion des galaxies.
  Le freinage de la GKR est-il plus proche de celui de ΛCDM ou de MOND (pas de halo, freinage par les seuls baryons) ?

## Critères
- OUI (prédiction nette) : le rapport F_GKR/F_ΛCDM est calculé avec une incertitude de moins d'un facteur 2 à 50 kpc, et on sait dire de quel côté (ΛCDM ou MOND) tombe la GKR pour les Nuages et les barres.
- PARTIEL : un ordre de grandeur seulement.
- NON : le calcul dépend d'un paramètre non fixé par l'action.
