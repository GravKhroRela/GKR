# Protocole 932 — Barres : couple exercé par le condensat jusqu'à la corotation (fixé avant calcul, 3 déc. 2026)

Suite du dossier 898 (K1 : le condensat asservi exerce un couple nul par symétrie ; K2 en partie échoué : marge faible au-delà de 2 R_b).

## Question
Quelle fraction du couple qu'un halo ΛCDM exercerait sur la barre est portée par le condensat libre de GKR, et que devient ℛ = R_CR/R_b sur 5 Gyr ?

## Méthode (E)
1. **Couple de référence ΛCDM** — simulation restreinte classique (barre rigide tournante dans un halo de particules tests, potentiel sphérique fixe, comme Weinberg & Katz 2007 dans leur version restreinte) :
   - galaxie de type Voie lactée : baryons M_b = 6×10¹⁰ M☉ (Hernquist, a = 3 kpc), halo NFW M200 = 1,2×10¹² M☉, c = 10 ;
   - barre de Dehnen (2000), R_b = 3,5 kpc, ℛ initial = 1,2, amplitude α_b = 0,01, croissance sur 1 Gyr ;
   - halo de 2×10⁵ particules tirées de la fonction de distribution isotrope d'Eddington dans le potentiel total ;
   - couple = −Σ m ∂Φ_bar/∂φ, mesuré entre 1 et 3 Gyr, ventilé selon le rayon de la particule (dT/dr).
2. **Fraction libre** — ρ_dispo/ρ_ph(r) recalculé comme en 898 (NFW contracté de Blumenthal, fraction 0,84 ; loi « simple »). Le condensat est asservi là où le rapport local, modulé par la barre (m = 2, ±20 %), reste ≥ 1 ; il est libre ailleurs. Poids w(r) = fraction azimutale où il est libre.
3. **Couple GKR** = ∫ w(r) dT/dr dr. Ralentissement : dΩ_p/dt = T/I_b, avec I_b le moment d'inertie de la barre (Ferrers, masse 1×10¹⁰ M☉). Évolution de ℛ sur 5 Gyr pour ΛCDM et pour GKR.

## Contrôle (V, ne lit pas E)
Formule de Tremaine–Weinberg (1984, LBK) pour le couple linéaire à la corotation et à la RIL, calculée sur la même galaxie avec un code écrit de zéro ; comparaison de l'ordre de grandeur du couple ΛCDM (accord requis à un facteur 2, comme dans la littérature) et du rapport T_GKR/T_ΛCDM (accord à 30 %).

## Critères (fixés)
- **B1** (validation) : le couple ΛCDM donne un ralentissement compatible avec les simulations (ℛ passe au-dessus de 1,4 en moins de 5 Gyr) ; sinon la méthode est jugée non fiable.
- **B2** (verdict GKR) : T_GKR/T_ΛCDM < 0,2 et ℛ_GKR(5 Gyr) < 1,4 → barres rapides prédites. Sinon, tension déclarée et chiffrée.
- **B3** : V reproduit E selon les tolérances ci-dessus.

## Limites déclarées d'avance
Simulation restreinte (pas d'autogravité de la réponse du halo, qui renforce le couple d'un facteur ~2 ; Weinberg & Katz 2007) ; barre rigide ; aucune dynamique de l'Étage II hors de l'argument de symétrie.
