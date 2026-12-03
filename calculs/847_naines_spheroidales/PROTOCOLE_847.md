# PROTOCOLE 847 — Naines sphéroïdales sous la règle R841 (écrit avant tout calcul, 2 déc. 2026)

Étude : aucune modification de l'action. Règle testée (R841 + budget 845) : le condensat est souple s'il est multi-flux dans un halo ET dégénéré (m = 3,4 eV), et figé (GR + poussière) sinon. Dossier 841 D : les 8 naines classiques sont dégénérées, donc souples, et la loi isolée sous-prédit σ (facteur 2,4–2,5 pour Draco et UMi). Ce dossier établit si l'échec est robuste et ce qu'il impose.

## Données
`untrusted/donnees_astro/dsph_847.csv` :
- LVDB (Pace) : D, d_GC, log M* (M/L_V = 2), r_h circularisé, σ, mouvements propres, v_los ;
- Pace, Erkal & Li 2022, potentiel MW+LMC : péricentres et apocentres.

Gaz : limites supérieures HI de 10² à 10³·⁶ M☉, négligées.

## Modèle de phase souple
- Loi GKR de 838 (`glaw`, A0 = 1,132e-10, B = 6 A0).
- Sphère de Plummer d'échelle a = r_h (rayon projeté).
- σ_1D prédite par le viriel exact, valable pour toute anisotropie : 3 M σ² = ∫ ρ r g(r) dV.
- La forme isolée est **le cas le plus favorable** : l'effet du champ extérieur ne peut que réduire σ.
- M_b = M* × (M/L_V)/2 avec M/L_V ∈ [1 ; 3].

## Parties et critères (fixés avant calcul)
- **A. Succès souple par naine** si σ_obs ≤ σ_iso(M/L = 3) + 2 err. Sinon : échec souple.
- **B.** Facteur de masse requis f = M_b,req / M_b(M/L = 2), en loi isolée.
- **C. Hypothèse « marées, hors équilibre » (H-T).**
  - Rayon de marée au péricentre en phase souple : r_t = r_p [M_eff/(2 M_hôte(r_p))]^{1/3}, avec M_eff = M_b ν(g_int(r_h)) (masse effective isolée, majorante) et M_hôte(r) = v_c² r / G, v_c = 200 km/s.
  - Temps depuis le dernier péricentre : orbite intégrée en arrière dans un potentiel logarithmique v_c = 200 km/s, à partir de la position et de la vitesse actuelles (Soleil : R0 = 8,122 kpc, z0 = 20,8 pc, (U, V+V_c, W) = (12,9 ; 245,6 ; 7,78) km/s).
  - **H-T viable pour une naine si r_t/r_h ≤ 2 ET t_depuis_péri ≤ 5 t_cr**, avec t_cr = r_h/σ_obs : un σ gonflé hors équilibre se relaxe ou se disperse en quelques temps de traversée.
- **D. Lecture figée (GR + poussière)**, information : masse de Wolf M(r½) = 930 σ² r½ (r½ = 4/3 r_h), rapport M_dyn/M_b, et V_max d'un NFW (c de Dutton–Macciò) qui reproduit M(r½).
- **E. Séparateurs (I, n = 8, indicatif).** Spearman entre log(σ_obs/σ_iso(M/L = 2)) et r_t/r_h, Σ_b = M_b/(2π r_h²), g_ext/g_int, r_péri.

## Verdict
- **NAINES-OK** si les 8 passent A.
- **NAINES-PARTIEL** si tous les échecs de A sont H-T viables.
- **NAINES-ÉCHEC** si au moins un échec de A n'est pas H-T viable. La règle doit alors laisser ces naines figées, et un critère dérivé, non ajusté, devient nécessaire.

Contre-vérification V par un script indépendant :
- σ en MOND profond par la formule fermée σ⁴ = (4/81) G M a0, à comparer au calcul numérique ;
- orbites en intégrateur saute-mouton plutôt que solve_ivp ;
- r_t recalculé indépendamment.

V ne lit pas E.
