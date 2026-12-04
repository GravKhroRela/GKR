# Protocole 859 — Lecture à deux fluides (inspirée de Berezhiani–Khoury 2015), fixé avant calcul
Littérature : (i) MOND laisse une masse résiduelle d'amas ~ M_b, centrée sur les galaxies, non collisionnelle (Boulet : Famaey 2026,
arXiv:2605.10022 ; Angus 2007) ; (ii) masse de lentille du Boulet alignée sur la BCG à 4 kpc et sur l'ICL à ~20 kpc (Rihtaršič 2026 ; Cha 2025) ;
(iii) Berezhiani–Khoury : condensat = mélange superfluide + composante normale, fraction condensée 1 − (T/T_c)^{3/2} ; amas plus chauds.
Hypothèse 859 : seule la fraction condensée f_s = max(0, 1 − 2,612/(n λ³)) (m = 3,4 eV, n λ³ du halo figé NFW) peut passer en phase
souple ; la fraction normale reste figée (non collisionnelle, ΛCDM-like). Champ total en domaine souple :
g = g_loi(g_N,b) + G M_norm(<r)/r² ; référence figée : g_fig = G [M_b + 0,84 M_NFW]/r².
Critères :
C1 (amas 1e15 et 3e14, z = 0,3) : g/g_fig ≥ 0,85 à 30 et 100 kpc → OK.
C2 (Boulet, offset) : part du champ porté par la phase souple (g_loi − g_N,b) ≤ 0,15 de g à 100–300 kpc → OK.
C3 (galaxies) : excès g/g_loi − 1 ≤ 0,26 (0,1 dex) à 10–100 kpc pour halo 1e12 (baryons 6e10) et à 3–30 kpc pour halo 1e10 (baryons 1e9) → OK.
Verdict : DEUX-FLUIDES-OK si C1, C2, C3 ; sinon on nomme les critères violés.

# Partie B (ajoutée après le verdict de la partie A, avant calcul) — F2″ + dépairage σ* (809–812 ; critère de Landau de B–K)
Règle : la phase souple est interdite là où la dispersion de Jeans du condensat σ_J > σ* (terme 811, rampe raide) ; ailleurs, F2″ inchangée.
σ* = 248 km/s (fenêtre 235–255 de 809). σ_J : Jeans isotrope du condensat dans le potentiel total figé (NFW + BCG/bulbe + disque + TN).
B1 (amas 1e15, 3e14 avec TN) : σ_J > σ* sur tout le domaine où la naissance (g_b ≥ 4,3 g_c) est possible ET sur 1–150 kpc → CŒURS-OK.
B2 (spirale 1e12, naine 1e10) : σ_J < σ* sur le domaine souple de 858/854 (≥ 50 kpc pour la spirale) → GALAXIES-OK.
B3 (information) : masse de halo M200 au-delà de laquelle le cœur (10 kpc) dépasse σ*.
