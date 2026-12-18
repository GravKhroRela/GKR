# 1208 — E : bascule λ, Système solaire, binaires larges, barres

Code : e1208.py (a_rot = a0, η = 1).

## Q1 [N] — fenêtre du seuil
- SPARC (Υ = 0,5/0,7) : accélération baryonique maximale par galaxie, médiane 0,2 a0, 95 % à 24,5 a0, maximum 61 a0.
- Accélération solaire : 4,9e7 a0 (1 UA), 5,4e5 a0 (Saturne), 5,5e4 a0 (Neptune), 4,9e3 a0 (100 UA).
- Résidu λ·a_rot < 1e-14 m/s² à Saturne ⇒ **λ < 8e-5** à 5e5 a0 : la bascule doit être raide.
- Bulle figée autour du Soleil : 222 UA (seuil 1e3 a0), 70 UA (1e4), 22 UA (1e5).
**C1 : OUI**, fenêtre ~1e2 a0 (au-dessus des centres galactiques ; à confirmer pour les bulbes et les elliptiques) à ~1e5 a0, avec λ passant de 1 à < 1e-4 dans la fenêtre.

## Q2 [D/I] — PPN et BBN
- Si λ = 0 en champ fort, α_eff = 0 dans le Système solaire et les pulsars binaires : α₁ = −4α_eff = 0. **Les bornes PPN sont satisfaites**, à condition que la bascule y soit complète (λ < 1e-5 environ, borne |α₁| < 4e-5).
- En cosmologie homogène, l'accélération du khronon est nulle (N = N(t), a_i = ∂_i ln N = 0) : le terme α a² et W_t ne contribuent pas au fond. G_cos = G (β = λ_kh = 0). Le G du laboratoire est celui de la phase figée, G. **G_cos/G_N = 1 : pas de contrainte BBN** sur l'hybride ; la borne α ≲ 0,2 de V_1204 suppose α constant partout (G_N = G/(1 − α/2)), ce qui n'est pas le cas ici.
**C2 : OUI**, sous la condition que λ → 0 en champ fort. Les perturbations cosmologiques (où a_i ≠ 0) restent à étudier.

## Q3 [N] — binaires larges (champ extérieur de la Voie lactée g_e = 1,8 a0)
Équation de type AQUAL, μ(a) = g_N(a)/a :
| fonction | μ_e | L_e | amplification interne |
|---|---|---|---|
| hybride | 0,616 | 0,380 | 1,18 – 1,62 |
| simple | 0,643 | 0,357 | 1,15 – 1,56 |
| McGaugh | 0,665 | 0,380 | 1,09 – 1,50 |
L'hybride prédit une amplification de la gravité interne des binaires larges de ~1,2 à 1,6 selon l'orientation, un peu plus que la fonction simple. Les données sont contestées : Chae (ApJ 952, 128, 2023, doi 10.3847/1538-4357/ace101) trouve un facteur ~1,4–1,5 ; Banik et al. (MNRAS 527, 4573, 2024, doi 10.1093/mnras/stad3393) préfèrent Newton et excluent MOND à 16σ. **C3 : prédiction chiffrée, test direct**, non tranché par les données.

## Q4 [I] — barres
Sans halo de condensat (issue (a) de 1207), il ne reste que la friction des baryons : le freinage excessif de la v26 (≈ 4 fois trop, dossier 1115, dû au milieu froid de la charge) disparaît. Les observations préfèrent des barres rapides (rapport ℛ ≈ 1–1,4), en tension avec les simulations à halo de matière froide (Roshan et al., MNRAS 508, 926, 2021, doi 10.1093/mnras/stab2553). **C4 : l'hybride va dans le sens des observations.** À vérifier : que la décélération de la barre de la Voie lactée (−4,5 ± 1,4 km s⁻¹ kpc⁻¹ Gyr⁻¹, Chiba et al. 2021) ne soit pas trop faible sans halo (friction par le disque et le gaz seulement) — calcul non fait.
