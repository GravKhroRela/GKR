# 1099 — Décapage des halos de charge des satellites par collisions

Écrit avant tout calcul, le 9 décembre 2026.

## Pourquoi
D'après 1098, la charge d'un satellite et celle de l'hôte sont au même endroit en phase polarisable (λ = 1) : le contact de cohésion g = 4πGκλ³m² (1096) agit entre elles. Le satellite traverse la charge de l'hôte à V ~ 200–400 km/s. Il faut savoir combien de charge il garde, et si cela reste compatible avec les dispersions observées des sphéroïdes.

## Données et constantes
- `data/astro/dsph_847.csv` : r_h, σ, r_péri, r_apo des 8 sphéroïdes classiques (lu comme donnée).
- σ/m = 1,48e15 (m/eV)⁵ cm²/g, avec λ = 1, sans amplification de Bose (borne basse) ; m de 4e-3 à 1,8 eV (fenêtre de la charge froide, 1096).
- Hôte : halo isotherme V_c = 150 / 200 / 250 km/s, charge ρ_h(r) = V_c²/4πGr². Vitesse au péricentre tirée de l'énergie et du moment cinétique dans ce potentiel : V_p²[1 − (r_p/r_a)²] = 2V_c² ln(r_a/r_p).
- Satellite : charge isotherme, V_s² = 3σ² (estimateur de Wolf), ρ_s(r) = V_s²/4πGr² à l'extérieur de r_1/2 = 4/3 r_h. Le champ de rappel est le champ observé (GM/r = V_s²), quelle que soit la loi qui le produit.

## Questions
- Q0. Régime : la vitesse V dépasse-t-elle la vitesse critique (le son) du condensat de l'hôte, c_s² = 4πGκρ_h ? Si oui, l'écoulement dissipe.
- Q1. Libre parcours : (a) d'un quantum de l'hôte dans la charge du satellite, ℓ_s = 1/(ρ_s σ/m), comparé à r_1/2 (opacité τ = ∫ρ_s σ/m dl le long d'une corde à r_1/2) ; (b) d'un quantum dans la charge de l'hôte, ℓ_h. Si τ ≫ 1, le satellite est opaque et le transfert est un flux d'impulsion ρ_h V² sur sa surface (régime de pression dynamique). Si τ ≪ 1, chaque quantum du satellite est frappé individuellement : la probabilité par orbite est P = L_orb/ℓ_h, et le coup ~V est à comparer à la vitesse d'échappement.
- Q2. Pression dynamique (si τ ≫ 1) : le rayon de décapage r_d est fixé par ρ_h V_p² = α ρ_s(r_d) V_s², avec α = 2 (critère sphérique de McCarthy et al. 2008). Résultat : r_d = V_s² √(α/(4πG ρ_h V_p²)). On compare r_d à r_1/2 et on calcule M(<r_d)/M(<r_1/2).
- Q3. Décapage continu (instabilité de Kelvin–Helmholtz, Nulsen 1982) : Ṁ ≈ π r_d² ρ_h V. On calcule le temps de perte de la masse M(<r_1/2) au péricentre, comparé au temps passé près du péricentre et à l'âge (~10 Gyr).
- Q4. Énergie : chauffage du satellite par le flux incident. La puissance déposée π r² ρ_h V³/2 est comparée à l'énergie de liaison M V_s² sur une orbite.
- Q5. Observations : les dispersions des sphéroïdes mesurent la masse dans r_1/2.

## Critères
- OUI (compatible) : r_d ≥ r_1/2 au péricentre pour les 8 sphéroïdes et les 3 V_c, et le temps de Kelvin–Helmholtz dépasse 10 Gyr.
- PARTIEL : r_d ≥ r_1/2 pour la majorité, ou bien temps de Kelvin–Helmholtz entre 1 et 10 Gyr.
- NON : r_d < r_1/2/2 pour la majorité, ou bien temps de Kelvin–Helmholtz < 1 Gyr : la charge sous r_1/2 serait perdue, ce que contredisent les dispersions observées.

Ce sont des ordres de grandeur. Aucun ajustement, aucun seuil ajouté.
