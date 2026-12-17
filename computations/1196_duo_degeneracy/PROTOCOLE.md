# 1196 — PROTOCOLE : la dégénérescence du duo sépare-t-elle galaxies et amas ?

Écrit le 17 décembre 2026, avant tout calcul (une estimation sur des halos NFW génériques a été faite en conversation : bascule à M500 = 5e12–1,2e13 pour un boson de 2,5–3,1 eV ; elle n'entre pas dans le dossier). Idée de l'auteur : la charge est faite de duos indissociables de six rotors (deux trios, ~1 eV chacun), un boson de masse m ≈ 2 eV, en chute libre stricte. Hypothèse testée [I] : un domaine ne peut se polariser que si la charge y est une onde cohérente, c'est-à-dire dégénérée au sens de Bose. Seul juge : les observations. Statuts : [D], [C], [Ca], [P], [I], [O].

## Grandeur
nλ³ avec n = ρ_c/m et λ = h/(√(2π) m σ) (longueur thermique, k_BT = mσ²) ; seuil de Bose 2,612. nλ³ ∝ ρ_c/(m⁴σ³).

## Données (copies publiques du dépôt, /home/claude/depot_gkr/data ; données, aucun script à exécuter)
- SPARC (sparc/) : 153 galaxies Q ≤ 2, i ≥ 30°, Υ 0,5/0,7. Densité sombre déduite des données, ρ_d(r) = [d(r(V_obs² − V_bar²))/dr]/(4πG r²) (lissée ; points à ρ_d ≤ 0 écartés), σ = V_obs/√2. Variante : charge héritée NFW (Moster 2013 plafonné M200 ≤ M*/0,0351, Dutton & Macciò 2014), σ = V_c/√2.
- Groupes X : web/gastaldello07_table4.csv (16 groupes, NFW c_D, r_D, M_D à Δ) ; groupes de Milgrom : astro/content/07_clusters_groups_xcop/author_milgrom10_groups.csv (σ observée, rayon, masse dynamique).
- Amas : astro/content/07_clusters_groups_xcop/xcop_eckert19.csv (12 amas X-COP, c200, R500, R200, masses, f_gas) ; densité sombre = NFW total × (1 − f_gas − f_star), f_star = 0,016 si absente.
- Sphéroïdes nains : astro/dsph_847.csv (satellites) ; naines isolées : astro/isolated_855.csv. Densité moyenne sous r_1/2 = 4R_e/3 avec M_1/2 = 3σ² r_1/2 / G (Wolf et al.), σ = dispersion observée.

## Classement observé (cible)
- Polarisé (suit la loi) : galaxies SPARC ; elliptiques X isolées de M500 = 2–5e12 (Lelli et al. 2017 ; pas de données dans le dépôt, comparaison par masse seulement).
- Non polarisé : groupes X au-dessus de ~1,7e13 M☉ (masse en plus de la loi, Angus et al. 2008, Gastaldello et al. 2007), amas X-COP.
- Satellites dans leur hôte : non polarisés par la règle « une seule polarisation par milieu » (v26), indépendamment de la dégénérescence ; naines isolées : 6 sur 8 polarisables selon la v26.

## Questions
- **Q1 (N)** : pour chaque système, nλ³ (m = 2 eV) au rayon pertinent : galaxies, minimum sur les rayons observés et au dernier point ; groupes à r_D ; amas à 0,1 R500, R500 et R200 ; naines à r_1/2.
- **Q2 (N)** : fenêtre de masse. Borne haute m_max : la plus petite masse qui laisse une galaxie SPARC non dégénérée à un rayon observé (nλ³ ∝ m⁻⁴) ; borne basse m_min : la plus grande masse qui laisse un groupe ou amas non polarisé encore dégénéré au rayon où l'excès de masse est mesuré. Fenêtre non vide si m_min < m_max ; la comparer à 2–3 eV (duo de ~1–1,5 eV par trio).
- **Q3 (Ca)** : sensibilité : densité de charge diluée d'un facteur 2 dans les galaxies (1193) ; σ observée contre V_c/√2 ; choix du rayon des groupes.
- **Q4 (I, O)** : que doit-on ajouter pour les cœurs d'amas (dégénérés mais h > p) et les satellites (dégénérés, non polarisés par la règle de la v26) ; le lien dégénérescence ↔ polarisation est-il dérivable (couplage de phase L_TΨ, une seule polarisation par milieu) ?

## Critères (fixés maintenant)
- **C1** : OUI si une fenêtre m_min < m_max existe et contient au moins une partie de 2–3 eV ; PARTIEL si la fenêtre existe ailleurs ; NON si elle est vide.
- **C2** : OUI si la fenêtre résiste à la dilution d'un facteur 2 de la charge dans les galaxies et au choix de σ.
- **C3** : dire quels systèmes sont mal classés et par quel facteur en nλ³.

## V
Agent indépendant, code propre ; ne lit jamais E/.
