# Protocole 838 — Le plateau des lentilles au-delà de R200 est-il exigé ?

Écrit le 2 déc. 2026, avant tout calcul. Les critères ne changent pas après.

## Question
Le dossier 837 impose de limiter la phase souple aux halos virialisés. Les lentilles faibles autour des galaxies isolées l'admettent-elles, une fois le profil calculé proprement (ΔΣ projeté) et le terme à deux halos inclus ? Les données GAMA (redshifts spectroscopiques, isolement fiable au-delà de 0,3 Mpc selon Brouwer et al. 2021) sont le juge principal.

## Données (non fiables par principe ; `untrusted/.../brouwer/`)
- **D1 (principal) : GAMA isolées**, `Fig-4-C1_RAR-GAMA-isolated_Nobins.txt` + covariance (15 classes de g_bar).
- **D2 : KiDS-bright isolées**, `Fig-4-5-C1_RAR-KiDS-isolated_Nobins.txt` + covariance, en entier et limitée à g_bar ≥ 7,56e-14 m/s² (R ≤ 0,3 Mpc pour la masse moyenne).
- **D3 : KiDS en quatre tranches de masse**, fig. 3 (rayons), comme 817 et 835.
- Conversion des données : ESD corrigée du biais (colonne bias) ; covariance corrigée de même. Unités h70 conservées (h70 ≈ 0,963, déclaré).

## Galaxie modèle
- D1 et D2 : masse baryonique moyenne log M_gal = 10,69 (Brouwer 2021, échantillon KiDS-bright isolé, normalisé sur GAMA) ; variantes ±0,2 dex. Rayon de chaque classe : R = √(G M_gal / g_bar). Lentilles à z = 0,22.
- D3 : M_gal = 1,3 M_* aux milieux de tranche (convention 817).
- Halo : Moster (M_* = M_gal/1,3), concentration de Dutton–Macciò, R200 sur ρ_crit(0).

## Modèles (masse enfermée 3D M(r), puis ΔΣ projeté jusqu'à 20 Mpc, comparé aux données par g = 4G·ΔΣ, la conversion des auteurs)
- **L** : loi partout, M(r) = g_loi(G M_gal/r²) r²/G.
- **H1** : phase souple jusqu'à R_w = R200, puis condensat figé : M = M_ph(R_w) + M_NFW(r) − M_NFW(R_w).
- **H2** : idem avec R_w = 2 R200.
- **Λ** : ΛCDM, M = M_gal + M_NFW(r).
- **Terme à deux halos**, ajouté à tous les modèles : ΔΣ_2h = b ρ̄_m [w̄(<R) − w(R)], avec w(R) = 2∫₀^{100 Mpc} ξ_lin(√(R² + π²)) dπ, ξ_lin du spectre BBKS (σ8 = 0,811) à z = 0,22. Principal : b = biais de Sheth–Tormen du halo de Moster. Variante : b = 0.

## Critères
- χ² avec la covariance publiée. Δ_H = χ²(H1) − χ²(L).
- **P1 — PLATEAU EXIGÉ** : Δ_H > +10 sur D1 dans le principal ET dans la variante b = 0.
- **P2 — PLATEAU NON EXIGÉ** : Δ_H ≤ +10 sur D1 dans le principal. Préciser si H1 est meilleur que L.
- **P3 — CONTRADICTOIRE** : les conclusions de D1 et de D2 limitée à R ≤ 0,3 Mpc s'opposent, ou le verdict dépend de la masse (±0,2 dex). Le rapport le dit.
- Information : χ² de Λ ; χ²/ν de chaque modèle.

## Méthode
E calcule (`E/e_838.py`). V refait tout indépendamment à partir de ce protocole et des données, sans lire aucun E/. Python 3 -I -B, numpy/scipy seulement.
