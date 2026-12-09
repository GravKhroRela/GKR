# 1099 — Rapport du vérificateur V (calcul indépendant)

Code : `V/v1099.py` (python3 -I, numpy), sortie complète `V/sortie_v1099.txt`. Rien lu dans E/.
Hypothèses du protocole : hôte isotherme V_c = 150/200/250 km/s, V_p tiré de r_p, r_a (Pace et al. 2022, `dsph_847.csv`), V_s² = 3σ², r_1/2 = 4/3 r_h, α = 2. Ajouts de V : orbite intégrée dans le potentiel isotherme (moyennes orbitales), étoiles en Plummer (a = r_h, M* = 10^logMs) pour l'estimation alternative.

## Section efficace (contrôle)
a = Gκλ³m³/ħ², σ = 8πa², κ = 0,1 kpc² : a(1 eV) = 3,24e-12 m, **σ/m = 1,477e15 (m/eV)⁵ cm²/g** : la valeur 1,48e15 du protocole est confirmée. Fenêtre : 1,5e3 cm²/g (4e-3 eV) à 2,8e16 cm²/g (1,8 eV). Born : ka ≤ 2e-7 à 300 km/s.

## Q0 — Régime
c_s = (4πGκρ_h)^½ au péricentre : 0,58–1,76 km/s (ρ_h = 6e-5 à 6e-4 M☉/pc³). V_p = 175–520 km/s, soit **V_p/c_s = 230–330** pour les 24 cas. Écoulement très supercritique : pas de protection superfluide, il dissipe. **OUI (régime dissipatif).**

## Q1 — Libre parcours, opacité
- τ à travers la corde b = r_1/2 (profil r⁻², τ = (σ/m)V_s²/4Gb) : **5–20 à m = 4e-3 eV**, 1e14–4e14 à 1,8 eV (τ ∝ m⁵). Le satellite est opaque dans toute la fenêtre (de justesse au bas, τ ≥ 5).
- ℓ_h au péricentre (V_c = 200) : 9–29 kpc à 4e-3 eV, ~1e-9 pc à 1,8 eV. Coups par orbite L_orb/ℓ_h ≥ 10 même à 4e-3 eV.
**Verdict : régime de pression dynamique (τ ≫ 1) partout.**

## Q2 — Pression dynamique (image du protocole)
r_d/r_1/2 au péricentre :

| | Dra | UMi | Car | Sex | LeoI | LeoII | Scl | For |
|---|---|---|---|---|---|---|---|---|
| V_c=150 | 2,95 | 1,90 | 1,66 | 1,16 | 1,22 | 1,98 | 1,49 | 1,68 |
| V_c=200 | 1,66 | 1,07 | 0,93 | 0,65 | 0,68 | 1,11 | 0,84 | 0,95 |
| V_c=250 | 1,06 | 0,68 | 0,60 | 0,42 | 0,44 | 0,71 | 0,54 | 0,61 |

r_d ≥ r_1/2 : 8/8, 3/8, 1/8 (12/24) ; r_d < r_1/2/2 : 0, 0, 2/8 (Sextans, Leo I à 250). Masse perdue sous r_1/2 (profil r⁻², M ∝ r) : au plus 1 − r_d/r_1/2, soit 5–58 %.
**Profil NFW (r⁻³ externe)**, normalisé à M(<r_1/2) de Wolf, critère α ρ_s GM(<r)/r : r_d/r_1/2 minimal = 1,15/1,35/1,72 (V_c = 150 ; r_s = 0,5/1/2 r_1/2), 0,68/0,68/0,64 (200), 0,41/0,29/0,03 (250). Résultat proche de l'isotherme pour r_s ≤ r_1/2 ; nettement pire à V_c = 250 si r_s = 2 r_1/2 (densité plus faible près de r_1/2).
**Verdict Q2 : PARTIEL** (moitié des cas r_d ≥ r_1/2, rarement < r_1/2/2).

## Q3 — Kelvin–Helmholtz
Ṁ = π r_d² ρ_h V (formule du protocole) :
- au péricentre, t = M(<r_1/2)/Ṁ = **0,36–2,2 Gyr** ; < 1 Gyr pour 7/8 (150), 5/8 (200), 4/8 (250). Le temps passé à r < 2r_p est 0,4–3,4 Gyr par orbite : comparable.
- en moyenne orbitale (orbite intégrée) : **0,84–17 Gyr** ; < 10 Gyr pour 7/8 à chaque V_c (seul Leo I, peu de péricentres, au-delà) ; < 1 Gyr pour Draco à 150.
(Avec r = min(r_d, r_1/2) : 1,6–17 Gyr en moyenne.)
**Verdict Q3 : PARTIEL, à la limite de NON** (moyenne orbitale 1–10 Gyr pour la plupart ; au péricentre seul, < 1 Gyr pour la majorité).

## Q4 — Énergie
Énergie déposée par orbite sur la section π r_1/2² (π r² ρ_h V³/2 intégré sur l'orbite) / M(<r_1/2)V_s² : **17–510**. Même si 1 % seulement du flux incident était thermalisé dans la charge du satellite, elle serait déliée en une orbite. L'essentiel du flux peut contourner le satellite (choc d'étrave) ; l'énergie ne tranche donc pas seule, mais elle n'apporte aucune marge. **Verdict Q4 : défavorable (NON sur ce seul critère, ordre de grandeur).**

## Q5 — Observations
M(<r_1/2) de Wolf = 0,78–9,5e7 M☉ ; étoiles (Plummer) = 1–25 % de cette masse : la charge porte 75–99 % de la masse sous r_1/2. Sans elle, σ tomberait à σ(M*/M)^½ = 0,8–5,5 km/s contre 6,6–12,1 observés. Toute perte substantielle sous r_1/2 est donc exclue par les dispersions.

## Évaluation critique de l'image « pression dynamique »
Le critère ρ_h V² = α ρ_s V_s² suppose que la charge externe du satellite est retenue par **tout** le champ du satellite (V_s²/r), comme un gaz dans un puits de matière noire. L'article dit autre chose pour la phase polarisable :
- le soutien est « une force par unité de masse, la même pour tous les flots en un point » (§ Principe d'équivalence) ;
- « en phase polarisable, le soutien compense l'attraction de l'hôte sur toute charge, si bien qu'un satellite ne garde la sienne que dans 4–5 kpc » (annexe F, réflexe du Grand Nuage), c.-à-d. là où le champ des baryons du satellite dépasse celui de l'hôte.

Lecture de V (champ faible, à symétrie locale) : force nette sur la charge = −g_tot + U₁′(p), p = 4πG|P_c| = champ propre de la charge ; comme U₁′(p) − p = g_N^loi, la charge ne sent plus son autogravité, seulement −g_b + g_N^loi(p) ; au repos les deux s'équilibrent. **Le rappel d'une couche de charge vers son satellite n'est donc que le champ des baryons du satellite**, g_b = GM*(<r)/r², pas V_s²/r.

Estimation alternative (α ρ_s(r) GM*(<r)/r = ρ_h V_p²) :
- r_d,bar = 0 (aucun rayon) pour les 24 cas, sauf V_c = 150 : Leo I 153 pc, Leo II 62 pc, Sculptor 37 pc, Fornax 682 pc, tous < r_1/2. **NON.**
- Plus grave, avant toute collision : le maximum de g_b,sat vaut 0,005–0,6 fois le champ de l'hôte V_c²/r_p (Sextans 0,005–0,013, Draco 0,025–0,07, Leo I 0,22–0,61). Aucun sphéroïde n'a de rayon où ses baryons dominent le champ de l'hôte ; la charge, que l'hôte n'accélère pas, et les étoiles, qu'il accélère, se sépareraient de r_h en ~17–67 Myr (½ g_hôte t² = r_h). Comme la charge domine le champ interne (V_s²/r_1/2 ≳ g_hôte), ce sont plutôt les étoiles qui suivraient la charge, et le satellite entier ne serait accéléré par l'hôte qu'à la fraction M*/M (1–25 %) : il ne serait pas lié en orbite. C'est le même mécanisme que la limite de 4–5 kpc du Grand Nuage, appliqué aux naines, où il ne laisse rien.

Conséquence : **dans la dynamique de l'article, le décapage par collisions n'est pas l'obstacle principal ; la non-rétention sans collision l'est**, et elle contredit l'existence même de sphéroïdes en orbite avec σ = 7–12 km/s. Ce point doit être vérifié par E ou I (signes vectoriels, caractère non linéaire de |p_hôte + p_sat|, et rôle de l'inertie de la charge vis-à-vis du soutien) avant toute conclusion ; V le donne comme ordre de grandeur, pas comme démonstration.

## Verdict
- **Selon les critères du protocole (rappel V_s²) : PARTIEL** — r_d ≥ r_1/2 dans 12/24 cas (8/8 à 150, 1/8 à 250), jamais < r_1/2/2 pour la majorité ; t_KH orbital 1–10 Gyr pour la plupart (0,4–2 Gyr au seul péricentre) ; robuste au profil NFW (r_s ≤ r_1/2). L'énergie déposée (×17–510 la liaison par orbite) penche vers NON.
- **Avec le rappel que l'article donne à la charge en phase polarisable (baryons seuls) : NON**, et ce dès la rétention sans collision.
