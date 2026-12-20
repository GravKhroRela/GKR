# 1269 — BILAN : la GKR minimale à mc² ≈ 2,5–3 eV face aux observations

20 décembre 2026. Protocole écrit avant calcul (PROTOCOLE.md). Vérificateur V indépendant, sans accès à E/ (rapport `V/V_1269.md`, scripts `V/lib1269.py`, `V/v1_sparc.py` … `V/v6_controles.py`, sorties `*_out.txt`, figures `fig_rar.png`, `fig_lentilles.png`). Relecture E ci-dessous.

## Contrôles E (refaits à la main ou dans un code séparé)
- Frontière de cohérence : la forme de V, r_f = (h³/4π^{5/2}ζ(3/2) G m⁴ V_f)^{1/2}, est identique à celle d'E, h^{3/2}/(π^{3/4} m² (4πGζ V_f)^{1/2}). Valeurs E pour V_f = 200 km/s : 391 kpc (3 eV) et 563 kpc (2,5 eV), comme V. ✔
- Densité de la loi en régime profond = sphère isotherme singulière : ρ = σ²/2πGr² avec σ² = V_f²/2 donne V_f²/4πGr². ✔ [D]
- M_c(<r_f) = V_f² r_f/G = 3,6×10¹² M☉ pour V_f = 200 km/s, r_f = 391 kpc. ✔
- Rayon de rebroussement (2√2/π) V_f t₀ ≈ 2,5 Mpc pour 200 km/s. ✔
- Point médian Voie lactée–M31 (390 kpc de chaque, s = 150 km/s, 3 eV) : E trouve D ≈ 4,4 avec V_f = 200 km/s pour les deux ; V donne 5,1 avec M31 plus rapide. Même conclusion : condensé. ✔
- Somme cosmique : ordre de grandeur n(>10⁸ M☉) ≈ 0,033 Mpc⁻³ × M_c ~ 10¹² M☉ ≈ ρ_c. ✔ (sortie de V : 0,97 ρ_c à 3 eV, 1,39 à 2,5 eV, 1,76 avec l'enveloppe jusqu'à 1 Mpc).
- χ² des lentilles relus dans `v2_lentilles_out.txt` : loi sans bord 141,6 ; enveloppe isotherme 141,0 ; coupure à r_f 187,6 (2,5 eV) et 266,7 (3 eV). ✔

## Résultats
1. **Galaxies [C, N] : passent.** Chaque point de SPARC est condensé (D ≥ 44 à 2,5 eV, ≥ 21 à 3 eV). r_f est 3,4 à 50 fois au-delà du dernier point. Relation d'accélération radiale : biais −0,012 dex, dispersion 0,13 dex (2 696 points, 147 galaxies, code indépendant). Tully–Fisher lue au dernier point avec le terme 5/8 : 51 M☉ km⁻⁴ s⁴ contre 49 mesuré (121 galaxies). Réserve : si la chaleur reste au cœur, UGC 9133 dépasse r_f à 3 eV.
2. **Lentilles [N] : la forme passe.** Au-delà de r_f, une enveloppe normale isotherme à σ = V_f/√2 prolonge exactement le plateau jusqu'au rebroussement (1,7–2,7 Mpc) : Δχ² = −0,7 face à une loi sans bord (KiDS-1000, covariance complète). Une coupure à r_f est exclue (+46 à 2,5 eV, +125 à 3 eV) ; une traîne en r⁻³ coûte +18.
3. **Inventaire [Ca] : point le plus fragile.** La charge des domaines condensés vaut 0,97 ρ_c (3 eV) et 1,39 ρ_c (2,5 eV), sans recouvrement ; 1,76 ρ_c avec l'enveloppe jusqu'à 1 Mpc. Par galaxie, le besoin à 1 Mpc dépasse de 1,3 à 4,5 fois le halo hérité et le fond moyen pour M_b ≤ 10¹¹ M☉. M_c(<r_f) ∝ m⁻² : 2,5 eV est pire que 3 eV.
4. **Groupes et amas [C, Ca].** M_sw ∝ m⁻⁴ confirmé (5×10¹² à 2,5 eV, 2,5×10¹² à 3 eV à r₂₀₀ ; accord à 20 % avec 1265). Amas de 10¹⁵ M☉ sans loi. Mais le rayon condensé varie peu avec la masse (190–390 kpc) : les groupes de 10¹³–10¹⁴ M☉ gardent une coquille condensée où la loi ne donnerait que 0,5 à 0,9 de la masse. **Tension nouvelle avec les groupes X.**
5. **Règle du mode dominant [C, N] : en conflit.** La charge entre la Voie lactée et M31 est condensée (D = 5–36) ; la Grande Ourse aussi (D = 6–13), et ses 26 galaxies SPARC suivent la loi comme les autres. Sous la forme « mode dominant global », la règle éteindrait M31 ou la Voie lactée ; sous la forme locale, elle rend son soutien au Grand Nuage (réflexe 2–8 km/s). **Il manque un critère de séparation des modes.** Piste non dérivée : les groupes jeunes ont encore de la charge intergalactique en expansion.
6. **Systèmes sans charge propre [C] : newtoniens.** Binaires larges (fraction de réponse ≤ 4×10⁻⁸), Pal 14 (≤ 6×10⁻⁵). Réflexe du Grand Nuage : 21–25 km/s contre 32 ± 4 (inchangé).
7. **Rotation héritée [Ca] : aggravée.** Le domaine va jusqu'à r_f, où g_b est minuscule : champ empilé −15 % à 200 kpc, −26 % à 500 kpc ; 12 % seulement des halos restent sous 5 % d'effet jusqu'à 300 kpc. Prédiction : le signal de lentille empilé baisse avec le spin des halos.
8. **Cosmologie [D, Ca] : un gain.** Fond en poussière froide (k_J = 1,2×10¹³ Mpc⁻¹ à 3 eV). Affleck–Dine avec |Ψ|¹⁰/M_UV⁶ : M_UV = 1,0–2,1 M_Pl,réd (3 eV), 1,1–2,3 (2,5 eV), sans opérateur d'ordre supérieur ; T_osc = 24–27 TeV. Risque ouvert : filaments de la forêt Lyman-α qui rebroussent, tant que le critère de rebroussement n'est pas précisé.

## Verdict
Le cadre minimal tient ses deux piliers sur les galaxies : criticité (loi exacte en tout point de SPARC, terme 5/8, Tully–Fisher) et sélection thermodynamique (condensat en place partout). Les difficultés se déplacent vers l'**environnement** (groupes, paires, filaments : critère de séparation des modes, définition du rebroussement, coquilles des groupes) et vers la **masse totale de charge** (inventaire). La fenêtre 2,5–3 eV n'est pas tranchée : 2,5 eV colle mieux à la bascule, 3 eV coûte moins d'inventaire.

## Pour la v28
Le bloc LaTeX de V (Q7) est repris dans la section « Confrontation » avec ces statuts. Questions ouvertes à afficher : inventaire ; séparation des modes (Groupe local, Grande Ourse, Grand Nuage) ; coquille condensée des groupes ; critère de rebroussement (filaments) ; rotation héritée ; conservation du halo du Grand Nuage ; cuspide des cœurs d'amas.

## Références
Vérifiées en ligne par V : Baldry et al. 2012 ; Lelli et al. 2019 ; Rogers & Peiris 2021 ; masse de la Grande Ourse (Tully, via arXiv:1210.2727). Vérifiées dans des dossiers antérieurs : Brouwer et al. 2021 ; Mistele et al. 2024 ; SPARC. De mémoire, non vérifiées : Moster et al. 2013, Dutton & Macciò 2014, Bullock et al. 2001, Hu–Barkana–Gruzinov 2000.
