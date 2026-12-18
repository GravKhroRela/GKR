# 1217 — BILAN : la pression du halo extérieur ne tient pas la paroi

18 décembre 2026. Dossier à temps limité ; analyse de V (V/V_1217.md, lib1217.py, trois scripts et leurs sorties), relue par E. Protocole écrit avant le calcul.

## Image
On espérait que l'« atmosphère » du halo, qui n'est pas froide, pousse la peau du domaine de l'extérieur. Mais une peau ne tient que si le gaz est plus dense dedans que dehors. Ici, le gaz chaud ne peut pousser la paroi qu'en s'entassant à l'intérieur, et la masse qu'il faudrait y entasser détruirait la loi.

## Résultats (V)
- **Q1 — C1 = OUI [D, N].** Identité étendue : Π(λ_c) + 2K_u∫u′²/r + C − J_c + G_h − P_ext = 0, avec G_h = ∫ρ g_h ≥ 0 (la masse chaude intérieure attire la charge étiquetée, vers l'intérieur) et P_ext = σ*²∫ρ_h|λ′| (réaction de la marche, seul terme vers l'extérieur). En paroi mince, P_ext = P_intérieure − P_extérieure : c'est une surpression intérieure, pas la pression extérieure. Identité à 1e-11 ; limite ρ_h → 0 = 1216 ; viriel à 1e-13.
  - Lecture L2 (chaleur latente sur la seule charge étiquetée) : P_ext ≡ 0 [D].
  - Borne : P_ext ≤ σ*² max ρ_h dans la paroi ; une composante ergodique décroît vers l'extérieur, donc tenir la paroi exige au moins 0,9–3,8e12 M☉ de charge chaude non soutenue dans le domaine [D, N].
- **Q2 — C2 = NON.** Halo NFW, M200 = 1,0–1,5e12 M☉, concentration de Dutton–Macciò ± 0,11 dex : à 180 kpc, ρ = 150–260 ρ̄, σ_r = 82–98 km/s (Jeans), pression 0,8–2,0 Π₀. État physique sans collisions : P_ext = 1,3–9,3 % de F (1,7–2,8 Π₀ contre 55–76 en paroi mince ; 0,04–0,12 contre 1,6–1,8 en paroi large) [N, C]. Le cas « Boltzmann avec réservoir » donnerait formellement assez, mais demanderait 3e18–2e37 M☉ : irréalisable. Budget large (charge jusqu'à 3 R200 + 10 Gyr d'accrétion) : 0,23–0,80 fois la masse minimale. Accrétion (Fakhouri et al. 2010) : 2–6e10 M☉/Gyr, pression 0,2–9 % de F ; il faudrait 10 à 200 fois plus.
- **Q3 — C3 = NON (L1, paroi tenue).** Δlog g(100 kpc) ≥ 0,33 (paroi mince), 0,14 (R_h = 300 kpc), 0,03 (paroi large, borne inférieure) ; isothermes à l'équilibre : ≥ 0,07 dex dans le cas le plus favorable, 0,5–7 dex pour σ ≤ 120 km/s [N]. Sans piégeage, le seul transit déplace log g de ≈ 0,12 dex à 100 kpc pour une paroi à r_ex [C]. Sans collisions, la charge entrée ne peut ni se refroidir ni s'étiqueter (règle 3 circulaire).

## Erreurs du protocole (relevées par V)
1. Le facteur exp(σ*²/σ_h²) suppose une relaxation qu'une composante sans collisions n'a pas.
2. Ce n'est pas la pression extérieure qui pousse, mais la surpression intérieure.
3. σ_h ≈ V/√2 trop grand : Jeans donne 58–98 km/s entre 180 et 550 kpc.
4. Avec la règle 3 circulaire, 75–99 % du halo n'est pas étiqueté, pas seulement sa queue : le coût est sous-estimé.

## Verdict
**Défavorable.** Aucune lecture n'a C2 = OUI ; là où la paroi serait tenue (L1 avec piégeage), la loi est détruite. La voie « pression venue de l'extérieur » est fermée, comme les voies « pression intérieure » et « suppression des forces vers l'intérieur ». Il reste : (4) un terme nouveau, non gravitationnel, d'au moins 1,6 Π₀ ; (5) poser la paroi. Décision de construction à prendre par l'auteur.

## Remarque pour la v27
Le texte est en lecture L1 (le gain lit la densité totale) ; passer en L2 obligerait à réécrire le paragraphe sur les galaxies membres d'amas. Ajouter à la question ouverte « paroi » : la pression du halo extérieur ne suffit pas (1,3–9 % du besoin).
