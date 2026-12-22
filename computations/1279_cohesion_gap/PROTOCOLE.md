# 1279 — PROTOCOLE : la cohésion portée par le gap (GL-B), et contrôle de trois pépites

Écrit le 22 décembre 2026, avant tout ajustement. V lit ce fichier et V/CONTEXTE.md ; jamais E/.

## Question

La cohésion actuelle coûte (κ/2)|Dq|². Le cahier des pépites propose GL-B : le même coût, porté par le vecteur w dirigé comme q, de module w = q/s, s = √(1 − q/a₀). Or w = 6 a₀ y, où y est le gap transverse des couches, et w = (g + q)/2 avec g = 𝒰₁'(q). Le coût porte alors sur le gradient du gap, comme dans la théorie de Ginzburg–Landau. Est-ce une meilleure cohésion que κ constant, et résout-elle la tendance de κ avec la masse ?

## Partie A — GL-B

A1 [D]. Vérifier w = 6a₀y = (g + q)/2 ; donner les raideurs longitudinale et transverse effectives sur q, leurs limites en champ faible et fort, et la longueur de cohésion en champ fort. Dire si l'énergie E = ∫[𝒱(q) − g_b·q + (κ/2)|Dw|²] est convexe dans la variable w ou q ; sinon, unicité numérique.
A2 [N]. SPARC, Q ≤ 2, i ≥ 30°, méthode des dossiers 1087/1092 : équilibre sphérique, charge à la loi au bord 2 r_last ; Υ_d, distance, inclinaison libres par galaxie avec a priori (0,1 dex autour de 0,5 ; erreurs du catalogue ; Υ_b = 1,4 Υ_d). Grille κ ∈ {0,03 ; 0,1 ; 0,3 ; 1 ; 3} kpc². χ² total de : loi seule ; κ constant (n = 0) ; n = 2 (κ₀𝒰₁''², dossier 1092) ; GL-B.
A3 [N]. κ libre et continu par galaxie, log₁₀κ ∈ [−3, log₁₀30] : corrélation de Spearman avec log M_b sur les galaxies dont le gain dépasse 4 face à la loi ; comparaison à n = 0 (référence 1092 : 0,67–0,70) et n = 2 (0,33–0,35).

Lecture fixée d'avance :
- GL-B PRÉFÉRÉE à κ constant si Δχ² total (meilleur κ global de chaque côté) < −100 et si le rééchantillonnage des galaxies la donne pire dans moins de 10 % des tirages.
- TENDANCE RÉSOLUE si |ρ| < 0,3 ; PARTIELLE si 0,3 ≤ |ρ| et ρ < ρ(n = 0) − 0,15 ; NON sinon.
- GL-B contre n = 2 : équivalentes si |Δχ²| < 100 ou si le rééchantillonnage est indécis (10–90 %).

## Partie B — contrôle indépendant de trois pépites (déjà calculées une fois par E)

B1. Groupe : équilibre à température uniforme d'une charge soutenue de masse 4,2×10¹³ M☉ dans R = 935,61 kpc, étoiles de Plummer 3×10¹¹ M☉ d'échelle b_P, sans gaz, mc² = 3 eV, κ = 0,1 kpc². Seuil s_T de disparition du condensat pour b_P = 10 et 20 kpc ; b_P frontière et cœur (rayon, masse) à s_T = 311 km/s. (Attention : raideur ; un tir direct depuis le centre échoue pour un cœur de plus de quelques kpc.)
B2. Borne σ²/σ_N² − 1 ≤ ⟨S⟩/(κ⟨1/S⟩) : redériver, et vérifier sur un Plummer par résolution directe de l'équilibre.
B3. Coefficient C de l'approche du plateau (g = √(a₀g_b) + C g_b + …) dans f = (K/2)(d² + z²) + (K_Y/2)Y² − A⟨√(d²X₀² + z²X₃² + Y²)⟩, X uniforme sur S³, K_Y = 6K, h conjugué à Y : fond fixé, une amplitude libre, deux amplitudes libres.

## Livrables

E/ et V/ : scripts, sorties ; V/V_1279.md. Statuts [D], [C], [Ca], [N], [I], [O]. Signaler toute erreur.
