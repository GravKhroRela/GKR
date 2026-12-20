# 1248 — PROTOCOLE : une raideur K_u abaissée (k ≈ 0,3) résout-elle le problème de la paroi ?

Écrit le 20 décembre 2026, avant tout calcul. Demande de l'auteur : « vérifie si cela résout notre problème ». Contexte : 1247 montre qu'une K_u constante passe toutes les contraintes d'objets pour k = K_u/K_u,v27 ∈ [0,125 ; 0,42] (≈ [0,33 ; 0,42] avec le halo lourd de M33), et que la valeur de la v27 (k = 1, V_∞ = 16,5 km/s) est trop haute ; E propose k ≈ 0,3 (V_∞ ≈ 9 km/s). « Notre problème » est celui de la **paroi des domaines** (dossiers 1215–1240) : aucune sphère stationnaire dans la v27 (plancher Π₀/2 ; lemme de signe : seul un gain sur la paroi peut la pousser) ; meilleure solution partielle (1240, « voie C ») : K_u réduit (~0,12–0,2) + activité conservée + source de naissance/accrétion, qui tient les galaxies massives mais casse les naines (facteur 8–17 pour exister, 50–140 pour garder la loi), contredite par les naines isolées qui suivent la loi. Vocabulaire : « charge temporelle » / « la charge » ; jamais « matière noire/sombre », « énergie sombre », « écrantage » ; **jamais « poser la paroi »** (la position de la paroi doit être un résultat du calcul).

## Questions
1. **La paroi de la v27 à k ∈ [0,125 ; 0,42] [D, N].** Le bilan de sphère stationnaire de la v27 (Π(λ_c) + 2K_u∫u′²/r dr + C − J_c = 0) admet-il une solution pour une valeur de cette fenêtre ? Le plancher Π₀/2 dépend-il de K_u ? Dire exactement pourquoi la paroi « ne lit pas K_u » (1247) ou corriger.
2. **La voie C de 1240 à k = 0,3 (et aux bords 0,125 et 0,42) [N].** Refaire, avec le code de 1240, les tests : Voie lactée (existence, R_h, loi intacte, Leo I/II, Leo T, Phoenix), Grand Nuage, M33 (1247), naines isolées (existence et loi : Aquarius, CVnIdwA, WLM…). La fenêtre de 1247 et les exigences de la voie C (k ≲ 0,12 pour la Voie lactée avec loi intacte ; k ≤ 0,005–0,12 pour les naines) se recouvrent-elles ? Chiffrer chaque facteur manquant.
3. **Conséquences du changement de K_u dans le reste de la v27 [N].** ℓ (∝ √k), ℓH, nombre du tri N, V_∞, épaisseur des couches (lentilles faibles), seuil de Hardy, satellites, ultra-diffuses : ce qui change, ce qui reste ; rien ne doit casser ailleurs.
4. **Verdict franc.** Le problème de la paroi est-il résolu, partiellement résolu, ou inchangé ? Ce qui manque encore, chiffré.

## Critères
Statuts ; chiffres vérifiés numériquement ; réutiliser le code de 1240 et 1247 ; références vérifiées en ligne sinon « de mémoire, non vérifié ». Ne rien forcer.

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité : le rapport de V tient lieu d'analyse, relu par E.
