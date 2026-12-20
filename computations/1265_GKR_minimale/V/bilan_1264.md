# 1264 — BILAN : la rotation héritée de la charge menace-t-elle la loi ?

20 décembre 2026. Mode à temps limité : le rapport de V (V/V_1264.md ; lib1264.py, v1_alerte.py, v2_profils_j.py, v3_echappatoires.py et sorties) tient lieu d'analyse. E l'a relu et a vérifié l'ordre de grandeur du comparateur : en régime profond 𝒱″ ≈ 2w, d'où δg/g ≈ −(1/3)(v/V)²·(g/g_b), soit 4–7 (v/V)² entre 100 et 180 kpc.

## Verdict
**L'alerte de 1262 tient, et elle est interne à la v27.** Une répartition réaliste du moment ne la supprime pas.

## Résultats
- **Reproduction [N]** (code indépendant, loi complète de la v27) : λ′ = 0,035 donne 17,2–19,1 J*. En rotation rigide, champ −7,6 à −9,5 % à 100 kpc, −31 à −40 % à 150 kpc ; équateur non lié dès 149–160 kpc. Loi à 4,5 % jusqu'au bord : λ′ ≤ 0,011 (≈ 1 % des halos).
- **Moment réaliste [N]** (profil de Bullock sur cylindres, μ = 1,06 / 1,25 / 2 ; coquilles j(M) ∝ M^1,3) : −4 à −11 % à 100 kpc, −21 à −38 % à 150 kpc ; l'effet descend vers l'intérieur (1,6–3,5 % à 50 kpc, contre 0,8 % en rigide).
- **Comparateur [D]** : en moyenne sphérique δq = −c₀/𝒱″(q) ; la bonne échelle est q𝒱″(q) ≈ 2g_b, ni g ni q. δg/g = −(2/3)(v/V)²/𝒱″(q) ≈ 4–7 (v/V)². La v27 (l. 358, 834) compare à la mauvaise échelle ; le « ~20 fois » de 1262 est à ramener à ~7, ses pourcentages restent justes.
- **Forme [D, O]** : une rotation rigide ne donne qu'une source l = 0 dans la charge ; l'aplatissement vient du bord (ouvert). Les lentilles empilées mesurent surtout la moyenne sphérique.
- **Observations [vérifiées]** : Lelli et al. 2017 (dispersion observée < 0,13 dex, surtout instrumentale) ; Li et al. 2018 (0,057 dex galaxie par galaxie). Sous ~50 kpc, l'effet (1–3 %) est indétectable dans SPARC. Il coince entre 100 et 170 kpc, aux rayons des lentilles : champ systématiquement trop bas, avec une dispersion liée au spin.
- **Cohérence interne de la v27 [C]** : la l. 466 utilise le couple de marée pour la taille des disques et dit que la charge « garde le moment qu'elle reçoit » ; le théorème de la l. 405 suppose un moment total nul.
- **Échappatoires [N, Ca]** : il faudrait retirer 65–80 % du moment. Baryons ~5 % ; normale qui s'évade (1257) 8–15 % ; phase interne exclue ; charge sans tourbillons n'aide pas ; perdre la charge à grand moment coûte 21–55 % de la masse (inventaire déjà court). Une naissance froide ne change rien : le moment hérité est un flot ordonné, pas de la chaleur ; le « nuage au repos » de la note (§8) est donc un postulat sur le moment.

## Choix pour l'auteur
(a) un postulat « la charge ne reçoit pas de couple de marée » (à motiver) ; (b) un canal d'évacuation du moment (absent) ; (c) accepter une loi qui baisse au-delà de ~100 kpc, avec une dispersion liée au spin : **prédiction testable** (lentilles empilées par spin ou par forme des disques ; à confronter aux données de 1254).

## Limites
Cohésion négligée, profil D non réoptimisé, partie aplatie sans déformation du bord, ni échantillon SPARC ni recalcul des lentilles. Propositions LaTeX (v27 l. 358, 834, 405, 466 ; note §8) dans V/V_1264.md, non appliquées.
