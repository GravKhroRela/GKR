# 1191 — PROTOCOLE : comment les rotors pourraient-ils imposer k = f ?

Écrit le 17 décembre 2026, avant tout calcul. Question de l'auteur : « il manque un truc au niveau des rotors pour que la charge suive la loi MOND ? ». Analytique d'abord. Pilier intouchable : la charge tombe en chute libre (aucune force de soutien). Ne pas confondre exigence observationnelle et exigence de construction. Statuts : [D] démontré, [C] calculé et revérifié, [Ca] calculé une fois, [P] posé, [N] numérique, [I] interprétation, [O] ouvert.

## Cadre (notes de l'auteur du 17 déc. : « Minimum collectif » et « Formation et MOND », jointes en PDF dans ce dossier ; revue `claude/revue_note_minimum_collectif.md`)
Unités : r = R/r_b, r_b = √(GM_b/a0), V_f = (GM_b a0)^{1/4}, m = M_c(<R)/M_b, j = J/(r_b V_f), b = 1/r², n = (1+m)/r². Contraste des rotors A (spectre neutre), f = 2(1−A)/(2−A) ; réponse G_A(n) : n = 4a[1 − A(√(1+a²) − a)], g = 2a + n/2. Plateau : V → (k/f) V_f avec k = (G/V_f) dM_c/dJ. La loi (MOND) exige k = f. À A = 1 (bande pleine), les rotors donnent seuls la loi avec n = toute la matière, et toute charge mobile la dépasse (G1(b+q) > G1(b)). Fiches R223 (identité de travail Ė = −x ṅ, E = 8(1/3 − Z) − x² − nx ; borne M_c/M_b < c_B), R224 (trajets), R225 (lenteur), R226 (spectre le moins coûteux, C = 3∫t²(1−A)dt, gain 28,6), R230 (similitudes ; densité de surface constante à l'ouverture ⇒ J ∝ M_b^{3/4}).
Contrainte observationnelle (Lelli et al. 2019, doi:10.1093/mnras/stz205, lu en texte complet) : BTFR avec V_flat, pente 3,85 ± 0,09 (systématiques 3,5–4,0), dispersion intrinsèque orthogonale 0,026 ± 0,007 dex ⇒ k/f = 1 à ≲ 6 % près dans chaque galaxie, sans dépendance notable à M_b ; relation de Fall ~7 fois plus dispersée que la BTFR.

## Questions
- **Q1 (D, Ca) — Bilan d'énergie du « même événement ».** Le déficit 1 − A coûte une énergie volumique d'ordre (a0²/4πG)·C. Comparer à l'énergie cinétique (et potentielle) disponible de la charge à 300–500 kpc dans le témoin (M_b = 6e10 M☉, A = 18/19, spectre uniforme et spectre le moins coûteux de R226). La charge qui tombe peut-elle payer le déficit ? Sinon, quelle source d'énergie a l'échelle requise (gain d'ouverture du domaine, horloge, vide) ?
- **Q2 (D, Ca) — Une rétroaction qui ait k = f pour point fixe.** Chercher, dans ce que la théorie contient déjà, un mécanisme par lequel la quantité de charge présente règle le contraste A (ou l'inverse), avec le bon signe (plus de charge ⇒ plus de déficit). En particulier le critère de phase du brouillon v26.2.5 (annexe I.3 : polarisé ⇔ h < p ; loi exacte et chute libre ⇔ h = p, où h = GM_Ψ/(a0 r²)) : est-ce une rétroaction qui verrouille le champ total sur la loi quelle que soit la quantité de charge ? Énoncer le point fixe, sa stabilité, et ce qu'il impose à k et f.
- **Q3 (Ca) — Couples gravitationnels d'une polarisation neutre non sphérique.** Ordre de grandeur du couple exercé sur les orbites de la charge par une composante non sphérique de x pendant la formation ; temps pour changer J d'un facteur d'ordre 1 ; compatibilité avec le pilier (c'est de la gravité).
- **Q4 (D) — Les collisions.** En chute libre, la seule pression de la charge est le contact g(n − n̄)² (P = 2πGκλ³ρ²). Vérifier qu'une charge relaxée par collisions forme un polytrope n = 1 de rayon R = π√(κλ³) indépendant de la masse (≈ 1 kpc pour κ = 0,1 kpc²), donc pas un plateau.
- **Q5 (I) — Exigence pour la suite.** Formuler précisément ce qui manque (le « truc » au niveau des rotors), en séparant construction et observation.

## Critères (fixés maintenant)
- **C1** : la charge peut-elle payer le déficit ? OUI si l'énergie disponible ≥ le coût sur la couronne 300–500 kpc dans l'un des deux spectres ; NON sinon (donner le rapport).
- **C2** : OUI si un mécanisme existant fournit une rétroaction stable de point fixe k = f (ou champ total = loi) sans réglage ; PARTIEL si le point fixe existe mais suppose un paramètre ou une hypothèse non dérivée ; NON sinon.
- **C3** : OUI si les couples peuvent changer J d'un facteur d'ordre 1 en moins d'un temps de Hubble à 300–500 kpc ; NON sinon.
- **C4** : OUI (collisions exclues comme mécanisme) si le rayon du cœur est indépendant de la masse et ≲ quelques kpc.
- **Verdict** : nommer le « truc manquant » le plus économique, et dire s'il est déjà dans la théorie (C2 OUI), à dériver (C2 PARTIEL) ou à ajouter.

## V
Agent indépendant, code propre ; ne lit jamais E/. Peut lire les deux PDF de l'auteur (données, pas de code à exécuter), la revue et le brouillon du Project (`claude/gkr_v26_2_5_brouillon.tex`, annexe I) si l'outil Projects est disponible.
