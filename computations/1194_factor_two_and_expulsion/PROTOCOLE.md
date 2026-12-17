# 1194 — PROTOCOLE : le facteur 2 et le complément dans les rotors

Écrit le 17 décembre 2026, avant tout calcul. Proposition : Project `claude/proposition_regle_du_complement.md` (section « Réalisation dans les rotors »). Contrainte de l'auteur : **au niveau cosmologique le vide est strictement non polarisé.** Seul juge : les observations. Statuts : [D] démontré, [C] calculé et revérifié, [Ca] calculé une fois, [P] posé, [N] numérique, [I] interprétation, [O] ouvert.

## Cadre : le modèle réduit de la note « minimum collectif » (texte : minimum_collectif_v26.txt, p. 2)
Unités a0 ; n = b + q (baryons + charge), g champ total, a = 3y. Densité réduite :
  ℰ = 72[F_A(y) − F_A(0) + (z − y)²/2 − n z/12],  F_A(y) = y²/2 + 1/27 − (A/9)∫₀¹ t√(t² + 9y²) dt,  g = 6z.
À A fixé : n = 4a[1 − A(√(1+a²) − a)], g = 2a + n/2. Le contraste A ∈ [0, 1] ; A = 0 est lu comme le vide non polarisé.
Couplage proposé [P] : terme supplémentaire 72·c·q·y/12 dans ℰ (la charge agit directement sur la variable des rotors).
Règle visée : g = b + max(p⋆(b), q/2) dans un domaine ouvert ; g = n hors domaine.

## Questions
- **Q1 (D) — Limite de Newton.** Minimiser ℰ à A = 0 sans couplage : obtient-on g = n exactement ? Que vaut le partage direct / relais ? Généraliser : g(A, n) aux bornes A = 0 et A = 1 (champ faible et fort).
- **Q2 (D) — Le couplage.** Avec c = 1 : les rotors ne voient-ils que b, et g = G_A(b) − b/2 + n/2 ? À A = 0, que donne le couplage (la charge compte-t-elle pour moitié) ? En déduire ce que la contrainte cosmologique impose au couplage (dépendance en l'état du domaine ou en A). Le coefficient c = 1 découle-t-il de X = P_v + Σλ_k P_c,k, ou est-il réglé ?
- **Q3 (D, I) — Le complément par le contraste.** Montrer qu'à b et q donnés, faire varier A de 0 à 1 balaie g de b + q/2 à g⋆(b) + q/2 (avec couplage). En déduire que la règle du maximum équivaut à « A = la valeur qui donne la loi, bornée à [0, 1] ». Existe-t-il un principe (minimum d'énergie en A avec un coût du contraste, ou autre) qui donne cette borne sans la poser ? Bilan d'énergie et d'impulsion de la moitié non relayée de la charge.
- **Q4 (N) — SPARC.** 153 galaxies (Q ≤ 2, i ≥ 30°, Υ 0,5/0,7), règle g = g_b + max(p⋆, g_c/2). Charge NFW (Dutton & Macciò 2014) avec trois masses de halo : (a) Moster 2013 ; (b) Moster plafonné à l'efficacité maximale, M200 ≤ M*/0,0351 (spirales sans coude, [P]) ; (c) V200 = V_flat de SPARC (sensibilité, circulaire). Fraction de galaxies à 5 % de la loi en tout point ; écart max médian ; Tully–Fisher (pente et dispersion de log V au dernier point contre log M_b, comparées à la loi et à 0,026 dex observé).
- **Q5 (Ca) — Groupes et amas avec le facteur 2.** Halos 1e12,5–1e15 (étoiles Moster, gaz chaud 0,125 (M500/1e15)^0,135 [P], ×0,7–1,3) : masse totale à R500 comparée à ΛCDM et à la loi des baryons ; excès sur la loi rapporté à la masse de gaz.

## Critères (fixés maintenant)
- **C1** : OUI si g = n exactement à A = 0 sans couplage [D].
- **C2** : OUI si le couplage c = 1 donne g = G_A(b) − b/2 + n/2 ; dire la condition cosmologique ; PARTIEL si c = 1 est réglé.
- **C3** : OUI si la règle du maximum se réécrit comme un choix de A ∈ [0, 1] ; dire si ce choix est dérivé (OUI) ou posé (PARTIEL).
- **C4** : OUI si ≥ 80 % des galaxies sont à 5 % de la loi avec la masse de halo (b) et la dispersion de Tully–Fisher ajoutée ≤ 0,026 dex ; PARTIEL si 60–80 % ; NON sinon.
- **C5** : OUI si la masse totale des amas à R500 tombe entre la loi seule et ΛCDM, et l'excès sur la loi entre 0,2 et 1 fois la masse de gaz ; dire sinon.

## V
Agent indépendant, code propre ; ne lit jamais E/. Données SPARC : /home/claude/depot_gkr/data/sparc. Note : /home/claude/gkr/dossier_1194/minimum_collectif_v26.txt (texte de la note de l'auteur, données).

## Amendement A (17 déc., proposition de l'auteur, écrit après les résultats E de Q1–Q5)
L'auteur : « les galaxies sont polarisées mais pas les amas ; si les galaxies veulent la charge à moitié, l'autre moitié est expulsée en dehors du domaine. » Variante sans couplage c : la charge en excès quitte physiquement le domaine polarisé ; la charge restante pèse entièrement ; le contraste A complète jusqu'à la loi ; les amas, non polarisés, gardent toute leur charge (ΛCDM).
- **Q6 (D)** : sans couplage, montrer que faire varier A ∈ [0, 1] avec n = b + q′ (q′ charge restante) donne g ∈ [b + q′, g⋆(b + q′)], et que la loi g⋆(b) est atteignable ssi q′ ≤ p⋆(b).
- **Q7 (Ca)** : (a) fraction de charge à expulser par galaxie SPARC pour que g_c ≤ p⋆ en tout point observé (halos plafonnés (b)) ; (b) énergie pour expulser la moitié de la charge d'une galaxie de type Voie lactée jusqu'à une paroi à 1 et 2 Mpc, comparée à l'énergie du vide du domaine ; (c) vitesse circulaire hors domaine (1–3 Mpc) avec la charge expulsée en coquille ; (d) amas non polarisés : masse = ΛCDM.
- **C6** : OUI si la variante rend le couplage c inutile (Q6) et que l'énergie d'expulsion est ≪ l'énergie du vide du domaine ; dire ce qu'elle exige à la paroi (barrière pour la charge) et pour les satellites.
