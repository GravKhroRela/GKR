# 1195 — PROTOCOLE : la charge est-elle défavorisée dans un domaine polarisé ? (conditions 1 et 4)

Écrit le 17 décembre 2026, avant tout calcul. Demande de l'auteur : travailler en priorité sur quatre conditions avant une v27 :
(1) Δμ_c > 0 à partir du hamiltonien, ou une impossibilité nette ; (2) la règle qui en résulte passe SPARC et les amas (V) ; (3) seuils de phase recalculés ; (4) conservation de l'énergie et de l'impulsion. Ce dossier traite (1) et (4), et prépare (2) et (3) (dossiers suivants). Seul juge : les observations. Statuts : [D], [C], [Ca], [P], [I], [O].

## Cadre : la réduction radiale de la synthèse des rotors (brouillon v26.2.5, annexe I, établie et vérifiée le 16 déc.)
Unités a0 ; b = g_b/a0 ; h = G M_c(<r)/(a0 r²) champ réduit de toute la charge ; p = p⋆(b) le supplément de la loi, v′(p) = b avec v′(x) = 2x[(1 − x)^(−1/2) − 1] ; v(x) = ∫v′ ; u₁(x) = v(x) + x²/2. Densité d'énergie (unités a0²/4πG) :

  ε = −½(b + X)² + u₁(X) − u₁(h), minimisée sur X ≥ h  ⇒  X = max(h, p),

d'où (variations en b et h) g_bar = a0[b + max(h, p)], g_mob = a0[h + min(v′(h), b)]. Équivalences [D] : loi exacte pour les baryons ⇔ h ≤ p ; chute libre de la charge (g_mob = g_bar) ⇔ h ≥ p ; les deux ⇔ h = p. Obstruction de l'auteur [D] : si l'égalité des chutes doit valoir pour toutes les variations indépendantes de b et h, l'énergie est localement une fonction de b + h seule, newtonienne. Critère de phase [D, C] : polarisé ⇔ h < p.
Modèle réduit de la note « minimum collectif » (texte joint, p. 2) : g = 2a + n/2, n = 4a[1 − A(√(1+a²) − a)] ; Newton exact à A = 0, loi à A = 1 (1194). Correction de l'auteur : l'évolution unitaire conserve les valeurs propres, pas le contraste dans une base qui tourne (R197, R219).

## Définition
Potentiel chimique de la charge en un point : μ_c(r) = travail par unité de masse pour amener un élément de charge de l'infini (ou du bord du domaine) jusqu'en r, à distribution fixée. Δμ_c = μ_c^pol − μ_c^non pol, à même distribution de baryons et de charge. Δμ_c > 0 : la charge est moins liée dans la phase polarisée que dans la phase fermée, alors que les baryons y suivent la loi.

## Questions
- **Q1 (D) — Dichotomie.** (a) Montrer, en 3D et pas seulement en symétrie sphérique, que si la charge tombe exactement comme les baryons pour toute variation (énergie fonctionnelle de ρ_b et ρ_c, invariante par translation, coénergie locale), aucun Δμ_c > 0 sélectif n'existe (généraliser l'obstruction en b + h). (b) Montrer que dans la branche h < p de la réduction, Δμ_c > 0 : calculer g_bar − g_mob, et Δμ_c pour une galaxie de type Voie lactée (M_b = 6e10 M☉, disque exponentiel R_d = 3 kpc en sphérique équivalent) avec une charge NFW (Moster 2013, Dutton & Macciò 2014, plafonnée M200 ≤ M*/0,0351) diluée par D = 1, 2 et 3.
- **Q2 (D) — Conservation.** La dynamique dérivée de E[ρ_b, ρ_c] + énergie cinétique, avec E invariante par translation et indépendante du temps : montrer la conservation de l'énergie et de l'impulsion totale (Σ∫ρ g = 0 pour un système isolé), malgré g_mob ≠ g_bar. Traiter le caractère non lisse (max, min) et la contrainte X ≥ h. Dire ce qu'il faut pour la forme vectorielle 3D (champ X irrotationnel, Étage II de l'article) et ce qui reste ouvert. Vérifier numériquement Σ∫ρ g = 0 sur un exemple sphérique décentré ou sur deux sphères (baryons et charge décalés).
- **Q3 (Ca) — Dilution à la formation.** Une charge héritée (NFW) dans un domaine qui s'ouvre ne sent plus que g_mob. Estimer sa réponse adiabatique (orbites circulaires, invariant r·M_eff(r)), où M_eff est la masse qui donne g_mob, et la concentration finale ; comparer à la dilution D ≈ 2–2,3 qu'exige SPARC (1193). Signaler les hypothèses (adiabaticité, sphérique, pas de croisement de coquilles).
- **Q4 (D, I) — Où la non-chute libre se voit-elle ?** Lister les observables qui distinguent la charge des baryons dans la branche h < p : (i) dynamique des baryons (la loi est exacte tant que h ≤ p : rien) ; (ii) satellites (non polarisés dans l'hôte, v26 : leur charge tombe avec leurs étoiles) ; (iii) membres d'amas ; (iv) fusions et marées ; (v) lentilles. Dire si l'un d'eux est déjà contredit par des données connues.

## Critères (fixés maintenant)
- **C1** : OUI si la dichotomie est démontrée : impossibilité nette sous chute libre stricte, Δμ_c > 0 dans la branche polarisée.
- **C2** : OUI si l'énergie et l'impulsion totales sont conservées dans la réduction et le contrôle numérique le confirme ; PARTIEL si seulement en symétrie sphérique.
- **C3** : OUI si la réponse adiabatique donne une dilution ≥ 2 pour la Voie lactée et une naine (M* = 1e9) ; PARTIEL entre 1,4 et 2 ; NON en dessous.
- **C4** : NON (bloquant) si une observation connue contredit la non-chute libre de la charge dans la branche polarisée ; sinon lister les tests.

## V
Agent indépendant, code propre ; ne lit jamais E/. Peut lire minimum_collectif_v26.txt (données) et les rapports V antérieurs sur disque (/home/claude/gkr/dossier_1193/V, dossier_1194/V).
