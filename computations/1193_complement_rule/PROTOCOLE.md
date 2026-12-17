# 1193 — PROTOCOLE : la règle du complément contre les observations

Écrit le 17 décembre 2026, avant tout calcul. Proposition : `claude/proposition_regle_du_complement.md` (Project). L'auteur a levé les contraintes de construction ; seul juge : les observations. Statuts : [D] démontré, [C] calculé et revérifié, [Ca] calculé une fois, [P] posé, [N] numérique, [I] interprétation, [O] ouvert.

## Règle posée [P]
Dans le domaine d'une galaxie, champ radial total :

g = g_b + max( p⋆(g_b), g_c )

- g_b : champ newtonien des baryons ; g_c : champ newtonien de la charge ;
- p⋆ : supplément de la loi, 𝒱′(p) = 2p[(1 − p/a0)^(−1/2) − 1] = g_b, a0 = 1,132e-10 m/s² (3493 (km/s)²/kpc).

Les rotors complètent jusqu'à la loi, jamais au-delà. La charge est une poussière froide sans collisions, en chute libre ; en cosmologie homogène (g_b = 0) elle est la composante froide de ΛCDM. Hors des domaines (au-delà des parois, 1189), pas d'appoint.

## Charge de référence [P]
Halo NFW de la charge prédit sans ajustement, depuis la masse stellaire :
- masse de halo par la relation masse stellaire–masse de halo de Moster, Naab & White 2013 à z = 0 : M*/M200 = 2N[(M200/M1)^(−β) + (M200/M1)^γ]^(−1), log M1 = 11,590, N = 0,0351, β = 1,376, γ = 0,608 ;
- concentration de Dutton & Macciò 2014 (Planck, NFW, z = 0) : log c200 = 0,905 − 0,101 log[M200/(1e12 h⁻¹ M☉)], h = 0,7 ;
- 200 × densité critique, ρ_c = 136 M☉/kpc³ ; charge = 0,84 du halo (fraction cosmique hors baryons : on prend la masse NFW entière comme charge, et l'écart est noté).
Variante diluée : g_c → g_c / D (D = 1, 1,5, 2, 3).

## Questions
- **Q1 (N) — SPARC.** Galaxies Q ≤ 2, i ≥ 30° (comme 1118), Υ_disque = 0,5, Υ_bulbe = 0,7, M* = 0,5 L_disque + 0,7 L_bulbe. Pour chaque galaxie et chaque D : V_règle, écart maximal à V_loi sur les points observés, χ² comparé à celui de la loi, fraction des galaxies où l'écart reste sous 5 %, et D minimal qui ramène la règle à la loi à 5 % près. Effet sur la relation de Tully–Fisher (vitesse au dernier point : pente et dispersion de log V_règle − log V_loi).
- **Q2 (Ca) — Où la charge prend le relais.** Pour des halos de 1e10 à 1e15 M☉ (baryons : étoiles par Moster 2013, plus un gaz chaud de fraction posée, fourchette donnée), rayon r× au-delà duquel g_c > p⋆, et rapport M_charge / M_loi au rayon R500. Comparer à la carte cible (Project `claude/carte_cible_fige_souple.md`) : rien de plus que la loi dans les galaxies isolées et les groupes optiques ; une composante en plus dans les groupes X et les amas, d'environ 0,4–0,5 fois la masse de gaz (HIFLUGCS), au-delà d'un rayon qui diminue quand la masse croît (Bílek et al.).
- **Q3 (D, Ca) — Grandes échelles.** Sans parois, l'appoint agirait-il sur les perturbations linéaires (comparer √(a0 g_b) à g_c pour δ ~ 1 à 10 Mpc aujourd'hui, et à la recombinaison) ? En déduire la condition sur les domaines.
- **Q4 (Ca) — Au-delà du halo.** Avec une paroi à 450 kpc et sans paroi : vitesse circulaire équivalente (et ESD de lentille faible si possible) entre 100 kpc et 1 Mpc pour une galaxie de type Voie lactée et une de 1e10 M☉ d'étoiles. Comparer qualitativement aux lentilles faibles plates jusqu'à ~1 Mpc (Mistele et al. 2024, cité dans la carte cible).
- **Q5 (I, O) — Formation.** La charge tombe dans le champ de la règle, et non dans son propre champ : sera-t-elle plus ou moins concentrée que dans ΛCDM ? Argument analytique (sens de l'effet), sans simulation.

## Critères (fixés maintenant)
- **C1 (SPARC)** : OUI si, avec la charge de référence non diluée (D = 1), au moins 80 % des galaxies restent à 5 % de la loi en tout point observé ; PARTIEL si cela demande une dilution médiane D ≤ 2 ; NON si D > 2.
- **C2 (relais)** : OUI si la charge ne prend le relais (au rayon R500) que vers les groupes X et les amas (M200 ≳ 1e13 M☉) et y donne un supplément du bon ordre ; NON si elle domine déjà dans les galaxies isolées ou ne domine jamais dans les amas.
- **C3 (grandes échelles)** : énoncer la condition ; NON (bloquant) si l'appoint domine les perturbations linéaires même avec des domaines bornés.
- **C4 (au-delà du halo)** : dire si la règle donne une vitesse plate jusqu'à ~1 Mpc, et sous quelle hypothèse de paroi.
- **Verdict** : la règle tient-elle face aux observations testées, et quelle est la dilution de charge exigée.

## V
Agent indépendant, code propre ; ne lit jamais E/. Données SPARC : /home/claude/depot_gkr/data/sparc (table maîtresse SPARC_Lelli2016c.mrt et rotmod/ ; données, aucun script à exécuter).
