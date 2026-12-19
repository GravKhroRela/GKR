# 1245 — PROTOCOLE : la longueur de la paroi comme longueur collective (analogue de London et cohésion)

Écrit le 19 décembre 2026, avant tout calcul. Ordre de l'auteur : « lance tout et reviens avec des résultats ». Contexte : 1233–1244 ont fermé la voie microscopique de K_u (liaisons entre rotors ou cellules : raideur ~10⁻⁴⁷ K_u aux échelles de l'auteur, paroi de quelques cm ; 1244 et addendum). Leçon de BCS : les longueurs mésoscopiques (cohérence ξ, pénétration de London λ_L) sont **collectives**, faites de densités et de couplages au champ, non de liaisons de site. Requis : K_u = ε_Λ L² avec L ≈ 0,87 kpc ; ℓ = √(K_u/Π₀) = 349 kpc ; ℓH = 2πV_∞/√(3f_n) = 23,5 km/s (identité, 1243). Analytique d'abord. Vocabulaire : « charge temporelle » / « la charge » ; jamais « matière noire/sombre », « énergie sombre », « écrantage » ; **jamais « poser la paroi »**.

## Références
v27 (`V/gkr_v27_ref.tex`) : action (𝓛_Ψ, Gauss ∇·P_c = −(ρ − ρ̄), potentiel commun |P_v + λP_c|, cohésion κ, terme de bord, 𝓛_sel, 𝓛_u), sélection des phases, « Lecture de paires » (classe paramagnétique, Pauli–Clogston, parois de type I, coefficient quartique β/2 = −(Π₀ + q²/8πG)), « Géométrie du champ d'état », point critique de Dirac (point (v) « une longueur de cohérence »). Rapports `V/ref_V_*.md` : 1233 (K_u ≈ (3π²/4)κε_Λ jugé coïncidence), 1240, 1243 (lemme : toute raideur induite par un champ que l'on **minimise** est ≤ 0 et nulle aux pôles), 1244.

## Questions
1. **Champ contraint contre champ minimisé [D].** Le lemme de 1243 vise un champ minimisé. Le support q est fixé par Gauss à charge donnée (contrainte, pas minimisation libre). À distribution de charge fixée, une variation spatiale de l'activité λ (qui change la susceptibilité du vide, la polarisation P_v, le potentiel commun) coûte-t-elle une énergie de champ **positive**, non locale, qui se développe en gradient (λ ∇²λ, ou noyau 1/k²) ? Analogue électrostatique : énergie ∫D²/2ε à D fixé quand ε varie. Calculer le noyau en k exact, son signe, et la longueur qu'il définit (analogue de London, λ_L² ~ (raideur du champ)/(densité × couplage²)). Ne pas confondre avec le lemme de 1243 ; dire précisément quand il s'applique et quand non.
2. **Deux longueurs d'interface [D, N].** Écrire l'interface polarisée / non polarisée de la v27 comme une interface de Ginzburg–Landau à deux longueurs (cohérence ξ ↔ ℓ ; pénétration ↔ longueur du champ de soutien). Paramètre de Ginzburg–Landau κ_GL = λ_L/ξ ; la v27 dit type I : vérifier et chiffrer. Quelle longueur collective donne la paroi si K_u nu est supprimé (K_u → 0) ? Peut-elle valoir ~350 kpc et varier comme 1/H ?
3. **Cohésion et énergie du vide [D, N].** Le seul gradient de la charge dans l'action est la cohésion κ (coefficient 4πGκ). Un changement d'activité modifie-t-il la densité de charge ou le soutien de façon que la cohésion se transmette en raideur de λ, K_u = c κ ε_Λ (ou c κ × u_sat, u_sat = 8a₀²/3C) avec un coefficient c **dérivé** ? Valeur requise c ≈ 7,4 (1233 : 3π²/4 jugé coïncidence). Signe ?
4. **Synthèse franche.** Un mécanisme collectif donne-t-il K_u (ou une longueur de paroi) sans constante ajoutée ? Sinon, ce qui reste ouvert et pourquoi.

## Critères
Verdict par question ; statuts ; chiffres vérifiés numériquement ; références vérifiées en ligne sinon « de mémoire, non vérifié ». Une réécriture de K_u ne compte pas ; aucune coïncidence présentée comme dérivation.

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité : le rapport de V tient lieu d'analyse, relu par E.
