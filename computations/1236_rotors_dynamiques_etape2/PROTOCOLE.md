# 1236 — PROTOCOLE : rendre le modèle dynamique (2) — dynamique inertielle et covariante des rotors à l'Étage I

Écrit le 19 décembre 2026, avant tout calcul. Accord de l'auteur : « va y ». Étape 2 du programme ouvert en 1235. Références : v27 (`V/gkr_v27_ref.tex`), rapport 1235 (`V/ref_V_1235.md`, en particulier la « Forme LaTeX proposée » et le « Protocole recommandé, étape 2 ») ; 1227 (`V/ref_V_1227.md`). **Analytique d'abord ; le numérique vérifie.** Vocabulaire : « charge temporelle » / « la charge » ; jamais « matière noire/sombre », « énergie sombre », « écrantage ».

## Point de départ (1235)
- Le seul statique qui pèse est celui des rotors (polarisation du vide 𝐏_v, état des couches, Étage II). Les multiplicateurs (Gauss, lissage) restent instantanés.
- Une inertie portée par ∂_t𝐏_v seul laisse le front au-delà de c (le 1,0006 de la v27) ; une cohésion covariante, −(κ/2)4πGλ g^{μν}∇_μ𝐗·∇_ν𝐗 avec 𝐗 = 𝐏_v + Σλ_k𝐏_{c,k}, met le front exactement à c et couple les rotors au courant de la charge (poids c_s²/c² ~ 10⁻¹²–10⁻⁸).
- Dynamique inertielle (second ordre), non gyroscopique : des spins ½ au pas de Planck seraient gelés.

## Questions
1. **L'action de l'Étage I élargie [D].** Écrire précisément 𝓛_rot (forme de travail de 1235), ses équations du mouvement pour 𝐏_v (et 𝐗), u_k, Ψ_k, la métrique et l'horloge ; compter les degrés de liberté (méthode de Dirac) ; dire ce qui est posé (inertie J_b = κ, forme covariante) et ce qui reste contrainte.
2. **Limite statique [D, N].** ∂_t → 0 redonne-t-il exactement l'Étage II de la v27 : loi des rotors, criticité U''_pol(0) = 4πG_N, n_vac ≡ 0 dans un domaine borné, contact g_c, compensation de l'autogravité par le soutien ?
3. **Causalité [D, N].** Symbole principal du système couplé (g, T, Ψ, u, 𝐏_v) sur fond homogène et sur les profils de paroi de 1216/1230 : toutes les vitesses caractéristiques ≤ c. Contrôle : la version non covariante redonne v/c ≥ 1,0006.
4. **Énergie positive (exigence (a)) [D, N, Ca].** Hamiltonien du système couplé ; bornée inférieurement ? La compensation exacte de l'autogravité, vraie en statique, devient-elle ε_G(ω) ≠ 0 en dynamique ? Chiffrer (estimation de 1235 : ~(ω√κ/c)² ~ 10⁻⁸ pour ω = 2π/10⁸ ans, sous la tolérance 1,3×10⁻⁴). Aucun mode d'énergie négative ?
5. **Obstacle dynamique [D, Ca].** La contrainte d'inégalité n_vac ≥ 0 en dynamique (problème de contact) : les « chocs » sur l'obstacle dissipent-ils (un frein, à confronter à 1221) ? Effet sur la paroi.
6. **Couplage au courant de la charge [Ca].** Inertie de la charge polarisée (c_s²/c²) ; principe d'équivalence (forces dépendant de la vitesse, ~v²/c_rot²) ; frottement dynamique (que la v27 disait insensible à tout terme nul à l'équilibre : ce terme dépend des vitesses, sort-il de ce théorème ?) ; réponse aux barres (1230 notait qu'un terme en (∇·v)² raidirait tous les modes de la charge) ; satellites.
7. **Stabilité [D, N].** Relation de dispersion du milieu homogène couplé (charge + rotors + u + horloge) : ω² ≥ 0 pour tout k, retard compris.
8. **Synthèse.** L'action dynamique écrite (LaTeX, notations de la v27) si elle satisfait les critères ; ce qu'elle apporte (exigences (a)–(c) de la question ouverte « Rotors dynamiques ») ; ce qu'elle change aux prédictions ; ce qu'elle laisse ouvert ; protocole recommandé pour l'étape 3 (paroi avec charge en mouvement), mis à jour.

## Critères de succès
Fronts ≤ c ; énergie bornée inférieurement ; limite statique identique à la v27 ; écart à la criticité < 1,3×10⁻⁴ ; aucune contrainte observationnelle dégradée (principe d'équivalence, pulsars, SPARC, barres). Statuts [D]/[N]/[C]/[Ca]/[I]/[O]/[P] ; ne rien forcer.

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
