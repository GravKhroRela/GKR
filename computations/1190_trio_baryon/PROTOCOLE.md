# 1190 — PROTOCOLE : le trio de rotors comme baryon

Écrit le 17 décembre 2026, avant tout calcul. Question de l'auteur : examiner l'idée « un minimum d'énergie à l'intérieur d'un trio rappelle le baryon » et voir ce qu'on peut en tirer. Analytique d'abord. Pilier intouchable : principe d'équivalence de la charge. Ne pas confondre exigence observationnelle et exigence de construction. Statuts : [D] démontré, [C] calculé et revérifié, [Ca] calculé une fois, [P] posé, [N] numérique, [I] interprétation, [O] ouvert.

## Cadre (dossiers 1187, 1188 ; revue « Cellule et transport »)
Site rotor C⁴ = τ⊗σ ; Γ_i = τx⊗σ_i (i = 1..3), Γ4 = τz⊗I, Γ5 = τy⊗I. so(5) = span{Γ_A, Γ_AΓ_B} (A, B = 1..4), de dimension 10, ≅ usp(4, J). Spin I⊗σ/2 ⊂ so(5) ; de l'isospin τ/2⊗I, seul τz ⊂ so(5). Trio = trois sites (64 états). Charge de cycle Q (3-cycle C = P12P23, C = ω^Q) ; énergie de cycle 3JQ² = J(2I − C − C†). Dictionnaire de 1187 (sur les cinq singulets d'un sextet) : Q = 0 ⇔ ε₁₂₃ε₄₅₆, 1 − Q² = projecteur « trio 123 incolore », 3Q² = Casimir de couleur SU(3) du trio.

## Questions
- **Q1 (D) — Contenu d'un trio.** Décomposition des 64 états sous S3 × U(4), puis sous SU(2)_σ × SU(2)_τ (« Wigner ») et sous Sp(4). Montrer (ou réfuter) : dans l'état neutre n₀ du sextet (Q = 0), chaque trio est dans la représentation totalement symétrique Sym³(4) = 20, dont le contenu (S, I) est (1/2, 1/2) ⊕ (3/2, 3/2), c'est-à-dire exactement le nucléon et le Δ du modèle des quarks. Donner aussi la place des parties mixtes (20') et antisymétrique (4̄).
- **Q2 (D, N) — Le minimum d'énergie dans un trio.** Pour les hamiltoniens naturels des rotors restreints à un trio : énergie de cycle, échange SU(4) −JK (somme des permutations de paires), Casimir de Sp(4) collectif, échange à deux corps invariant Sp(4) (Hubbard spin 3/2, U0, U2), champ uniforme ΣH_Δ : spectre, fondamental, spin du fondamental, écart. Questions précises :
  (a) Le minimum sélectionne-t-il le secteur symétrique 20 (« incolore ») ?
  (b) Un hamiltonien de la famille des rotors (so(5) et permutations) peut-il séparer nucléon (S = 1/2) et Δ (S = 3/2) dans le bon ordre (Δ au-dessus) ? Énoncer le théorème analogue au f(S) de 1187 pour le trio, et dire si l'obstruction des dibaryons disparaît ou non pour les baryons.
  (c) Valeur de l'écart Δ − N en unités du hamiltonien, et rapport éventuel à comparer à des nombres du modèle des quarks (sans en faire une prédiction de masse).
- **Q3 (D, O) — Ce qui manque pour un vrai baryon : le confinement.** Dans le cadre GKR (rotors directionnels sans site vide ; modèle « Cellule et transport » : fermions couplés à un champ de jauge Z₂, flux π), existe-t-il une énergie qui croît avec l'écartement des membres d'un trio ? Analyse qualitative : phases d'une théorie de jauge Z₂ sur réseau avec matière (Wegner ; Fradkin–Shenker), cassure de corde. Dire précisément quelles données manquent pour conclure.
- **Q4 (I, O) — Ce qu'on pourrait en tirer pour la GKR.**
  (a) Une raison dynamique de ne garder que les trios neutres (question ouverte « pourquoi des états protégés par Spin(5) ? »).
  (b) La statistique : trio = fermion (centre de Spin(5) = (−1)^N), paire de trios = boson ; lien avec la borne de Tremaine–Gunn (1188).
  (c) La condition à respecter : un confinement dans le secteur de charge ne doit pas lever les petits écarts Δ des couches neutres, nécessaires au régime profond de la loi (terme en |y|³).
  (d) Toute conséquence observable (galactique ou autre), en distinguant construction et observation.

## Critères (fixés maintenant)
- **C1** : OUI si Q1 est démontré (contenu (1/2,1/2) ⊕ (3/2,3/2) des trios de n₀), NON sinon.
- **C2** : OUI si le minimum d'énergie d'un trio, pour au moins un hamiltonien de la famille des rotors **déjà présent dans le recueil** (énergie de cycle, −JK, Casimir de Sp(4), échange invariant Sp(4)), sélectionne le secteur 20 ; PARTIEL si seulement pour un hamiltonien nouveau ; NON sinon.
- **C3** : OUI si la famille des rotors peut ordonner Δ au-dessus de N sans sortir de l'algèbre engendrée par so(5) et les permutations ; NON si une obstruction de type f(S) l'interdit ; dans tous les cas, nommer le terme minimal requis.
- **C4** : le confinement est seulement examiné (pas de verdict OUI possible sans données) : dire s'il est compatible avec C2 et avec la condition Q4(c).
- **Verdict** : « structure baryonique établie » si C1 et C2 OUI et C3 OUI ou nommé ; « coïncidence de comptage » si C1 OUI mais C2 NON ; dans tous les cas, ce qui est établi n'a pas de conséquence galactique tant que Q4(d) n'en trouve pas.

## V
Agent indépendant, code propre ; ne lit jamais E/. Peut lire les dossiers 1187, 1188 et la revue « Cellule et transport » du Project.
