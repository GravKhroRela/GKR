# 1192 — PROTOCOLE : une pression interne de la charge, fournie par les rotors

Écrit le 17 décembre 2026, avant tout calcul. Question de l'auteur : « es-tu capable de trouver une force pour que la charge ne chute pas ? d'où vient-elle ? ». Analytique d'abord. Statuts : [D] démontré, [C] calculé et revérifié, [Ca] calculé une fois, [P] posé, [N] numérique, [I] interprétation, [O] ouvert.

## Cadre
- Pilier de l'auteur : principe d'équivalence de la charge ; aucune force de soutien ne la fait flotter. Le soutien de la v26 (U1′(4πG|P_c|), qui compensait aussi le champ de l'hôte) violait ce pilier : dossier 1100, la charge d'un satellite se sépare de ses étoiles en 40–150 Myr.
- Piste : une **contrainte interne** (pression) de la charge, dont la résultante sur tout morceau isolé est nulle, comme le gaz d'une étoile.
- Acquis : isotherme en gravité complète, loi dans la zone plate ssi σ⁴ = GM_b a0/4 ; transition 4–30 % hors loi (1116). Sur SPARC (1118) : ajuste les disques sans bulbe au moins aussi bien que la loi, échoue dans les bulbes compacts, bosse de transition prédite absente des données (−5 % direct). Pas de thermostat admissible trouvé ; fenêtres de m disjointes (isotherme non dégénéré : m ≲ 1e-3 eV ; convergence 1111 : 6e-3–1,2e-2 eV) ; dégénérescence de Bose (1117). Dossier 1191 (E) : le réservoir d'énergie des rotors dépasse de 10²–10⁴ l'énergie cinétique de la charge à 300–500 kpc ; le contact seul (P = 2πGκλ³ρ²) donne un cœur de ~π√κ ≈ 1 kpc. Note de refonte des rotors : les rotors définissent ψ(g_b) r = V_f² dans la zone profonde.

## Questions
- **Q1 (D) — Principe d'équivalence.** Montrer qu'une force de la forme −∇·Π (Π tenseur symétrique nul hors de la charge, en particulier une pression scalaire P(x), même si P dépend de champs extérieurs) donne une résultante nulle sur tout morceau de charge isolé : son centre de masse tombe exactement comme les baryons, dans tout champ extérieur, y compris non uniforme. Énoncer la condition sur un éventuel thermostat : il ne doit échanger que de l'énergie, pas d'impulsion (galiléen, relatif à la vitesse moyenne locale de la charge) ; un frottement relatif au référentiel du vide ou de l'horloge violerait le pilier. Dire en quoi cela diffère du pilier « chaque élément en chute libre » (question à l'auteur).
- **Q2 (D) — Pas d'équation d'état universelle.** Montrer qu'aucune équation d'état barotrope P(ρ) à constantes universelles ne donne des plateaux de hauteur V⁴ = GM_b a0 dans toutes les galaxies.
- **Q3 (D, Ca) — Une température fixée par les rotors.** Candidat local : Θ = p²/(2|∇p|), où p est le supplément de la loi (p ≈ √(a0 g_b) en régime profond, d'où Θ → V_f²/2). (a) Montrer qu'une charge en équilibre hydrostatique à σ² = Θ(r) donne σ⁴ = GM_b a0/4 sans réglage dans la zone plate, et le champ de la loi à quel ordre. (b) Résoudre l'équilibre (masse ponctuelle puis disque exponentiel en sphérique équivalent, ou Plummer) et donner l'écart de V_c à la loi dans la transition, à comparer à la bosse absente des données (1118). (c) Discuter ce que vaut Θ dans les régions de bulbe compact.
- **Q4 (Ca) — Satellites.** Dans le domaine de l'hôte, la température locale est celle de l'hôte : la charge d'un satellite est-elle chauffée et arrachée ? Ordres de grandeur pour un sphéroïde nain de la Voie lactée (σ ~ 10 km/s, à 50–100 kpc) ; conséquence pour 1143 (sphéroïdes en poussière froide).
- **Q5 (I, O) — Construction.** Quel terme de l'action pourrait réaliser ce thermostat (couplage des rotors à la dispersion de vitesse de la charge, sans impulsion) ; compatibilité avec une charge très dégénérée (condensat : pression = composante normale ou pression quantique ?) et avec la fenêtre de masse.

## Critères (fixés maintenant)
- **C1** : OUI si Q1 est démontré avec la condition sur le thermostat.
- **C2** : OUI si le no-go barotrope est démontré.
- **C3** : OUI si Θ donne σ⁴ = GM_b a0/4 sans réglage ET si l'écart à la loi dans la transition reste sous 5 % (bosse non vue, 1118) ; PARTIEL si la zone plate est exacte mais la transition dépasse 5 % ; NON sinon.
- **C4** : NON (bloquant) si la charge des sphéroïdes nains est arrachée en moins de quelques Gyr ; OUI sinon.
- **Verdict** : dire si la « pression des rotors » est une voie viable, et ce qu'elle exige de nouveau dans l'action.

## V
Agent indépendant, code propre ; ne lit jamais E/. Peut lire la note de l'auteur jointe (PDF, données) et, si disponibles, les dossiers 1100, 1116, 1118, 1143 du Project.
