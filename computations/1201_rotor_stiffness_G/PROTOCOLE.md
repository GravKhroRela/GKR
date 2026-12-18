# 1201 — PROTOCOLE : peut-on démontrer g²/4π = Gm²/ħc à partir du hamiltonien des six rotors ?

Écrit le 18 décembre 2026, avant tout calcul. Demande de l'auteur : « cherche à démontrer analytiquement à partir du Hamiltonien des six rotors que g²/4π = Gm²/ħc ». Origine de la condition : note de l'auteur « Gauss et soutien des six rotors » (17 déc.), p. 9 : un flux de lien E (spin de lien, ancienne « cinquième passe ») d'énergie (ħc g²_eff/2d)|E|² par cellule, avec P_c = −mE/d², reproduit le coût de la v26, 2πG d³|P_c|², si et seulement si g²_eff/4π = Gm²/ħc. Dossier 1200 : c'est le seul pont non dérivé entre les rotors et la v26 (« raideur des rotors égale à G »). Statuts : [D], [C], [Ca], [N], [P], [I], [O].

## Cadre
Hamiltonien R57 de l'auteur (recueil du 17 déc., R57) : sur les 14 singulets des six rotors, H = M Σ_i Q_i² − t Σ_{e=ij} D_e (1 − χ_iχ_j)/2, avec 2td = ħc (vitesse c), pas d, masse au repos d'un porteur m = M/c². Paramètres : M, t, d, ħ, c. La condition à démontrer contient G.

## Questions
- **Q1 (D) — Analyse dimensionnelle.** Un hamiltonien dont les seuls paramètres sont (M, t, d, ħ, c) peut-il donner une relation qui contient G ? Énoncer ce qu'une « démonstration à partir du hamiltonien » peut établir, et à quoi la condition est alors équivalente (une échelle microscopique fixée en unités de Planck, ou une définition de G par les rotors, au sens de la gravitation induite de Sakharov).
- **Q2 (D) — Universalité.** Supposer que la raideur de flux par cellule est engendrée par un processus d'ordre n en M/t, J = κ t (M/t)^n (κ sans dimension). Pour quel n la condition est-elle indépendante de la masse du porteur (même G pour tout porteur, y compris un état lié dont la masse inclut l'énergie de liaison), comme l'exige le principe d'équivalence ? Que devient alors la condition ? Chiffrer d (en longueurs de Planck) en fonction de κ, et κ si d prend des valeurs déjà rencontrées dans le projet (par exemple 84 µm, revue de la note « géométrie »).
- **Q3 (D, I) — Ce que R57 contient déjà.** La borne de la note (p. 7–8) sur la susceptibilité de masse, χ_f ≥ M²/(144π b d³ c⁴), b = 2t : de quel ordre en M/t est-elle ? Est-ce l'ordre exigé par Q2 ? Ce qui manque à R57 (dossier 1200 : un flux de lien entier contraint par Gauss).
- **Q4 (I, O) — Programme.** Ce qu'il faudrait construire pour que la condition devienne un théorème : un modèle explicite (six rotors + flux de lien) dont la raideur de flux se calcule, et l'identification de G.

## Critères (fixés maintenant)
- **C1** : dire si la condition est démontrable à partir du hamiltonien seul ; si non, en donner la preuve [D].
- **C2** : OUI si l'universalité fixe un ordre unique n et réduit la condition à une seule relation entre échelles ; la donner.
- **C3** : dire si R57 a déjà le bon ordre en M/t.

## V
Agent indépendant, code propre ; ne lit jamais E/.

## Amendement A (18 décembre, demande de l'auteur : « démontrer à partir du hamiltonien des six rotors que u_pol''(0) = 4πG »)
- **Q5 (D)** : (a) dimensions de u_pol''(0) (énergie volumique par polarisation au carré) et combinaisons de (M, t, d, ħ, c) qui ont ces dimensions ; (b) montrer que u_pol''(0) = 4πG équivaut à g²/4π = Gm²/ħc lorsque le flux est quantifié (P_c = −mE/d²) ; (c) avec la raideur de flux d'ordre n = 2 de Q2, exprimer u_pol''(0) en fonction des seuls paramètres du réseau ; (d) dire ce qui, dans la représentation par rotors du brouillon (𝒰₁ = 4πG U₁, 𝒰₁(p) = p²/2 + p³/3a0 + …, rotor bloqué = ½y², « réponse newtonienne »), est démontré et ce qui est posé dans u_pol''(0) = 4πG.
- **C4** : dire si u_pol''(0) = 4πG est démontrable à partir du hamiltonien, ou à quoi il équivaut.
