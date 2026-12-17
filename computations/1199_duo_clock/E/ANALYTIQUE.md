# 1199 — E : l'horloge du duo

17 décembre 2026. Code : e1199.py ; cellules du noyau (sorties ci-dessous). Six rotors (C⁴)^⊗6, trios 123 | 456, J₀₃ = −J₁₂ = J₂₁ = −J₃₀ = 1.

## Q1 — La charge du duo [D, N]
**Contrôles.** Les 15 appariements engendrent 14 singulets (rang 14) ; un générateur aléatoire de sp(4) collectif les annule à 5e-15 ; la somme des transpositions vaut 3 sur un secteur de dimension 5, (3,3), et −5 sur un secteur de dimension 9, (2,2,1,1). Le spectre joint (Q123, Q456) sur les 14 singulets prend les 9 valeurs (q₁, q₂) ∈ {−1, 0, 1}², avec les multiplicités 2 pour (0,0), (±1,±1) et (±1,∓1), et 1 pour les secteurs mixtes. (+1,+1) a un état dans (3,3) et un dans (2,2,1,1).

**(a)** Σ SWAP et Σ |Ω⟩⟨Ω| sur toutes les paires (S6) sont scalaires sur (3,3) (écart 1e-14) : un hamiltonien invariant sous S6 ne distingue pas les cinq singulets, d'où la non-unicité notée en 1188 [N, confirmé].

**(b)** Hamiltonien de trios indissociables, H = a Σ_intra SWAP + b Σ_intra Ω + c Σ_inter SWAP + d Σ_inter Ω (coefficients aléatoires) : ‖[H, Q123]‖, ‖[H, Q456]‖ ≤ 3e-14 [N]. **Raison [D]** : Q123 est une fonction du cycle C du trio 1 ; tout terme invariant sous les permutations internes de chaque trio (intra, inter, et tout couplage passant par des opérateurs symétriques du trio) commute avec C, donc avec Q123. H est réel : sur 2 000 tirages, |E(+,+) − E(−,−)| ≤ 1,4e-14. **La particule et l'antiparticule ont la même masse**, comme il le faut.
- État fondamental sur 2 000 tirages : (0,0) dans 60 % des cas ; le quadruplet {(±1,±1), (±1,∓1)} dans 35 % ; les secteurs mixtes dans 5 %. Avec des réflexions séparées dans chaque trio, le duo chargé (+1,+1) est dégénéré avec le duo neutre (+1,−1).
- **Couplage des circulations** η Q123 Q456 (réel, invariant sous la réflexion simultanée des deux trios ; c'est une combinaison de produits de 3-cycles des deux trios, donc un invariant de Spin(5) et des permutations internes) : avec η < 0, quand le fondamental est chargé, c'est exactement le doublet (+1,+1) / (−1,−1) (894 tirages sur 2 000), séparé des duos neutres. **Le duo est chargé si les circulations de ses deux trios sont verrouillées dans le même sens.**
- Un terme chiral i(C − C†) sépare (+,+) de (−,−) (−3,74 contre −1,66 dans l'exemple) : il donnerait des masses différentes à la particule et à l'antiparticule. Il est à exclure.

**(c) U(1) ou Z3 [D].** Pour un trio, C a les valeurs propres ω^q, q ∈ {−1, 0, 1}, et Q123 = (2/√3) sin(2πq/3) = q. Le nombre q d'un trio est donc conservé dès que le Z3 de ce trio l'est. Si chaque trio n'est couplé au reste que par des opérateurs symétriques sous ses propres permutations (Z3 local), chaque q est conservé exactement. La charge totale Σ(q₁ + q₂) est alors un entier conservé et additif sur les trios et sur les duos : c'est un U(1). La non-additivité de 1188 vaut sur les rotors, pas sur les trios. Si seul un Z3 global (cycle simultané de tous les trios) est respecté, la charge n'est conservée que modulo 3, et un terme de type Ψ³ (trois quanta chargés ↔ neutres) devient permis. Ce terme romprait la charge de Noether de l'horloge.

## Q2 — Où est l'aiguille [D]
- Les états (q₁, q₂) sont des états propres de H et de Q : ils sont stationnaires. La « circulation » interne d'un trio est une étiquette fixe, comme un moment cinétique, et non une rotation dans le temps.
- Ce qui tourne dans le temps est la phase du condensat ⟨Ψ⟩. Elle est conjuguée à la charge et tourne au rythme que fixe l'énergie au repos. C'est elle que L_TΨ compare au rythme de l'horloge. **L'aiguille est la phase de Ψ. Le sens de circulation des trios ne fait que donner la charge**, c'est-à-dire ce qui rend Ψ complexe et sa phase significative : un duo neutre n'a pas de charge, et un condensat de duos neutres est le « Ψ réel » exclu par 751.
- **Correction de l'image du message précédent** : « le sens de rotation est l'aiguille » est inexact. Le sens de circulation est la charge, et l'aiguille est la phase collective. L'horloge maîtresse reste τ, hors du rotor.
- **Chute libre [D, N]** : les générateurs collectifs de sp(4) annulent les singulets (5e-15) et commutent avec les invariants de permutation (SWAP, Ω, produits de cycles). Sous un champ interne uniforme (identité + sp(4) collectif), le duo chargé ne reçoit qu'un décalage universel, avec ou sans les termes de (b).

## Q3 — Une masse de 1–2 eV par duo [Ca]

| Contrainte | Valeur | À 1–2 eV | Tient encore ? |
|---|---|---|---|
| Lyman-α (bas) | ≳ 2e-20 eV | permis | oui |
| Dégénérescence aux lentilles (v26) | ≲ 3,4–4,5 eV | permis | seulement si la charge porte la loi : sans objet |
| Voie de Bose (v26) | ≲ 1,8 eV | 2 eV juste au-dessus | idem : sans objet |
| Convergence par évaporation (1111, 1170) | 6–12 meV (κ = 0,1) | exclu | sans objet : la charge n'a plus à rejoindre la loi |
| Tremaine–Gunn | aucune pour un boson | permis | oui ; un trio libre (fermion) exigerait ≳ 0,13–0,41 keV : les trios ne doivent jamais être libres |
| Paires compactes (1188) | m ≳ 0,17–1,2 eV | **satisfait** | oui |
| Production de type Affleck–Dine | n/s indépendant de m ⇒ M_UV ∝ m^(−2/3) | **M_UV ≈ 2,1–4,3 M_Pl (1 eV), 1,3–2,7 M_Pl (2 eV)**, contre 40–130 dans la fenêtre du meV | **favorisé** |
| Cohésion comme diffusion | σ/m ≈ 1,5e15 (1 eV), 4,8e16 cm²/g (2 eV) ; libre parcours 9e8 cm et 3e7 cm à 0,4 GeV/cm³ | charge fluide | **tension** : un contact propre à la charge est exclu par la chute libre stricte (1195) ; la cohésion doit porter sur les rotors du vide, pas sur la charge |
| Occupation (1196) | ≥ 140 (SPARC), 0,09–0,36 à R500 d'X-COP | condensat dans les galaxies, gaz classique en périphérie d'amas | sans contrainte |

**C3 : 1–2 eV par duo est permis, et favorisé par la production primordiale.** La seule tension concerne la cohésion, si elle agit sur la charge.

## Q4 — Rotors du vide et rotors de la charge [I]
- Échelle d'énergie du vide polarisé : a*²/4πG = ρ_Λc²/36 ≈ 95 eV/cm³ (avec N = Λc⁴/a*² = 72 = 2 × 36). Densité moyenne de duos à 2 eV : ~650 /cm³ dans le fond, ~2e8 /cm³ au voisinage solaire.
- Si les rotors du vide étaient des objets de l'ordre de l'eV, il y en aurait au plus ~100 /cm³ d'actifs, bien moins que les rotors liés dans les duos d'une galaxie. Ils devraient donc porter bien moins que l'eV chacun (rotors du vide « sans énergie en champ nul », article l. 78) : **même espèce possible seulement si l'énergie au repos du duo est une énergie de liaison propre aux rotors liés** ; sinon, deux populations.
- Exigences nouvelles de l'image : un couplage des circulations entre les deux trios (η < 0) ; aucun terme chiral ; trios jamais libres ; Z3 local par trio, c'est-à-dire des couplages extérieurs aveugles à l'état interne (gravité, densité).

## Verdict E
- **C1 : OUI [D, N]**, sous condition : la charge du duo est un entier conservé et additif sur les trios et les duos si chaque trio n'est couplé au reste que par des opérateurs symétriques sous ses propres permutations. Sinon elle n'est conservée que modulo 3.
- **C2 : OUI, avec correction de l'image** : l'aiguille est la phase de Ψ, et la circulation des trios est la charge. La chute libre est exacte. Particule et antiparticule ont la même masse si H est réel ; un couplage des circulations sélectionne le duo chargé.
- **C3** : 1–2 eV permis, favorisé par la production ; tension avec une cohésion agissant sur la charge.
- **C4** : exigences listées en Q4 ; rien de conclu au-delà.

## Ce que le dossier ne doit pas affirmer
1. Que le couplage des circulations η Q123 Q456 est dérivé : il est posé, et réalisable par des produits de 3-cycles.
2. Que le Z3 local est démontré par la dynamique : c'est une condition sur les couplages.
3. Que les rotors du vide et ceux de la charge sont la même espèce (ou deux espèces).
4. Que 1–2 eV est fixé par les données : c'est permis et favorisé par un seul argument (la production).
5. Que la circulation interne « tourne dans le temps ».
