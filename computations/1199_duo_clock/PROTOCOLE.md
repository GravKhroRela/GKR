# 1199 — PROTOCOLE : l'horloge du duo

Écrit le 17 décembre 2026, avant tout calcul. Idée de l'auteur : les six rotors seraient un duo de charges temporelles d'environ 1 eV chacune ; « si c'est la charge temporelle, l'horloge est-elle dans le rotor ? ». Acquis : 1188 (Ω = J, so(5) = usp(4, J) ; singulets Spin(5) de six sites, secteur (3,3) de dimension 5 ; charges de cycle Q123 = (C − C†)/(i√3), C = P12P23, et Q456 ; seule la paire (+1,+1) ou (−1,−1) porte une charge nette ; « Q123 n'est ni additive ni unique ») ; 1196 (le porteur doit être un boson) ; v26 (la charge est la charge de Noether de τ → τ + cte ; L_TΨ verrouille la phase de Ψ sur l'horloge ; production de type Affleck–Dine). Statuts : [D], [C], [Ca], [N], [P], [I], [O].

## Cadre
Six rotors à quatre états, (C⁴)^⊗6 ; trios 123 | 456 ; J₀₃ = −J₁₂ = J₂₁ = −J₃₀ = 1. Invariants à deux corps : l'échange SWAP_ij et le projecteur singulet |Ω⟩⟨Ω|_ij. Charge du duo : Q = Q123 + Q456.

## Questions
- **Q1 (D, N) — La charge du duo est-elle conservée, et par quoi ?**
  (a) Tout hamiltonien invariant sous S6 et Spin(5) est-il scalaire sur le secteur (3,3) des singulets (les cinq singulets dégénérés) ?
  (b) Avec un hamiltonien de trios indissociables (termes intra-trio et inter-trios, invariants sous (Z3 × Z3) ⋊ Z2) : [H, Q123] = [H, Q456] = 0 ? La dégénérescence est-elle levée ? (+1,+1) et (−1,−1) restent-ils dégénérés quand H est réel ? Que fait un terme chiral i(C − C†) ?
  (c) Plusieurs duos : la charge totale est-elle conservée comme un entier (U(1)) ou seulement modulo 3 ? Sous quelle condition sur les couplages entre trios et duos ? Quel terme de type Ψ³ serait permis sinon ?
- **Q2 (D) — Où est l'aiguille ?** L'état (+1,+1) est-il stationnaire ? Ce qui tourne dans le temps est-il la circulation interne ou la phase du condensat ⟨Ψ⟩ ? Ce que L_TΨ verrouille. Chute libre : (+1,+1) ne reçoit-il qu'un décalage universel sous un champ interne uniforme (identité + sp(4) collectif), y compris avec les termes de (b) ?
- **Q3 (Ca) — Une masse de 1–2 eV par duo.** Recenser les contraintes de masse de la v26 et des dossiers (1074, 1075, 1111, 1170, 1188, 1196) ; dire lesquelles tiennent encore quand la charge tombe librement et que les rotors portent la loi. Chiffrer : section efficace de cohésion σ/m ≃ 1,5e15 (mc²/1 eV)⁵ cm²/g (κ = 0,1 kpc², si elle décrit la diffusion) ; échelle M_UV de la production primordiale (n/s indépendant de m) ; borne des lentilles ; nombre d'occupation dans les galaxies et les amas (1196).
- **Q4 (I) — Rotors du vide et rotors de la charge.** Ce que l'algèbre et l'énergétique déjà établies (1187, 1188 §8, article) imposent si les rotors de la charge et ceux du vide sont la même espèce ; ordres de grandeur seulement.

## Critères (fixés maintenant)
- **C1** : OUI si une condition précise (symétrie des couplages) rend la charge du duo conservée comme un entier et additive sur les duos ; dire laquelle.
- **C2** : OUI si l'aiguille et la chute libre sont établies sans contradiction avec la v26 ; dire ce qu'il faut corriger dans l'image « le sens de rotation est l'aiguille ».
- **C3** : dire si 1–2 eV par duo est exclu, permis ou favorisé, contrainte par contrainte.
- **C4** : dire ce que l'image exige de neuf (Q4), sans conclure au-delà des ordres de grandeur.

## V
Agent indépendant, code propre ; ne lit jamais E/.
