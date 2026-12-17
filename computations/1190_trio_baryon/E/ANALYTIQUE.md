# 1190 — E : le trio de rotors comme baryon

Contrôles numériques : deux runs (trio 64 états ; sextet 4096 états), Hermitien so(5) normalisé à un Casimir de site 5/2.

## Q1 — Contenu d'un trio [D, N]
- Sous S3 × U(4) (Schur–Weyl) : 64 = Sym³(4) ⊕ 2 × (2,1) ⊕ Λ³(4) = 20 + 2×20 + 4.
- Sous spin × isospin (4 = (½,½), lecture de Wigner) :
  - **Sym³ = 20 = (½,½) ⊕ (3/2,3/2)** : exactement le contenu spin–isospin du nucléon (4 états) et du Δ (16 états) du modèle des quarks [D, N] ;
  - (2,1) : (½,½) ⊕ (½,3/2) ⊕ (3/2,½) ;
  - Λ³ = 4 = (½,½).
- Sous Sp(4) ≅ Spin(5) : Sym³(4) est irréductible (20, Casimir 21/2) ; (2,1) = 16 (15/2) + 4 (5/2) ; Λ³ = 4 (5/2) [D, N].
- **État neutre du sextet n₀** (singulet de Spin(5), Q123 = Q456 = 0) : la matrice densité réduite du trio 123 est entièrement dans Sym³ (trace 1,0000000000), avec les poids (½,½) = 1/5 et (3/2,3/2) = 4/5 [N]. Raison [D] : n₀ restreint à Sym³ ⊗ Sym³ est l'unique singulet Sp(4) de 20 ⊗ 20, donc la matrice réduite vaut I₂₀/20 (états maximalement intriqués). Les poids 1/5 et 4/5 sont donc les rapports de dimension 4/20 et 16/20 : ils n'ont pas de contenu dynamique.
- Lecture : **n₀ = deux trios « baryoniques » (contenu N ⊕ Δ) couplés en un singulet de spin 0**. Avec le dictionnaire de 1187 (Q = 0 ⇔ ε₁₂₃ε₄₅₆, deux baryons incolores), le parallèle est complet au niveau du comptage : comme chez les quarks, « trio incolore » ⇔ « trio symétrique en spin–isospin ».

**C1 : OUI.**

## Q2 — Le minimum d'énergie dans un trio [D, N]
| Hamiltonien | Fondamental sur le trio seul | Commentaire |
|---|---|---|
| Énergie de cycle 3JQ² (recueil, A31) | Q = 0 : **20 ⊕ 4** (24 états), écart 3J | Le 3-cycle vaut 1 sur le symétrique **et** sur l'antisymétrique. |
| −JK (somme des transpositions) | **20 seul**, écart 3J | K = +3, 0, −3 sur (3), (2,1), (1,1,1). Non écrit dans le recueil (1187 §3.4). |
| +U·Casimir Sp(4) collectif | 4 ⊕ 4 (5/2), dégénéré | Favorise les petites représentations : l'inverse du baryon. |
| −U·Casimir Sp(4) | 20 (21/2) | Signe « ferromagnétique ». |
| Champ uniforme ΣH_Δ, y = 0 | I_z = 3/2, 8 états (Δ⁺⁺ et des états mixtes) | Zeeman d'isospin : sélectionne le mauvais état. |

- **Dans le cadre du sextet (3,3)** : (3,3)↓S3×S3 = (3)⊗(3) ⊕ (2,1)⊗(2,1) ne contient pas l'antisymétrique d'un trio. L'énergie de cycle du recueil y sélectionne donc exactement « trio dans le 20 » [D]. Le dictionnaire de 1187 (1 − Q² = projecteur « trio incolore ») n'est exact que dans ce cadre : pour un trio isolé, Q = 0 contient aussi l'antisymétrique, qui correspond chez les quarks à un trio de couleur décuplet, pas à un singulet (le Casimir de couleur vaut 6 sur le décuplet, 3Q² y vaut 0).

**C2 : OUI dans le cadre du sextet (3,3) avec l'énergie de cycle du recueil ; PARTIEL pour un trio isolé (il faut −JK ou −U·Casimir, absents du recueil).**

## Q2(b) — Séparer le nucléon et le Δ [D]
- **Tout opérateur invariant sous so(5) est constant sur le 20** (le 20 est irréductible sous Sp(4)) : N et Δ y sont dégénérés.
- Mais l'algèbre associative engendrée par so(5) collectif, restreinte au 20, est End(20) entière (Burnside). Les opérateurs qui commutent avec spin × isospin y sont c_N P_N + c_Δ P_Δ : **deux constantes libres**.
- Le théorème f(S) de 1187 ne fait plus obstacle : dans le 20, I = S (verrouillage spin–isospin), donc une fonction de S suffit à séparer N (S = ½) de Δ (S = 3/2). L'obstruction des dibaryons (D01 = D21, D10 = D30) venait d'états de même S et d'I différents ; elle n'existe pas pour les baryons.
- **Terme minimal** : un couplage spin–spin entre les rotors du trio, H_ss = c Σ_{i<j} σ_i·σ_j (σ = I⊗σ, générateurs de spin ⊂ so(5)) : −3c sur N, +3c sur Δ, **écart Δ − N = 6c** ; Δ au-dessus si c > 0 [D, N]. C'est l'analogue de l'interaction hyperfine du modèle des quarks. Il brise so(5) (il n'est pas so(5)-invariant) mais reste dans l'algèbre engendrée.

**C3 : OUI, terme minimal nommé (couplage spin–spin entre rotors d'un trio, non so(5)-invariant, absent du recueil à notre connaissance).**

## Q3 — Le confinement [D pour la structure, O pour la GKR]
- **Un champ de jauge Z₂ confine des paires, pas des trios.** Dans une théorie de jauge à centre Z_N, les états liés neutres sont ceux de charge totale nulle modulo N. Avec Z₂ (modèle « Cellule et transport »), ce sont des **paires** (« mésons »). Les baryons de la QCD existent parce que le centre de SU(3) est Z₃ : trois charges fondamentales font un neutre.
- Pour confiner des trios, il faudrait un centre Z₃. La charge de cycle Q de la GKR est bien un Z₃, mais c'est la transformée de Fourier des **permutations** des constituants (1187), pas une charge de jauge. Un champ de jauge Z₃ couplé à Q serait un ingrédient nouveau [O].
- Phases : jauge Z₂ pure en 3+1, transition du premier ordre entre phase déconfinée (couplage faible) et confinée (couplage fort) ; avec de la matière, la corde casse (création de paires) et la loi d'aire du lacet de Wilson devient une loi de périmètre ; pour une matière scalaire, Fradkin–Shenker montrent que phases de Higgs et confinée peuvent être continûment reliées [références à vérifier par V].
- **Données manquantes** pour conclure sur la GKR : la dynamique propre du champ Z₂ de la note (terme de plaquette et terme « électrique »), leur rapport, et l'échelle de maille ℓ.

## Q4 — Ce qu'on peut en tirer [I, O]
- (a) **Sélection du neutre** : dans le cadre du sextet, l'énergie de cycle (J > 0) sélectionne déjà les trios « incolores » ; c'est une raison dynamique, mais conditionnelle au choix (3,3), lui-même non imposé (1187).
- (b) **Statistique** : le trio est un fermion (centre de Spin(5) = (−1)^N, 1188), comme un baryon. Des trios porteurs de la masse de la charge seraient exclus par Tremaine–Gunn au meV. Le parallèle baryonique pousse donc vers des porteurs **bosoniques composés de paires** : la paire de trios (sextet, « dibaryon ») ou des paires liées par le Z₂, qui confine précisément des paires. C'est cohérent avec 1188 et avec la suite 2 de la revue « Cellule et transport ».
- (c) **Condition Q4(c)** : un terme de confinement qui n'agit que sur les variables de transfert de charge (H_c dans H = H_c ⊗ I + I ⊗ H_n, R71) ne touche pas le spectre des couches Δ. Compatible, sous réserve de R71 [conditionnel].
- (d) **Observable** : aucune conséquence galactique. Les nombres obtenus (1/5, 4/5, 6c) sont de la théorie des groupes ou dépendent d'une constante libre.

## Verdict E
- C1 OUI, C2 OUI (cadre du sextet) / PARTIEL (trio isolé), C3 OUI (terme minimal nommé), C4 : le confinement Z₂ est compatible avec Q4(c) mais **ne fabrique pas de trios** ; il fabrique des paires.
- **Structure baryonique établie au niveau du comptage et de la sélection par l'énergie de cycle** ; la séparation N–Δ demande un terme spin–spin nouveau ; le confinement de trios demanderait une jauge Z₃ nouvelle. Aucune conséquence galactique.
- Ce que l'on peut « en sortir » de plus utile : le parallèle désigne la bonne forme des porteurs de la charge — des **paires** (bosons), pas des trios (fermions) — et le Z₂ de la note « Cellule et transport » est exactement le bon type de jauge pour lier des paires.
