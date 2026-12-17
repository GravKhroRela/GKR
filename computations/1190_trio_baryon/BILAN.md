# 1190 — BILAN : le trio de rotors comme baryon

17 décembre 2026. Question de l'auteur : « un minimum d'énergie à l'intérieur d'un trio rappelle le baryon » — que peut-on en tirer ? Analytique d'abord, contrôles numériques (trio 64 états, sextet 4096 états). E : E/ANALYTIQUE.md. V : V/V_1190.md (code propre ; V n'a pas lu E ; V n'a pas pu lire 1187, 1188 ni la revue « Cellule et transport »). Statuts : [D] démontré, [C] calculé et revérifié, [N] numérique, [P] posé, [I] interprétation, [O] ouvert.

**Verdict (critères à la lettre) : « structure baryonique établie » — au sens d'un supermultiplet de Wigner, pas d'une dynamique baryonique. Aucune conséquence galactique.**

## Corrections de V
- **Q = 0 ne suffit pas.** Dans le sextet, le sous-espace Q123 = Q456 = 0 des singulets Sp(4) a la dimension 2 : n₀ (somme non signée des appariements, diagramme (3,3)), dont les trios sont dans le 20, et n₀ˢ (somme signée), dont les trios sont dans l'antisymétrique 4̄. Il faut nommer le diagramme (3,3).
- **Le dictionnaire de 1187 ne vaut que dans le sextet (3,3).** Pour un trio isolé, l'analogue fidèle du Casimir de couleur est J(3 − K) (0 / 3 / 6 sur symétrique / mixte / antisymétrique) ; 3Q² vaut 0 sur l'antisymétrique au lieu de 6. (E l'avait noté aussi.)
- **Le terme qui sépare N et Δ casse la protection de n₀** (point nouveau, voir Q4(c)).
- **Statistique** : « trio = fermion » n'est vrai que dans la réalisation fermionique (1188 : signe [D], lecture [C]) ; avec des rotors discernables, la statistique n'est pas fixée.
- Le symbole Δ sert à la fois à la résonance et au paramètre de couche de H_Δ : à renommer (nous écrivons ici « Δ(1232) » pour la résonance quand il y a ambiguïté).

## Q1 — contenu d'un trio [D, C]
- 64 = Sym³(4) ⊕ 2 × (2,1) ⊕ Λ³(4) = 20 + 2×20′ + 4̄.
- **Sym³ = 20 = (½,½) ⊕ (3/2,3/2)** : le contenu spin–isospin du nucléon et du Δ(1232). Irréductible sous Sp(4) (Casimir 21/2). (2,1) = 16 + 4 ; Λ³ = 4.
- Ω = J = τx⊗iσy : singulet de spin, triplet d'isospin (I_z = 0).
- **Trio 123 de n₀** : matrice densité exactement P₂₀/20 (E et V). Poids 1/5 (N) et 4/5 (Δ) : simples rapports de dimension. n₀ : spin total 0, ⟨I²⟩ = 8,4 (pas un singulet d'isospin ; = 9/25 D10 + 16/25 D30 de 1187).
- **C1 : OUI.** Réserve : les étiquettes N/Δ utilisent SU(2)_τ, qui n'est pas une symétrie des rotors (seul τz ∈ so(5)).

## Q2 — minimum d'énergie dans un trio [D, C]
| Hamiltonien | Fondamental (trio isolé) |
|---|---|
| 3JQ² (recueil) | 20 ⊕ 4̄ dégénérés (24 états) |
| −JK, J > 0 | 20 seul |
| Σ_paires (U0P⁰ + U2P²), U0, U2 > 0 (échange Sp(4) à deux corps, C44) | 20 seul |
| −Casimir Sp(4) | 20 |
| +Casimir Sp(4) | les quartets (4 ⊕ 4 ⊕ 4̄) |
| champ uniforme ΣH_Δ | 8 états (4 dans le 20, 4 mixtes), I_z = 3/2 |
- Dans le sextet (3,3), l'énergie de cycle sélectionne « trios dans le 20 » ; n₀ est le fondamental unique de −J(K123 + K456) + g·C2_tot (V, numérique).
- **C2 : OUI si les signes du recueil sont ceux-là (J > 0, ou U0, U2 > 0) ; NON avec J < 0 et un Casimir positif ; 3JQ² seul ne suffit pas pour un trio isolé.** La sélection du 20 par −JK est générique (trois copies de n'importe quel espace), pas spécifiquement baryonique.

## Q2(b) — séparer N et Δ [D]
- **Obstruction** : tout opérateur invariant sous Sp(4) (commutant de dimension 14) est scalaire sur le 20 : m_N = m_Δ exactement pour tout terme invariant sous Spin(5).
- **Pas d'obstruction dans l'algèbre élargie** : so(5) collectif + S3 engendrent End(20) ; ce qui commute avec spin × isospin est span{P_N, P_Δ}. Le f(S) de 1187 n'y est pas un obstacle, car dans le 20 I = S.
- **Terme minimal** : J_s S² (équivalent à un couplage spin–spin c Σσ_i·σ_j, J_s = 2c) ; Δ − N = 3J_s, Δ au-dessus pour J_s > 0. Il brise Sp(4) en SU(2) × U(1) et n'est pas dans le recueil.
- Rapports reproduits par construction (théorie des groupes, pas prédictions) : μ_p/μ_n = −3/2, ⟨ΣS_i·S_j⟩ = ∓3/4.
- **C3 : OUI dans l'algèbre ; terme nommé, mais il brise Spin(5).**

## Q3 — confinement [D pour la structure, O pour la GKR]
- **Une jauge Z₂ confine des composites pairs, pas des trios.** Un confinement de trios demanderait un centre Z₃ ; Q est un Z₃, mais c'est une étiquette globale de permutation, pas un flux de jauge.
- Avec de la matière fondamentale, la corde casse ; pour une matière scalaire, phases de Higgs et confinée sont reliées continûment (Fradkin & Shenker, Phys. Rev. D 19, 3682 (1979)) ; Wegner, J. Math. Phys. 12, 2259 (1971) ; Kogut, Rev. Mod. Phys. 51, 659 (1979) (références vérifiées par V).
- Données manquantes : groupe de jauge effectif et charges, loi de Gauss sans site vide, dimension, rapports de couplage avec le flux π, gap de la matière, position dans le diagramme de Fradkin–Shenker.

## Q4 — ce qu'on en tire [I, O]
- (a) Sélection du neutre : dynamique dans le sextet (3,3) avec J > 0 ; conditionnelle au choix (3,3), lui-même non imposé (1187).
- (b) Statistique : dans la réalisation fermionique, le trio est un fermion et la paire de trios un boson (1188). Si les porteurs de masse étaient des trios fermioniques légers, Tremaine–Gunn les exclurait ; le parallèle pousse vers des porteurs bosoniques faits de paires — et une jauge Z₂ confine précisément des paires [I].
- (c) **Q4(c) et tension centrale [D, N].** Le champ uniforme commute avec toute fonction des permutations et tout terme invariant sous Sp(4) : ces termes laissent exactement inchangés les écarts du secteur neutre (condition satisfaite). Mais **J_s S², le seul terme qui place Δ au-dessus de N, ne commute pas avec le champ** : il change les écarts (0,0097 au lieu de 0,0060 pour J_s = 0,01) et détruit la protection de n₀ (recouvrement 0,75, ⟨C2⟩ = 3,1 pour J_s = 1). **Un « baryon » GKR avec un vrai écart N–Δ est incompatible avec la protection des états neutres sur laquelle repose la loi.**
- (d) Aucune conséquence galactique.

## Lecture
Le parallèle avec le baryon est exact comme comptage (supermultiplet de Wigner N ⊕ Δ, trio « incolore » = trio symétrique dans le sextet (3,3)) et comme sélection par un échange de permutation de bon signe. Il s'arrête à la dynamique : séparer N et Δ exige de briser Spin(5), ce qui casse la protection des états neutres ; et le Z₂ de « Cellule et transport » ne confine pas de trios. Ce qu'on en tire d'utile : la forme attendue des porteurs de la charge est **des paires (bosons)**, et le Z₂ est le bon type de jauge pour les lier — piste à examiner dans un dossier sur la phase du champ Z₂ des cellules.

## Ce que le dossier ne doit pas affirmer
- Que Q = 0 suffit à mettre les trios dans le 20 (il faut le diagramme (3,3)).
- Que 3JQ² sélectionne le 20 pour un trio isolé, ou que 3Q² est le Casimir de couleur d'un trio isolé.
- Que les trios de n₀ « sont » des nucléons ou des Δ, ou que l'isospin est une symétrie des rotors.
- Qu'un terme invariant sous Spin(5) sépare N et Δ ; que J_s S² appartient à la famille des rotors au sens de la symétrie.
- Que Δ − N = 3J_s ou μ_p/μ_n = −3/2 sont des prédictions.
- Qu'il existe un confinement de trios dans la GKR.
- Que les trios ont une statistique fermionique hors de la réalisation fermionique.
- Que la sélection du 20 par −JK est spécifiquement baryonique.
- Toute conséquence galactique.
