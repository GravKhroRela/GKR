# 1245 — BILAN : la longueur de la paroi comme longueur collective

19 décembre 2026. Mode temps limité : le rapport de V (`V/V_1245.md`) tient lieu d'analyse ; E l'a relu.

## Verdicts
| Question | Verdict | Statut |
|---|---|---|
| Q1 Champ contraint | **Non.** À charge fixée, Gauss fixe 𝐏_c sans λ, et λ ne le multiplie que point par point : aucun terme non local par le potentiel commun. Le seul terme non local vient du vide transverse 𝐏_v (minimisé). Son noyau, −q²(1−t)²sin²θ/(m(θ)+t), est ≤ 0, de degré 0 en k (aucune longueur), et nul pour une paroi plane ou sphérique. **Seul gradient positif :** la cohésion, π²κλ²(1−λ)q²/4πG. L'analogue de London ℓ_c = √(κ/𝒱″) n'apparaît que si la charge se déplace, et il attire. Le lemme de 1243 est trop fort tel qu'écrit : un couplage local peut donner une partie positive en k² par asservissement (ici ∝ κq²). | [D, N] |
| Q2 Deux longueurs | Le type I est confirmé, mais par β < 0 et K_u > 0, pas par le critère de Ginzburg–Landau : κ_GL = ℓ_c/ℓ ≈ 3×10⁻³, avec ℓ_c ≈ 1 kpc à la paroi de la Voie lactée. Avec K_u → 0, la paroi fait au plus 0,4 kpc, ne suit pas 1/H là où le champ domine, et la barrière de Hardy disparaît. | [D, N] |
| Q3 Cohésion et vide | **Non.** Le coefficient dérivé vaut c = (π²/36)λ²(1−λ)(q/a₀)² ≤ 0,04, environ 190 fois sous les 7,4 requis, et nul sur le fond et aux pôles. Par la charge mobile, le gradient est négatif. ε_Λ ne dépend pas de λ dans l'action. Les accords L ≈ ℓ_c et K_u ≈ 100 κu_sat sont des coïncidences. | [D, N, I] |
| Q4 Synthèse | Aucun mécanisme collectif interne à l'action ne fournit K_u : c'est un terme nu, ajusté. | [A] |
| ℓH | Identité : ℓH = (4/3c)√(πGK_u/λ_kh) = 23,52 km/s à tout z. Elle ne contient que K_u [A] et α [P] ; σ* s'élimine. | [D] |

## Lecture de E
- **Premier gradient positif collectif identifié :** la cohésion de la charge donne une raideur de λ positive. Elle est trop faible (≤ 1/190), nulle aux pôles et sur le fond, mais elle existe. Elle corrige le lemme de 1243.
- **Bilan de 1233 à 1246.** Toutes les voies internes à l'action sont fermées, avec des chiffres :
  - microscopiques : rotors, cellules, trios, Nambu, Hubbard ;
  - collectives : champ contraint, London, cohésion ;
  - stabilité : V_∞.
- K_u est un terme nu. Le cahier des charges d'un ingrédient nouveau est précis :
  - raideur positive ;
  - non nulle aux pôles ;
  - présente dans les deux phases ;
  - de grandeur ε_Λ × (0,87 kpc)², soit, de façon équivalente, V_∞ ≈ 6–14 km/s.
- Précédent historique : dans la théorie de Ginzburg–Landau (1950), le coefficient de gradient était un paramètre phénoménologique. Il a été mesuré bien avant que Gor'kov (1959) le dérive de BCS.

## Propositions pour la v27, en attente de l'accord de l'auteur
1. Reformuler le lemme de 1243 : le noyau induit est ≤ 0 à tout k, mais un couplage local peut donner une partie positive en k² (cohésion, ∝ κq²).
2. Paragraphe sur l'interface de type I (β < 0, K_u > 0 ; κ_GL ≈ 3×10⁻³).
3. Identité ℓH = (4/3c)√(πGK_u/λ_kh).
4. K_u comme terme nu [A, borné], avec le cahier des charges.
