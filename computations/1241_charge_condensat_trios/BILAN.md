# 1241 — BILAN : la charge comme condensat des paires de trios (étape 1 du programme BCS)

19 décembre 2026. Mode temps limité : le rapport de V (`V/V_1241.md`) tient lieu d'analyse. E l'a relu et a recontrôlé trois points à la main :
- l'identité E₀ = (π/864)^{1/4}(ε_Λ(ħc)³)^{1/4} ≈ 0,55 meV ;
- la longueur de Compton d'un trio de 3 à 6 meV, de 30 à 60 µm ;
- la distance entre paires dans les galaxies, de 1 à 25 µm.

## Verdicts
| Question | Verdict | Statut |
|---|---|---|
| Q1 Un appariement ou deux | Deux, nécessairement. La source de la loi brise explicitement le U(1). La densité de charge est fixée par Gauss, pas par y. a₀ est universel alors que ρ varie d'un facteur 10⁶. La charge est condensée dans les deux phases. Un hamiltonien « unique » n'est que la somme des deux secteurs, déjà présente dans la v27. | [D] |
| Q2 Côté BEC | Non, pour m_p = 6–12 meV. La borne de Compton (taille ≥ ħ/m_t c) rend le côté BEC impossible au-dessus de ~10⁻²⁶ kg/m³, quelle que soit la liaison. Dans les galaxies, n a³ = 5 à 2×10⁶ (régime unitaire) et les trios sont relativistes. La pression de Pauli vaut 10⁶ à 10¹⁰ fois ρσ², ce qui est la borne de Tremaine–Gunn. Le fond ne serait pas froid. | [D, C] |
| Q3 Cadeaux | Rien de neuf. La raideur du condensat vaut 10⁻⁴⁶ à 10⁻⁴² K_u. σ*² n'est pas dérivé. La répulsion naturelle entre paires dépasse la borne Lyman-α d'un facteur 10²⁰. | [C] |
| Q4 Obstacles | Aucun n'est levé. Le couplage fort du Hubbard attractif donne V = +2t_b, jamais −2t_b. 1233 reste intact. La criticité n'est compatible qu'avec deux canaux. | [D, N] |
| Q5 Synthèse | L'hypothèse est compatible avec la loi seulement sous forme de deux appariements. Elle est incompatible avec les données si l'on garde des trios fermioniques de quelques meV. Trois issues : trios non fermioniques ; trios lourds (≳ 0,02–0,4 eV) liés de façon relativiste ; paire d'environ 1 eV. Dans les trois cas, a_pp < 10⁻²⁵ m exige un mécanisme. | [C] |

## Lecture de E
- Le cœur du résultat est un argument classique : une molécule ne peut pas être plus petite que la longueur de Compton de ses constituants. Avec Tremaine–Gunn, il est robuste et ne dépend pas des détails de la GKR.
- 0,56 meV est l'échelle de l'énergie du vide, pas une énergie de liaison dérivée. La v27 doit le dire.
- **La piste qui reste, la plus fidèle à BCS [I] : Nambu–Jona-Lasinio (1961).** Nambu a transposé BCS à la physique des particules. Le vide y est un condensat de paires de fermions. Le pion est une paire liée très légère, faite de constituants lourds, et protégée par la symétrie chirale SU(2)_L × SU(2)_R ≃ Spin(4), le groupe des six rotors.
  - Cette piste correspond exactement à l'issue (ii) de V : une paire de 6–12 meV faite de trios lourds, avec 99 % de liaison.
  - Le théorème de basse énergie de Weinberg supprime la diffusion entre paires (a ~ m/16πf²). La borne Lyman-α demanderait alors f ≳ 20–40 MeV, au lieu d'un réglage arbitraire.
  - Dans ce schéma, il y a toujours deux étages, mais ils sortent d'un seul hamiltonien : le vide est le condensat chiral, et la charge est le condensat de ses quanta (une « condensation de pions »).
  - Risque principal : la loi exige la criticité exacte, alors qu'un f de plusieurs dizaines de MeV suppose un condensat chiral loin de la criticité. Le gap de la loi devrait donc être un autre canal du même vide.

## Corrections proposées pour la v27, en attente de l'accord de l'auteur
1. « Lecture de paires » : retirer « molécule serrée du côté du condensat de Bose ». Pour des trios de quelques meV, les paires se recouvrent dans les galaxies.
2. « La paire de trios » : 0,56 meV est l'échelle de ε_Λ ; ajouter la borne Lyman-α a_pp < 10⁻²⁵ m.
3. Tableau 5 : ajouter « conditionnel à des trios lourds (≳ 0,1 eV) liés de façon relativiste, ou non fermioniques ».

## Suite proposée
Dossier 1242 « La charge comme condensat de pseudo-Goldstone (Nambu–Jona-Lasinio) ». Il commence par la porte G0 de V :
- 1/(k_F a) ≥ 1 au centre des naines ;
- pression de Pauli négligeable ;
- fond froid à z = 1 100 ;
- a_pp < 10⁻²⁵ m par un mécanisme.

Il doit aussi répondre à la question de la criticité. Référence à vérifier : Nambu & Jona-Lasinio, Phys. Rev. 122, 345 (1961).
