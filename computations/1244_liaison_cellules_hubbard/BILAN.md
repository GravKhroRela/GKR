# 1244 — BILAN : la liaison entre cellules (modèle de Hubbard des trios de l'auteur)

19 décembre 2026. Mode temps limité : le rapport de V (`V/V_1244.md`) tient lieu d'analyse ; E l'a relu.

Données fournies par l'auteur :
- la note « D'où vient le terme cubique de la loi de Milgrom ? » ;
- le hamiltonien complet de la cellule à six rotors, en texte et en LaTeX (`V/H_cell_auteur.*`).

## Verdicts
| Question | Verdict | Statut |
|---|---|---|
| Q0 Recontrôle | **Le hamiltonien de l'auteur est exact.** Les deux écritures (cycles et charges) coïncident à 4×10⁻¹⁶ près. Tous les nombres de la note sont reproduits : J_c/5, 31/15 J_c, K = 0,618448103 t²/J_c, 37 niveaux à partir de 1,816422204 J_c, borne 1271/1800 respectée. Deux conventions sont implicites : 37 niveaux supposent les trios A antisymétrisés (des fermions), et 31/15 suppose que la constante 9/2 + 1/45 suit la paire séparée. H_c seul ne fixe pas les énergies de A seul et de B seul. Avec le coût de repos, l'état le plus bas est la paire neutre, pas le singulet m. | [D, N] |
| Q1 Dictionnaire | « λ = fraction de paires liées » ne tient qu'en comptant les paires une à une, avec un lien posé entre paire liée et couche active. En comptant les cellules, la criticité de la loi l'exclut (sauf t/J_c ≤ 3×10⁻³). « Bloqué = paire rompue » contredit la charge condensée dans les deux phases. | [D, P] |
| Q2 Verrous | **Résultat de forme.** Une étiquette à deux états portée par des constituants mobiles a exactement la raideur de Fubini–Study de la v27 : K_u = π²ħ²n/4M = (π²/2) n t_cm a², sans s'annuler quand λ → 0. Les verrous 1 à 3 sont levés en forme. Le superéchange, lui, est antiferro (il favorise l'alternance) et ne donne pas cette raideur. Le verrou 4 reste fermé : si les porteurs sont la charge, la raideur vaut 10⁻⁴⁴ à 10⁻⁴⁸ K_u ; si ce sont des constituants du vide, il faut une maille de 3×10⁻²⁸ m et des phases liée et séparée dégénérées à 10⁻⁹⁹ près. | [D, N, C] |
| Q3 σ*, Π₀, K_u | **Aucun gain.** σ*² comme liaison par unité de masse demande de se placer près du seuil, ce que rien n'impose. Π₀ ne peut pas venir des occupations, qui ne dépendent pas de z. K = E_cond ξ² est une identité. Une même espèce ne peut porter à la fois σ* et K_u. Il reste au moins deux paramètres libres. | [D, N] |
| Q4 G | K_u G/c⁴ = (9/16π) λ_kh (ℓH/c)² = 3,3×10⁻¹⁵, avec λ_kh ≈ 3×10⁻⁶ et (ℓH/c)² ≈ 6×10⁻⁹. Un même τ/a donnerait un nombre d'ordre un : **échec franc**. Le terme induit par l'échange a le signe d'une polarisation et vaut environ 10⁻¹⁴ ; la criticité n'est pas touchée. | [D, N] |
| Q5 Risques | ℓ comme taille de paire serait un second réglage. Le gaz de paires se regroupe en amas 20A+20B. La v27 n'impose aucune règle de séparation. Les bornes de Pauli et de Tremaine–Gunn sont inchangées. | [C] |

## Lecture de E
- **Acquis.** Le hamiltonien de cellule de l'auteur est confirmé dans tous ses nombres. Et la *forme* exacte de 𝓛_u (raideur de Fubini–Study, finie au pôle) s'explique microscopiquement par la mobilité. C'est le premier mécanisme qui lève les verrous 1 à 3 de 1243.
- **Le nombre irréductible.** Le rapport de 10⁻¹⁵ se décompose en deux petits nombres déjà présents dans la v27 : λ_kh (≈ α, de l'ordre de 3×10⁻⁶) et (ℓH/c)² ≈ 6×10⁻⁹, soit ℓ ≈ 8×10⁻⁵ c/H. Toute raideur du vide de type c⁴/G donnerait une paroi à l'échelle de Hubble. Le vrai mystère n'est pas la valeur de K_u, mais **pourquoi la paroi mesure environ un dix-millième de la longueur de Hubble**.
- **Ma proposition de dictionnaire est réfutée.** Je ne l'avais proposé qu'à titre d'hypothèse [I].

## Propositions pour la v27, en attente de l'accord de l'auteur
1. Annexe « La paire de trios » : donner H_c (forme en charges) et les nombres recontrôlés, en précisant les conventions (antisymétrisation, constante suivant la paire séparée).
2. « Géométrie du champ d'état » (i) : la raideur de Fubini–Study est l'énergie cinétique d'une étiquette portée par des constituants mobiles, K_u = π²ħ²n/4M. Pour la charge, elle est trop faible de 10⁴⁴ ; pour un milieu du vide, elle exige un réglage.
3. « Origines » : K_u G/c⁴ = (9/16π)λ_kh(ℓH/c)² ≈ 3×10⁻¹⁵ ; une origine commune avec 1/G donnerait un nombre d'ordre un.
4. Ne pas écrire « λ = fraction de paires liées ».

## Suites possibles, au choix de l'auteur
- **1245 (proposé par V).** Diagonalisation exacte de 2×2 et 2×2×2 cellules avec H_c, pour chercher une symétrie qui rendrait dégénérées la phase liée et la phase séparée. C'est le seul verrou entre la forme acquise et la grandeur. Il faut demander à l'auteur l'échelle de J_c et de a.
- **Arrêt de la dérivation de K_u.** Garder K_u [A] avec la phrase honnête de 1243, et chercher plutôt ce qui fixe ℓ ≈ 10⁻⁴ c/H.

## Addendum (19 déc., soir) : l'annexe de l'auteur « Échelle d'échange » (J1–J8)
- L'auteur montre que le transport de la charge est exactement indépendant de J_c (∂(PHP)/∂J_c = 0). J_c ne se mesure que par un spectre interne (J3–J4 : J_c = 5(Ē_O − Ē_Q)), que l'action de la v27 ne spécifie pas.
- La saturation fixe le produit n_act J_c = 20B²/(27C) = 4,074×10⁻¹⁰ J/m³, soit **(20/27) ε_Λ** (recalculé : ε_Λ = B²/4πG = 5,50×10⁻¹⁰ J/m³). La densité d'énergie d'échange de la cellule est celle du vide [D, sous l'hypothèse du raccord à la saturation].
- Avec ses échelles (J_c ≈ 1,5–3,1 meV, J8), on obtient une maille a = (J_c/n_act J_c)^{1/3} ≈ 84–107 µm. La raideur cinétique (π²/2) x J_c/a donne alors K ≈ 1,4–5,8×10⁻¹⁸ J/m, soit **K/K_u ≈ 10⁻⁴⁷**, et une longueur de paroi microscopique √(K/Π₀) ≈ 2–4 cm [N, calcul E].
- Cela confirme le résultat de 1244 aux échelles de l'auteur, et rend inutile la voie 1245 « constituants du vide », qui exigeait une maille de 10⁻²⁸ m.
- La raideur requise s'écrit K_u = ε_Λ L² avec L ≈ 0,87 kpc. C'est la piste κε_Λ déjà examinée (et jugée sans coefficient dérivé) en 1233.
