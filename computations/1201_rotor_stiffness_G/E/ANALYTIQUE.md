# 1201 — E : peut-on démontrer g²/4π = Gm²/ħc à partir du hamiltonien des six rotors ?

18 décembre 2026. Calcul analytique ; une cellule numérique pour les ordres de grandeur (sorties ci-dessous).

## Q1 — Analyse dimensionnelle [D]
- Le hamiltonien R57 n'a que les paramètres (M, t, d, ħ, c). Avec ces cinq grandeurs, deux combinaisons sans dimension indépendantes : M/t et M d/ħc (la contrainte 2td = ħc les lie : M d/ħc = M/2t). Tout nombre sans dimension calculé à partir de H (constante de couplage, rapport de raideurs) est une fonction f(M/t) et des nombres purs du réseau (théorème de Vaschy–Buckingham).
- La condition à démontrer, g²/4π = Gm²/ħc = (m/M_P)², contient G, qui n'est dans aucun des paramètres. **Elle ne peut donc pas être démontrée à partir du hamiltonien seul.** Ce n'est pas un défaut de calcul : aucun calcul fait dans H ne peut produire G.
- Ce qu'une démonstration peut établir, c'est l'une de deux équivalences :
  (a) **G défini par les rotors** (gravitation induite au sens de Sakharov) : on pose G ≡ (raideur des rotors), et le contenu physique devient « le même G gouverne la métrique et le soutien » ;
  (b) **une échelle microscopique fixée en unités de Planck** : la condition devient une relation entre (M, t, d) et ℓ_P.

## Q2 — Universalité : l'ordre est fixé à n = 2 [D]
- Écrire la raideur de flux par lien (énergie par quantum de flux au carré) J = ħc g²/(2d), et supposer qu'elle naît d'un processus d'ordre n en M/t : J = κ t (M/t)^n.
- Condition (p. 9 de la note) : J = 2πG m²/d avec m = M/c². Avec t = ħc/2d :
  κ (ħc/2d) (2Md/ħc)^n = 2πG M²/(c⁴ d).
- Le membre de droite est en M². **La condition ne vaut pour toute masse de porteur que si n = 2.** Pour n ≠ 2, le G effectif varierait comme M^(n−2) : deux porteurs de masses différentes, ou un état lié dont la masse comprend l'énergie de liaison, ne graviteraient pas pareil. Le principe d'équivalence impose donc n = 2 : **la raideur de flux doit être du second ordre dans l'énergie au repos du porteur**, et le couplage de flux proportionnel à la masse, g = 2√κ M d/ħc (« la charge du flux est la masse »).
- Avec n = 2, M s'élimine et il reste une seule relation :
  **d² = (π/κ) ℓ_P², c'est-à-dire d = √(π/κ) ℓ_P, quelle que soit la masse du porteur.**
- Chiffres : κ = 1 donne d = 1,77 ℓ_P = 2,9e-35 m et t = ħc/2d = 3,4e27 eV (énergie de Planck) ; κ = 0,01 donne d = 17,7 ℓ_P. Inversement, κ = π(ℓ_P/d)² : 1,2e-61 pour d = 84 µm ; 2,1e-60 pour d égal à la longueur de Compton d'un quantum de 1e-2 eV (κ = π(m/M_P)², ce qui revient à la condition elle-même) ; 2,1e-56 pour 1 eV.
- **Conclusion** : soit le réseau des rotors est à l'échelle de Planck et le processus de second ordre a un coefficient d'ordre un ; soit le réseau est plus grand et il faut un coefficient κ ≈ π(ℓ_P/d)², aussi petit que (m/M_P)² — la hiérarchie n'est alors que déplacée.

## Q3 — Ce que R57 contient déjà [D, I]
- La borne de la note, χ_f ≥ M²/(144π b d³ c⁴), porte sur la densité de masse. En densité de porteurs (masse M/c² chacun), le coût correspondant est K_int (M/c²)² ≤ 144π b d³ : il est **d'ordre (M/t)⁰**, c'est la raideur de Pauli d'un gaz de fermions (proportionnelle à la largeur de bande b = 2t), indépendante de M.
- R57 n'a donc **pas** l'ordre n = 2 exigé : en unités de masse, son coût varie comme t/M², il ne serait pas universel, et il reste borné quand k → 0 (pas de 1/k²).
- Il lui manque deux choses (1200 et ci-dessus) : un flux de lien entier contraint par Gauss, et une raideur de ce flux engendrée au second ordre par l'énergie au repos des porteurs.

## Q4 — Programme [I, O]
Pour que la condition devienne un théorème, il faudrait :
1. un modèle explicite : six rotors par site + flux de lien entier, loi de Gauss G_i = 0 ;
2. un processus virtuel du second ordre, dont les deux sommets sont l'énergie au repos M des porteurs et le dénominateur l'échelle t, qui engendre (κM²/t)E² sur chaque lien, avec κ calculé ;
3. l'identification de G : soit d = √(π/κ) ℓ_P posé (G alors fixé par le réseau, gravitation induite), soit une raison pour que κ ≈ (ℓ_P/d)².
L'étape 2 est calculable dans un petit modèle (deux sites, un lien) ; l'étape 3 relève d'un choix de fondements.

## Verdict E
- **C1 : NON, démontré.** La condition contient G, absent du hamiltonien : elle ne peut pas en découler seule.
- **C2 : OUI.** Le principe d'équivalence fixe n = 2 ; la condition se réduit alors à d = √(π/κ) ℓ_P, indépendante de la masse du porteur.
- **C3 : NON.** R57 donne une raideur d'ordre (M/t)⁰ (Pauli), non M²/t.

## Ce que le dossier ne doit pas affirmer
1. Que la condition est démontrée : elle est réduite à une relation entre échelles.
2. Que le réseau des rotors est à l'échelle de Planck : c'est l'une des deux options.
3. Que κ est calculé : il ne l'est pas.
4. Que le second ordre est réalisé dans les six rotors : il est exigé, non trouvé.

## Amendement A — Q5 : u_pol''(0) = 4πG

**(a) Dimensions [D].** u_pol''(0) est une énergie volumique divisée par une polarisation au carré (P en kg/m²) : J m⁻³ / (kg² m⁻⁴) = m³ kg⁻¹ s⁻² — **exactement la dimension de G**. Contrairement à la condition sans dimension de Q1, le hamiltonien *peut* produire une constante de cette dimension : par exemple d²c³/ħ, c⁴d/M ou ħc/m². Q1 doit donc être précisé : aucun calcul dans H ne produit la valeur de G de Newton, mais H produit naturellement une « constante de raideur » G_rot de même dimension. Dire qu'elle vaut G, c'est identifier G à une propriété du réseau (gravitation induite).

**(b) Équivalence avec la condition de Q1 [D].** Avec un flux quantifié, P_c = −mE/d², l'énergie par lien vaut ½ u_pol''(0) |P_c|² d³ = u_pol''(0) m² E²/(2d). L'égaler à (ħc g²/2d) E² donne g² = u_pol''(0) m²/ħc. Donc **u_pol''(0) = 4πG ⇔ g²/4π = Gm²/ħc** : c'est la même condition, écrite en champ ou en couplage.

**(c) Avec la raideur d'ordre deux de Q2 [D].** J = κM²/t par lien et t = ħc/2d donnent u_pol''(0) = 2Jd/m² = 2κc⁴d/t = **4κ d²c³/ħ**, indépendant de la masse du porteur : une pure propriété du réseau, de la dimension de G. L'égalité avec 4πG redonne d² = (π/κ) ℓ_P² (Q2) : G = κ d²c³/(πħ) est la raideur du réseau.

**(d) Ce que démontre la représentation par rotors du brouillon [D, P].** En unités réduites, 𝒰₁(p) = 2B²(y d + G_2L(y)) − p²/2 se développe en p² − p²/2 + p³/3a0 + … : le coefficient 1 de p²/2 est fixé par l'algèbre de la représentation (tangence et transformation de Legendre) [D, vérifié par le développement : 2B²(yd + G_2L) = p² + 2p³/B + …]. Mais le passage aux unités physiques, U₁ = 𝒰₁/4πG, est posé : il revient à dire qu'**un rotor bloqué porte exactement l'énergie du champ newtonien**, ½y² en unités B²/4πG = g²/8πG [P]. Autrement dit, u_pol''(0) = 4πG est démontré *dans* la représentation une fois posée l'identification « les rotors sont les degrés de liberté du champ de gravitation » ; cette identification est la même que ε_Λ = B²/4πG (échelle des rotors = énergie du vide), elle aussi posée.

**Verdict Q5 / C4.** u_pol''(0) = 4πG n'est pas démontrable à partir du hamiltonien seul, pour la même raison que Q1, mais pour une raison plus précise : H fournit une raideur G_rot = 4κ d²c³/ħ de la dimension de G, et la condition dit G_rot = 4πG. C'est une **définition de G par les rotors** (gravitation induite au sens de Sakharov) ou une **fixation du pas du réseau en unités de Planck** — deux lectures d'une même relation. Le principe d'équivalence (ordre n = 2) est ce qui rend cette raideur indépendante de la masse des porteurs.
