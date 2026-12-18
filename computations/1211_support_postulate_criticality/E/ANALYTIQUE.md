# 1211 — E : partie analytique (Q1, Q2, Q5)

18 décembre 2026.

## Q1 — Le postulat est la tangence [D]
Champ de la charge q = 4πG P (P : polarisation de la charge). L'énergie de polarisation s'écrit U_pol(P) = (4πG)⁻¹ 𝒰1(4πG P), donc
  U''_pol(0) = 4πG 𝒰1''(0).
L'énergie propre de la charge (Gauss, posé) est −(4πG)⁻¹ q²/2. La fonctionnelle v26 est E0 = (4πG)⁻¹∫[𝒱(|q|) − g_b·q] avec 𝒱 = 𝒰1 − q²/2, d'où
  𝒱''(0) = 𝒰1''(0) − 1 = U''_pol(0)/(4πG) − 1 ≡ ε.
Donc **U''_pol(0) = 4πG ⇔ 𝒰1''(0) = 1 ⇔ 𝒱''(0) = 0 (tangence)**. Le postulat de l'auteur n'est pas une hypothèse de plus à côté de la tangence : c'est la même condition, écrite en unités physiques.

Lien avec 1200 : δ = λ(2−λ)η² − 1 est la courbure 𝒱''(0) quand la polarisation n'agit qu'en partie (λ) et que le poids lu diffère (η). Donc ε ≡ δ (même signe : ε < 0 ⇒ champ spontané, constaté par V en 1200).

Généricité : toute déformation régulière de la raideur change d'abord le coefficient quadratique de 𝒱 ; c'est εp²/2. Un changement du coefficient cubique (p³/3a0) ne fait que changer a0. Au premier ordre en champ faible, la loi déformée εq + 𝒱'(q) = g_b est donc générique, avec a0 libre.

Lien avec les pépites [identification plausible, non démontrée] : p. 13, à χ = 0,99 le même spectre autorise g/g_b → 50,5. Dans la loi déformée, ε > 0 donne g/g_b → 1 + 1/ε en champ très faible ; 1 + 1/ε = 50,5 donne ε = 0,0202, soit **ε ≈ 2(1 − χ)**. Avec cette identification, le seuil χ ≥ 0,9999327 (p. 6) correspond à ε ≲ 1,3e-4.

## Q2 — Régimes de la loi déformée [D]
Champ faible : εq + q²/a0 ≈ g_b, d'où q = [−εa0 + √(ε²a0² + 4a0 g_b)]/2.
- **ε > 0** : pour g_b ≪ ε²a0, q ≈ g_b/ε : retour newtonien avec une constante de gravitation multipliée par 1 + 1/ε. Les courbes plates finissent au rayon où g_b ≈ ε²a0, soit r ≈ r_M/ε (r_M = √(GM_b/a0)).
- **ε < 0** : 𝒱_ε a un minimum hors de l'origine en |q*| ≈ |ε|a0. Le vide se polarise de lui-même, dans une direction spontanée ; loin de toute masse il reste un champ ≈ |ε|a0. C'est une brisure spontanée (orientation arbitraire, domaines possibles) : la solution sans baryons n'est plus le vide nu.
- **Sensibilité** : en régime profond, la variation relative du supplément vaut Δq/q ≈ −ε/[2√(g_b/a0)]. Un point de champ g_b mesure donc ε avec une précision d'environ 2√(g_b/a0) fois la précision relative sur q.
  - SPARC : g_b ≥ 7e-3 a0 (1 % des points sous 1,5e-2 a0) : √(g_b/a0) ≈ 0,1 ; avec une précision de 10 à 20 % par point, on attend une sensibilité de quelques centièmes sur ε, dégradée par la dégénérescence avec a0 et Υ (ε et un changement de a0 déplacent tous deux le niveau de q ; seule la forme en 1/√g_b les sépare).
  - Lentilles : g_b jusqu'à 1e-5 a0 : sensibilité attendue de l'ordre de 1e-3, si le modèle tient à ces distances.

## Q5 — Le seuil des pépites face aux données
Le seuil χ ≥ 0,9999327 (ε ≲ 1e-4) est une exigence de la construction : il demande la loi profonde exacte à 50–100 r_M, soit g_b/a0 ≈ 1e-4 à 4e-4. Pour la Voie lactée (r_M ≈ 8,6 kpc), cela fait 430 à 860 kpc, bien au-delà des courbes de rotation. Ce que les observations exigent se lit dans les bornes de Q3–Q4 (calcul numérique).
