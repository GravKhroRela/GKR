# 1260 — BILAN : le domaine tournant comme condensat de magnons de ³He-B (HPD, Q-ball auto-piégé)

20 décembre 2026. Mode à temps limité : le rapport de V (V/V_1260.md ; lib1260.py, v1–v5 et sorties) tient lieu d'analyse. E l'a relu et a contrôlé c/ω = 570 kpc, χ = 2,88×10¹³ kg/m et n_θ = √(2χ𝒫) = 4,66×10³³ ħ/m³.

## Résultats
- **Reproduction [N]** : sans terme nouveau, profil D exact (𝓡 = −0,1695 ; min H₁ = −0,2149 ; 6,25 Myr ; ω = 1,704×10⁻¹⁴ s⁻¹).
- **³He-B [vérifié]** : frontière du HPD en ω_L(z₀) = ω, domaine du côté du champ faible, μ = ω. Le Q-ball de magnons reste en périphérie puis rejoint brusquement le centre à une charge critique. L'auto-piégeage fixe la taille, le champ extérieur fixe la position.
- **Fait nouveau [D]** : le couplage η de la note est déjà un terme de Larmor, Ω_η = −ηhρ/(χf), et le cas D est un théorème de Larmor à 𝒥 = 0. Mais Ω_η est nul au-delà de 172,5 kpc, donc sur toute la paroi : aucun centrage.
- **Terme ajouté [P]** : (χf/2)(θ̇ − Ω_T(r))². La frontière n'est pas fixée par une condition de fréquence, car la charge de phase a les deux signes (contrairement aux magnons) ; c/ω ≈ R₅₀ n'est qu'une conséquence d'échelle.
- **Chiffrage [N]** : un « piège » Ω_T centré sur le centre de masse, plat sous 200 kpc, nul dans le fond et de même sens que ω, stabilise le dipôle (min H₁ ≥ 0) dès |dΩ_T/dr| ≈ 3×10⁻¹⁸ s⁻¹/kpc dans la paroi (variation totale ≈ 9 % de ω). Loi 4,2–5,1 % ; λ(400 kpc) = 0,889 ; R₅₀ −5 kpc ; gain dans le fond ≤ 1 % de Π₀. Variante non nulle dans le fond : +0,055 E_u (4,8 fois la marge), exclue. Signe opposé : déstabilise.
- **Origine de Ω_T** : aucune physique connue ne le fournit (décalage de Tolman 9×10⁵ fois trop faible, fréquence képlérienne 250 fois). Seules des échelles c/longueur ont le bon ordre, ce qui revient à poser une constante. Pas plus dérivé que K_⊥ (1255).
- **Transfert** : inchangé ; identité n_θ = √(2χ𝒫) = 4,66×10³³ ħ/m³, indépendante du mécanisme. Dans ³He, ~10⁻⁵ magnon par atome, pompés de l'extérieur par radiofréquence ; aucune source galactique n'oscille à ω.

## Verdict
Le HPD sert de **critère** (ce que la paroi exigerait d'un champ extérieur : un gradient de fréquence ≈ 9 % de ω à travers la paroi), pas de solution. Les deux mécanismes stabilisants trouvés (K_⊥ de 1255, Ω_T ici) sont posés ; seul K_⊥ a une piste de dérivation (phase A de ³He, k_⊥ = +1 en GL, 1259).

## Propositions (non appliquées)
Quatre propositions LaTeX pour la note de l'auteur (§29, Larmor local, capacité §36, remarque §14), dans V/V_1260.md.

## Références vérifiées
Bunkov–Volovik 2009 (arXiv:0904.3889) ; PRL 98, 265302 (2007) ; PRL 108, 145303 (2012) ; PRB 97, 014518 (2018) ; notice OSTI du HPD (1984). Proportion de magnons par atome : de mémoire.
