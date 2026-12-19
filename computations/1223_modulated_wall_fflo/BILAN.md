# 1223 — BILAN : un état modulé (de type FFLO) au bord des halos ?

19 décembre 2026. Dossier à temps limité : V seul (V/V_1223.md, scripts et sorties dans V/), relu par E. Analytique d'abord, avec contrôles numériques.

## Verdict : NON (C1 OUI, C2 NON, C3 NON, C4 PARTIEL)

**Test d'arrêt.** Au-delà de r_ex, là où se trouve le déficit, le spectre E₂(k) n'a de minimum à k ≠ 0 ni avec la source microscopique (S1) ni avec la source non locale (S2), en géométrie plane comme sphérique.

## Résultats
- **États uniformes [D].** λ = sin²(πu/2) est quadratique en δu aux deux pôles. Tout couplage linéaire en λ n'entre qu'à l'ordre δu⁴, et il reste E₂ = ½(K_u k² + m²), monotone en k.
- **S1 [D].** Toutes les raideurs de gradient de l'action sont positives : K_u, la cohésion et la raideur de l'azimut, sans terme linéaire en ∇θ. Il n'y a pas de point de Lifshitz.
- **S2 par q [D].** Le champ q est celui de la charge et ne dépend pas de λ ; au-delà de r_ex, il n'y a pas de charge. La phrase du protocole « une modulation de λ change q à distance » était fausse.
- **S2 par la polarisation du vide P_v [D, N].** C'est le seul canal non local à charge fixée.
  - Pour une paroi nette, P_v est exactement nul : la raideur (2−λ)/λ diverge en λ = 0. Il n'y a donc pas de champ de fuite, et la GKR n'est l'analogue ni des rayures dipolaires ni de l'état intermédiaire de Landau.
  - Pour une paroi épaisse plissée, le gain croît comme k² et vaut ≤ 1,3 % de la raideur de paroi ; E₂(k) − E₂(0) > 0 pour les 8 profils testés.
- **Seul point de Lifshitz franchi : en deçà de r_ex, par la charge, sous une paroi épaisse [D, N].** La période est de 1,6 à 4,6 kpc, mais la réponse devient non linéaire dès δλ ~ 1e-6. C'est l'« empilement de la charge » que l'article laisse ouvert, pas une couronne.
- **Q2 [D, N].** Au-delà de r_ex, l'énergie de tout motif dépasse celle de λ = 0 d'au moins Π(λ) + K_u|∇u|²/2 en chaque point. L'identité de 1216, valable pour tout profil sphérique modulé, donne F ≥ Π(1) = 0,5 Π₀. P_v ne peut agir que sur 0,05 à 0,08 Π₀, pour un déficit de 1,6 Π₀ ou plus.
  - Réserve [C] : hors symétrie sphérique, l'absence d'état stationnaire n'est que chiffrée, pas démontrée.
- **Q3.**
  - Une modulation de λ sans charge est invisible : ni ondulation ni anneau de lentille.
  - Au-delà de r_ex, le retrait de l'état actif est homogène (mode le plus rapide à k = 0, en ~1 Myr).
  - Un gradient négatif posé à la main donnerait V_∞ → 0 et rendrait polarisables Draco, Sculptor et les autres naines, ce qui casse le tri de l'article (même écueil que 1219).
- **Tension 1222/1216 levée.** L'énergie est locale en q (1222), mais q est le champ de toute la charge enclose (1216). À charge fixée, changer λ ne change pas q.

## Pépites
1. **Théorème des pôles [D].** Un état modulé linéaire n'est possible que par un terme couplé linéairement à l'amplitude de paire sin(πu)/2. L'action n'en contient aucun : c'est la raison structurelle de l'échec, et le portrait exact de l'ingrédient qui manquerait.
2. **Pas de champ de fuite pour une paroi nette [D, N].**
3. **Le critère de Lifshitz du canal de la charge est fixé par le même nombre que le tri des naines [D].** σ*⁴/(4πGK_u) = σ*²/(2π²V_∞²) = 11,28. La coupure k_c = ω₀/c_s marque le passage de la fréquence propre des rotors au son de cohésion. Nouveauté modérée : c'est une relecture de K_u/σ*².
4. **La chaleur latente est un invariant de Lifshitz [D].** −σ*²∫λρ dV = −(σ*²/4πG)∫q·∇λ dV exactement. Nouveauté faible : déjà implicite dans 1219.
5. **Fragmentation [C, O].** Une paroi qui reculerait à travers la charge la fragmenterait en grumeaux de 2 à 5 kpc en 0,24 à 1 Gyr. Sans effet sur la tenue de la paroi.

## Erratum à 1222
La longueur de cohésion de 1222 prend κ ≤ 2e-9 kpc² (borne Lyman-α de l'auto-interaction de Ψ), alors que la cohésion des rotors retenue dans l'article vaut ~0,1 kpc². On obtient alors κ_GL ≈ 0,007 au lieu de 9e-7. La conclusion « type I » est inchangée, et le paragraphe « Lecture de paires » de la v27 ne cite pas ce nombre.

## Conséquences
- La voie « état modulé » est fermée. Avec 1215–1223, la paroi reste la question ouverte n° 1.
- **Ce que dit le théorème des pôles.** L'ingrédient manquant, s'il existe, est un terme linéaire en l'amplitude de paire sin(πu) : en supraconductivité, c'est un champ de paires, par exemple l'effet de proximité, où un condensat voisin induit de l'appariement dans la région normale. Chercher si la GKR peut avoir une telle source (couplage au condensat de charge Ψ, à l'horloge ou entre domaines) est la seule direction que ce dossier laisse ouverte [O]. Le risque d'un terme posé à la main reste entier ; tout candidat devra passer le tri des naines, que 1219 et 1223 montrent fragile.
