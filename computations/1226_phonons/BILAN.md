# 1226 — BILAN : les phonons de la GKR. Aller au bout de l'analogie supraconductrice

19 décembre 2026. Dossier de construction décidé par l'auteur, avec test d'arrêt. V seul (V/V_1226.md, scripts et sorties dans V/), relu par E.

## Verdict : NON (C1 PARTIEL, C2 NON, C3 NON, C4 NON)

Un phonon existe dans la GKR, mais il n'apparie pas. Le seul phonon qui apparierait doit être posé de toutes pièces, et même lui ne tient pas la paroi : sa poussée est au plus 0,48 Π₀, pour un déficit d'au moins 1,6 Π₀.

## Résultats
- **Le phonon existe déjà [D, N].**
  - C'est l'oscillation de la charge retenue par les rotors : ω₀² = 4πGρ𝒱″, c_s² = 4πGκρ, déjà dans l'article.
  - Son couplage au champ d'état, σ*²ρ ξ·∇λ, est la variation de la chaleur latente : rien n'est posé.
  - Sa constante de couplage vaut λ_ph = π² × 11,28 × λ(1−λ)/𝒱_μ, soit 43 à 270 dans la Voie lactée, avec 11,28 le nombre du tri des naines.
  - Il produit une **onde de densité** (l'empilement de la charge en grumeaux de 1 à 5 kpc, déjà vu en 1223), pas un appariement.
  - Son échange statique est déjà compté dans le bilan de paroi, et il n'existe pas au-delà de r_ex.
- **Second phonon : l'inertie des liens [D, C].** Seule l'inertie J_b est à poser (J_b ≥ κλ pour rester sous c). Sa portée statique est ≤ 0,32 kpc, et son échange statique est l'Étage II lui-même.
- **Pourquoi l'analogie casse [D, N].**
  - En BCS, les pseudo-spins sont rangés par impulsion, de part et d'autre d'une surface de Fermi. Dans la GKR, ils sont rangés par position.
  - Un phonon couplé à λ donne alors un couplage de type Ising, qui repousse dans le canal des paires.
  - Le terme +A²q²/8πG est lui-même de cette nature : c'est l'auto-attraction de la polarisation des rotors. Ce n'est pas un analogue de Coulomb, et Morel–Anderson n'a pas d'analogue.
  - Tout phonon pair sous u → −u laisse les pôles stationnaires (vérifié sur 200 couplages aléatoires) et ajoute à la répulsion.
- **Le phonon impair, posé [D, N, C].**
  - C'est le seul qui attire dans le canal des paires, mais il exige une bascule cohérente « bloqué ↔ libre » que la réalisation à quatre états n'a pas.
  - Son couplage est borné par la stabilité du fond (j < 1,92 Π₀) et par la non-percolation (j ≲ 1,4–1,6 Π₀).
  - L'attraction ne domine qu'au-delà de 268 à 446 kpc, et seulement avec j proche de sa borne : c'est un réglage fin.
  - Il n'y a pas de surface de Fermi, donc le seuil d'appariement est fini : une attraction faible ne suffit pas.
  - Poussée sur la paroi : ≤ j/4 ≤ 0,48 Π₀.
  - Il casse le triplet 1 : ½ : ¼ ; au-delà de j = Π₀/2, un état demi-actif remplace le bord au lieu de l'étendre.
  - Il laisse inchangés la coexistence, les groupes, le tri des naines (≤ 4e-3), le postulat 4πG et le principe d'équivalence.

## Pépites
1. **Le miroir de Fröhlich** [D en statique ; conditionnel en dynamique]. La raideur critique 4πG_N joue le rôle de la neutralisation statique parfaite du jellium de Bardeen–Pines. La gravité nue attire, alors que la force de Coulomb repousse. Toute version dynamique des rotors d'énergie positive rend donc la fenêtre retardée répulsive entre quanta de charge : c'est l'inverse de BCS. Par Kramers–Kronig, la compensation exacte n'est possible qu'en statique, ce qui éclaire la remarque de l'article sur la « médiation qui reproduit exactement la source ».
2. **Le phonon de la charge a pour couplage le nombre du tri des naines (11,28)** [D, N].
3. **Attraction de densité ≡ répulsion de paires** [D].
4. **Théorème de l'échange pair** [D, N].
5. **La « surface de Fermi » de la GKR est la surface de naissance des domaines**, dans l'espace réel [D pour le seuil fini ; I pour la lecture].
6. **Une marge exacte** [D] : un fond à transition continue exigerait j ≥ 2Π₀, un fond stable j < 2Π₀ − 2σ*²ρ̄. Aucune attraction compatible avec un fond stable ne rend la transition continue.

## Erreurs du protocole (et de la présentation d'E à l'auteur)
- Le terme +A²q²/8πG n'est pas l'analogue de la répulsion de Coulomb ; E l'avait présenté ainsi à l'auteur.
- Δ = g⟨ΣAe^{iθ}⟩ suppose une attraction transverse que les phonons existants ne donnent pas.
- L'azimut du pseudo-spin n'est pas la U(1) de la charge.
- ω₀ et c_s n'existent qu'en deçà de r_ex.
- L'échelle de Planck des liens donne un « Debye » de ~1e43 s⁻¹, sans lien dérivé avec κ.
- C3 était inatteignable par construction : un terme de paires s'annule dans les deux phases et ne pousse que par sa pente (1224).

## Conséquences
- L'analogie supraconductrice est allée au bout. Elle classe la GKR comme un système de pseudo-spins rangés dans l'espace réel, à gravité attractive. Cette classe n'a ni surface de Fermi ni canal d'appariement attractif. Les parois y sont de type I, et la transition y est du premier ordre.
- Avec 1215–1226, le problème de la paroi est un résultat de structure, à écrire tel quel dans la question ouverte n° 1 de la v27.
- Les pépites 1, 5 et 6 éclairent la théorie au-delà de la paroi ; elles pourraient entrer dans la v27 si l'auteur le souhaite.

Limites : symétrie sphérique, régime statique ; phonon de la charge traité sans le couplage par ∂_λ du soutien ; le miroir de Fröhlich suppose une dynamique des rotors non écrite ; physique BCS, Eliashberg et jellium citée de mémoire.
