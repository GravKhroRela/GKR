# 1227 — BILAN : rendre le pseudo-spin dynamique (phase, effet tunnel, précession)

19 décembre 2026. Dossier de construction décidé par l'auteur, avec tests d'arrêt. V seul (V/V_1227.md, scripts et sorties dans V/), relu par E. E a revérifié la pépite 1 numériquement (run_c7khh5qms29htj5mjg24ea24s9) : F″(0) = 1,000 / 0,500 / 0,000 pour λ = 0 / ½ / 1 ; F(y, 1)/y³ → 1 ; ⟨Δ⟩ = 1/6.

## Verdict : NON pour la paroi (C1 PARTIEL, C2 OUI, C3 OUI seulement en régime inerte, C4 NON, C5 OUI)

L'action dynamique se construit proprement, mais aucun de ses leviers ne tient la paroi au-delà de r_ex.

## Résultats
- **Q1 : les quatre états [D, N à 1e-14].**
  - L'état bloqué est la compression de H sur Γ₄ = −1 : P₋HP₋ = ½y²P₋. Bloquer un rotor revient à supprimer le terme y·Γ.
  - L'état libre est le fondamental.
  - Chaque couche porte un pseudo-spin complet, (Γ₄, ŷ·Γ, −iΓ₄ŷ·Γ) formant une su(2), où y·Γ joue le rôle d'un champ transverse d'amplitude Δ|y|. Mais ce pseudo-spin est celui de l'inclinaison du rotor (la polarisation, Étage II), **pas celui de l'activité u**.
  - λ est une occupation, pas une superposition : F est linéaire en λ.
  - Sont posés : l'azimut φ, le qubit d'activité et tout effet tunnel bloqué ↔ libre.
- **Q2 : l'action.**
  - Termes : phase de Berry s_B(1 − cos θ)n·∂φ, raideur de Fubini–Study complète, effet tunnel Γ_t et, en option, un verrou sur l'horloge.
  - À φ figé, elle redonne exactement −(K_u/2)(∂u)². L'énergie est positive.
  - Elle est causale si l'on garde l'inertie K_u/c² : c'est la complétion causale de la précession.
  - u → −u devient une vraie U(1), brisée seulement dans les parois : pas de Goldstone en volume. Si cette U(1) est exacte, λ est conservé et la sélection meurt.
- **Q3/Q4 : les tests d'arrêt.**
  - **Phase qui tourne à rythme imposé.** Le terme −2s_Bωλ ne s'élimine pas du bilan de paroi, mais il pousse aussi les bulles du fond. Il est donc borné à 0,46 Π₀, et à 0–0,1 Π₀ par la non-percolation, alors qu'il faut ≥ 1,6 Π₀. Avec ω = H₀ et des rotors au pas de Planck, il vaudrait 1,6e67 Π₀.
  - **Effet tunnel uniforme.** La poussée est ≤ 2,4e-5 Π₀ une fois la criticité imposée. Non uniforme, on retombe sur 1224 (≤ 0,5 Π₀).
  - **Précession libre.** La pression fait précesser la paroi au lieu de la déplacer : la paroi est tenue de façon cinématique (vérifié numériquement à ~1 %). Mais la croissance par avancée de paroi est bloquée de la même façon.
  - **Borne indépendante des constantes [D].** Faire naître un domaine borne le coefficient de Berry, et le recul est alors d'au moins F·w_ψ/(8D). Pour la Voie lactée, la paroi retombe sous 152–159 kpc ; une paroi vers 300 kpc s'effondre ; la paroi large ne peut naître nulle part.
- **Q5.**
  - Le principe d'équivalence et Lyman-α sont intacts.
  - **Une étiquette ne peut pas être une phase** : l'hôte et le satellite sont tous deux à des pôles, où l'azimut n'est pas défini.

## Pépites
1. **La loi des rotors est un problème BCS à point de Dirac, à couplage exactement critique** [D ; lecture I].
   - F = ½y² + λ∫₀^{1/3} N(ξ)(ξ − √(ξ² + y²)) dξ, avec N(ξ) = 3ξ (la mesure des couches pondérée par Δ ; ⟨Δ⟩ = 1/6).
   - Le couplage critique vaut 1, la normalisation de la mesure : λ = g/g_c et F″(0) = 1 − λ. **Le postulat 4πG est cette criticité.**
   - Le terme en y³ du régime profond est le terme universel du point de Dirac, indépendant de la coupure. La coupure ne fixe que la partie analytique, compensée par la criticité, et a₀.
   - Cela nuance « pas de surface de Fermi » : au niveau des rotors, il y a un point de Fermi, dans l'espace des couches.
2. **Bloquer un rotor, c'est supprimer le terme de paires [D].** Le champ de gravitation joue le rôle d'un champ de paires imposé de l'extérieur, et λ est la fraction de couches où il agit.
3. **Chaque couche libre est un pseudo-spin d'Anderson**, v_Δ² = ½(1 − Δ/√(Δ² + y²)) [D].
4. **Théorème gyrotrope des parois [D, N].** La position et l'azimut d'une paroi sont conjugués. Une pression fait précesser la paroi (relation de type Josephson), comme les parois de Walker et la force de Magnus de Thouless–Ao–Niu.
5. **L'incompatibilité entre naissance et tenue ne dépend d'aucune constante nouvelle [D].**
6. **Lecture de Matsubara–Matsuda [D].** λ = 0 et λ = 1 sont le réseau vide et le réseau plein. La phase superfluide (0 < λ < 1) est sautée par la transition du premier ordre et ne vit que dans les parois.
7. λ est le moment conjugué de φ [D] : relation classique nombre–phase, nouveauté faible.

## Erreurs du protocole (remarques d'E)
- La phase de Berry ∝ λ ne vaut que pour le pseudo-spin abstrait ; dans les rotors, le coefficient de chaque couche est v_Δ², pas λ.
- −sωλ n'existe que si la rotation est imposée en brisant la U(1).
- La phase cohérente vit dans les parois, pas dans les domaines : la prémisse était inversée.
- Une étiquette ne peut pas être une phase.
- 𝓛_TΨ verrouille le rythme de la phase, pas la phase, et ce rythme n'est pas de l'ordre de H.
- y·Γ ne relie pas « bloqué » et « libre » : il relie les deux inclinaisons du rotor.

## Conséquences
- La dynamique du pseudo-spin n'apporte pas l'ingrédient de paroi. Avec 1215–1227, toutes les familles internes, dissipatives, de paires et dynamiques sont fermées. L'incompatibilité entre naissance et tenue est démontrée indépendamment des constantes nouvelles.
- **La pépite 1 est un résultat positif majeur pour l'article** : la loi des rotors est une équation de gap de type BCS au voisinage d'un point de Dirac, et le postulat U″_pol(0) = 4πG_N est la condition de couplage critique. Elle donne au postulat une lecture physique standard et rattache le régime profond (le terme en y³) à une propriété universelle. À proposer à l'auteur pour la v27 (annexe « Dictionnaire et limites de l'analogie », tableau 5).

Limites : dynamique en géométrie plane 1D ; profils NFW de 1220 ; naissance par rayonnement d'ondes de pseudo-spin non simulée en 3D ; physique citée de mémoire ; 1187 et 1188 absents du disque.
