# 1274 — BILAN : dynamique des pseudo-spins des couches, mode d'amplitude et inertie de la polarisation

20 décembre 2026. E : E/e1274.py (forme fermée, seuil, coefficient d'inertie, intégration directe de 3 000 pseudo-spins, échelles). V : V/v1274_q12_verif, v1274_q345, v1274_q3_echelon ; E/ jamais lu par V. Accord E–V sur tous les points communs.

## Verdict

Les couches de la GKR ont une dynamique déterminée (pseudo-spins d'Anderson), mais elle est **instantanée en pratique** : pour E_c = 3 eV, la polarisation répond en 10⁻¹⁴ à 10⁻¹⁷ s aux champs galactiques. L'Étage II « sans dynamique propre » de la v28 est donc justifié comme approximation adiabatique [D, C, I]. Il n'y a **pas de mode d'amplitude** (Higgs) lié ou au seuil, seulement une résonance amortie [D, N]. Conséquence : **l'inertie qu'exige la cohésion pour rester causale ne peut pas venir des pseudo-spins** (elle leur manque de 24 ordres de grandeur ou plus) ; elle doit venir d'ailleurs, par exemple de la complétion covariante de l'écriture de Maxwell [I, O].

## Résultats

1. **Normalisation [D, V]** : avec dσ/dt = 2b×σ et y = h + 2∫Nσˣ (h = g_b/2B), l'équilibre qui redonne la loi est σ aligné sur b, lu comme l'état fondamental de σ′ = −σ (couplage attractif) ; E a utilisé l'écriture anti-alignée équivalente. y(t) est identique.
2. **Réponse linéaire [D, C]** : χ(ω) = 1/[1 − Π(ω)], Π(ω) = ∫N(ξ) 4ξ²/[E(4E² − ω²)] dξ (E) ; forme fermée (V) χ⁻¹ = h/y₀ + (4y₀² − ω²)J(ω), J = (3/4ω) ln[(2E₁ − ω)(2y₀ + ω)/((2E₁ + ω)(2y₀ − ω))], E₁ = √(1/9 + y₀²). Limite statique : dy/dh de la loi (E : 10⁻⁹). Intégration directe des pseudo-spins : accord à 2,5×10⁻⁴ (E, 3 000 couches, trois fréquences) et 10⁻⁵–10⁻⁹ (V, six fréquences).
3. **Continuum [D]** : de 2y₀ à 2E₁.
4. **Mode d'amplitude [D, N]** : χ⁻¹(2y₀) = h/y₀ ≈ 3y₀ > 0 (E et V), aucun pôle sous le seuil ni au seuil : le poids des couches s'annule en ξ³ près du nœud. Résonance amortie sur le second feuillet (V) : ω* = (2,173 − 0,406i) y₀ ≈ (0,362 − 0,068i)(g_b/a₀)^{1/2} E_c/ħ, Q ≈ 2,7 ; elle se colle au seuil en champ fort (Q ≈ 10 à g_b ≈ 10 a₀). Sa masse s'annule en g_b^{1/2} : c'est le mode mou de la criticité, mais amorti. Sans champ de paires (BCS ordinaire), le Higgs est au seuil 2Δ.
5. **Inertie [D, C]** : χ⁻¹ ≈ (1 − Π(0))(1 − ω²/Ω²), Ω² = (1 − K − yK′)/M, M = ∫Nξ²/(4E⁵) = 1/(2y₀) − 3/(4E₁) + y₀²/(4E₁³) ; Ω → 2√3 y₀ en champ faible (E : 10⁻⁴). Comme Ω > 2y₀, Ω est un coefficient d'inertie, non une fréquence de mode (V). Lagrangien effectif : ½ M_p (ħ/E_c)² ṗ² − F, M_p ≈ 1/[12 (g_b/a₀)^{1/2}] (V).
6. **Échelles (E_c = 3 eV) [N]** : τ = 1/Ω ≈ √3 (ħ/E_c)(a₀/g_b)^{1/2} : 3,8×10⁻¹⁴ s à g_b = 10⁻⁴ a₀, 2,3×10⁻¹⁶ s à a₀, 10⁻¹⁷ s à 10 a₀ ; amortissement de la résonance 3×10⁻¹³ à 2×10⁻¹⁵ s (V).
7. **Causalité [I]** : si la cohésion κ|∇q|² n'était équilibrée que par cette inertie, les fronts iraient à 10²⁴–10²⁷ c (E : 6×10²⁴ c à 10⁻⁴ a₀ ; V : même ordre). Il faudrait E_c ≲ 10⁻²⁴ eV, incompatible avec la contrainte de température de la v28 (θ ≲ 6×10⁻⁴, soit un vide froid à l'échelle E_c).

## Points à signaler

- Le protocole parlait d'un « gap constant » de façon ambiguë (V) ; le canal de phase n'est pas dans le modèle [O].
- Ce dossier ne traite que l'amplitude transverse y (mode longitudinal du gap) ; les modes de direction (rotation de y dans la tranche) restent à faire.

## Conséquences pour la théorie

1. La v28 peut affirmer que l'Étage II est l'approximation adiabatique d'une dynamique de pseudo-spins dérivée, avec un temps de réponse ≲ 10⁻¹³ s pour E_c ~ eV (paragraphe « Pourquoi deux étages »).
2. La question ouverte « Dynamique du vide » se précise : l'inertie de la polarisation qui rend les fronts causaux n'est pas celle des couches ; il faut l'attribuer à un autre secteur (terme F₀ᵢ² de la complétion covariante de l'écriture de Maxwell, ou inertie des liens entre points).
3. Analogie hélium 3 : la PdB faiblement distordue d'une phase polaire n'a pas de Higgs net dans la branche transverse ; c'est une prédiction pour le laboratoire (spectroscopie acoustique de la PdB du nafen).
