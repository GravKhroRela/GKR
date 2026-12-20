# 1251 — BILAN : une équation d'état molle de la charge

20 décembre 2026. Mode temps limité : le rapport de V (`V/V_1251.md`) tient lieu d'analyse ; E l'a relu.

## Verdict
**Non.** Une équation d'état molle ne tient pas la paroi. Voie à fermer (rubrique (xi) des voies fermées, texte LaTeX dans V_1251.md).

## Résultats
- **Références (vérifiées).**
  - McLaughlin & Pudritz : logotrope empirique.
  - Logotrope cosmique de Chavanis (Σ₀ = 133 M☉/pc²) : exclu par Ferreira & Avelino, d'un facteur ~5 800.
  - Chaplygin généralisé : exclu par Sandvik et al. 2004.
  - Non-linéarité logarithmique de Białynicki-Birula et Zloshchastiev : elle donne γ = 1, pas γ < 1.
  - Σ₀ ≈ a₀/2πG (1,04 a₀/2πG via le ε_Λ de la v27) : coïncidence [I].
- **Ce qui est juste [D, N].** La pression a le bon signe. La paroi tient si P_in − P_out = σ*²⟨ρ⟩_λ = σ*²ρ_coex(q_b) + B, soit 1,1–2,0 Π₀ vers 410–460 kpc : le seuil de coexistence devient une vraie condition de force.
  - Correction du CONTEXTE : à inventaire fixé, le terme de champ vaut 0,18 Π₀ à 410 kpc ; la tension B (0,5–1,3 Π₀) ramène le total au même ordre.
- **Pourquoi cela échoue.**
  - **Apesanteur [D].** Dans le domaine, le poids de la charge est porté par les rotors. L'enthalpie ne peut baisser que de GM_b/r : 2 % de σ*² pour la Voie lactée, 0,02 % pour une naine. Une pression ne peut donc pas s'y construire.
  - **Budget de masse, pour toute équation d'état [D, Ca].** L'enveloppe coûte au moins 13–25 % de l'inventaire, et la loi s'arrête à ≤ 137–158 kpc.
  - **Forme.** Le logotrope, le Chaplygin et tout γ ∈ (0, 1) n'atteignent que 3 à 82 % de la pression requise ; seuls γ ≲ −2 l'atteignent en principe.
  - **Numérique (résolu en partie).** Aucun zéro stable avec la loi intacte. Les zéros trouvés sont instables et coupent la loi à 43–115 kpc. Le Grand Nuage, M33 et les naines ne sont pas tenus.
- **Prix.** Il faut un son ≥ 150–200 km/s à la densité de naissance. La masse de Jeans y vaut 5×10¹²–1,6×10¹³ M☉ : ni Voie lactée ni naines ne se forment. Pour γ ≤ −2, le son dépasse c dans les vides. Les longueurs de Jeans du fond sont exclues par la croissance des structures.
- **Origine.** Un terme −V(|Ψ|²) donne bien P = ρV′ − V. La seule constante naturelle serait Π₀ ∝ H², couplée à l'horloge.

## Trois tests pour tout candidat futur (V)
1. Le budget de masse.
2. L'apesanteur.
3. La masse de Jeans à la densité de naissance et sur le fond.
