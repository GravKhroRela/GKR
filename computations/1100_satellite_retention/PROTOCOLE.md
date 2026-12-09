# 1100 — Rétention de la charge d'un satellite en phase polarisable, et réglages permis

Écrit avant tout calcul, le 9 décembre 2026. L'auteur demande de régler les paramètres disponibles pour que cela passe. Cette demande est prise ici comme un balayage de paramètres **globaux** (les mêmes pour tous les satellites), dans leurs plages admises, sans ajustement objet par objet. Si rien ne passe, on le dit.

## Contexte
D'après 1098, la sélection impose la phase polarisable aux sphéroïdes. D'après 1099, le vérificateur V lit dans l'article (« le soutien compense l'attraction de l'hôte sur toute charge ») qu'un satellite ne retient sa charge que là où ses baryons dominent le champ de l'hôte. On le vérifie ici à partir des équations de l'article.

## Équations utilisées (v25, sans modification)
- Gross–Pitaevskii : potentiel de la charge m[c²Φ_T − Λ_ρ̄ − σ*²𝒲†[λ]], avec Δ_hΛ_ρ̄ = −D·S et S = λ[𝒰_u'(|X|)X̂ − 4πGκD_i(λD_iX)].
- Domaine borné : X = P_c, et p ≡ 4πG P_c = −∇φ_c, le champ propre de la charge.
- Loi : 𝒰1'(p) − p = 𝒱'(p) = g_b à l'équilibre.

## Questions
- Q1 (D). Force nette sur la charge d'un satellite plongé dans un hôte polarisable : on linéarise autour de p_h et on tient compte de la projection longitudinale (∇Λ). On en déduit :
  - l'équation de l'équilibre de la charge du satellite (Poisson anisotrope, avec la cohésion) ;
  - le sort d'un excès de charge héritée : est-il retenu ou expulsé, en combien de temps ?
- Q2 (Ca). Champ interne prédit pour la charge d'équilibre. Estimation « EFE 1D » : p_s = 𝒱'⁻¹(|g_b,h + g_b,s|) − p_h, en moyenne sur l'orientation (aligné et perpendiculaire, bornes), puis g_int(r_1/2) = g_b,s + p_s et σ_pred = √(g_int r_1/2 / 3). Cohésion traitée par une raideur κ/r_1/2² ajoutée à la réponse (κ = 0 et 0,1 kpc²).
- Q3. Comparaison avec σ observé pour les 8 sphéroïdes (`data/astro/dsph_847.csv`), à la distance actuelle d_GC. Comparaison aussi au cas isolé (sans hôte) et au cas non polarisable (newtonien avec halo hérité).
- Q4. Balayage des paramètres globaux admis :
  - Υ_V de 1 à 3 ;
  - masse baryonique de la Voie lactée de 5 à 7e10 M⊙ ;
  - κ de 0 à 0,1 kpc² ;
  - m n'intervient pas (à vérifier).
  a0 est fixé par la cosmologie et n'est pas libre.
- Q5. Quels paramètres de l'action pourraient changer la conclusion, et à quel prix ?

## Critères (meilleur jeu global de paramètres)
Un sphéroïde passe si |log₁₀(σ_pred/σ_obs)| ≤ max(0,1 dex ; 2 erreurs).
- OUI : ≥ 6/8 passent.
- PARTIEL : 4 ou 5 passent.
- NON : ≤ 3 passent.
