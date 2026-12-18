# 1203 — E : G induit par la mer de Dirac de l'octet (Sakharov sur réseau)

18 décembre 2026. Code : e1203.py ; cellules du noyau (sorties ci-dessous). Unités d = ħc = 1, b = 1.

## Signe (rappel du protocole)
Fonctionnelle newtonienne statique E[Φ] = ∫[(∇Φ)²/8πG + ρΦ] : convexe, son minimum donne ∇²Φ = 4πGρ. Une réponse du vide ΔE_vac = ∫A|∇Φ|² ajoute A à 1/8πG : **A > 0 attractif (crée ou renforce 1/G), A < 0 diminue 1/G**. Pour φ = ε cos kx, ⟨|∇φ|²⟩ = ε²k²/2, donc A = 2A₂ si Ā(k) = ΔE/(Vε²) = A₀ + A₂k² + … ; G_ind = (d²c³/ħ)/(16πA₂), soit κ = 1/(16A₂) dans G = κd²c³/(πħ).

## Q1 — Théorème de concavité [D]
Si H(φ) = H₀ + Σ_x φ_x h_x est linéaire en φ, l'énergie fondamentale E₀(φ) = min_ψ ⟨ψ|H(φ)|ψ⟩ est un minimum de fonctions affines de φ : elle est **concave**. Sa hessienne est négative : ΔE_vac ≤ 0 au second ordre pour tout profil, donc A ≤ 0. **Tout couplage de la mer linéaire dans le potentiel (lapse seul) induit un 1/G négatif** : il ne peut pas créer une gravitation attractive, il ne peut que renforcer une gravitation existante (G_eff = G₀/(1 − 8πG₀|A|) > G₀). Pour (A) de plus, un φ uniforme multiplie H par (1 + φ) sans changer les états : A₀ = 0 exactement.

## Q2 — Calcul [N]
Contrôle : l'énergie de la mer sur réseau L = 24 × 24² redonne −2Σ_p E(p) à la précision machine (−33 131,5951…). Linéarité vérifiée (ε = 1e-3 et 2e-3, écart relatif < 5e-5). Réseau L = 48, grille transverse 24², n = 1–4 (k = 2πn/L), ajustement Ā = A₀ + A₂k² + A₄k⁴ :

| M/b | couplage | A₀ | A₂ | κ = 1/(16A₂) |
|---|---|---|---|---|
| 1 | (A) lapse | ~1e-7 (bruit d'ajustement ; 0 exact) | −4,9e-6 | −1,3e4 |
| 0,1 | (A) | ~2e-6 | −1,30e-4 | −480 |
| 0,01 | (A) | ~3e-6 | −1,61e-4 | −390 |
| 1 | (B) N/a, f(φ moyen) | −2,02 | +0,161 | +0,39 |
| 0,1 | (B) | −2,38 | +0,198 | +0,32 |
| 0,01 | (B) | −2,39 | +0,198 | +0,32 |

**Le signe positif de (B) est un artefact de discrétisation** (M/b = 0,1) :

| variante du lien en (B) | A₀ | A₂ |
|---|---|---|
| f((φ_x + φ_{x+1})/2) (B) | −2,383 | +0,198 |
| √(f(φ_x) f(φ_{x+1})) | −2,383 | +0,198 |
| (f(φ_x) + f(φ_{x+1}))/2 | −2,383 | **−5,3e-4** |
| linéarisé, 1 + 2φ (moyenne des deux sites) | −4,4e-3 | **−5,3e-4** |

Le A₂ positif de (B) vaut ≈ |A₀|/12 : c'est le terme uniforme A₀ (le vide qui veut changer d'échelle) lu à travers la moyenne des deux bouts du lien (cos²(k/2) ≈ 1 − k²/4), non une réponse en gradient. Selon que l'on moyenne φ ou f(φ), le signe change. La réponse en gradient propre est négative (−5,3e-4), comme celle du lapse seul.

**Le terme uniforme A₀ ≈ −2,4** (en ħc/d⁴ par ε²) est la pression du vide : la mer de Dirac abaisse son énergie si l'on change l'échelle spatiale. À grande longueur d'onde il domine tout terme en k², et rend le potentiel instable : c'est la constante cosmologique induite.

## Q3 — Énergie du vide [Ca]
Énergie de la mer à l'ordre zéro : E₀/V = −2⟨E⟩ ≈ −3,8 ħc/d⁴ (M/b = 0,1). Si d était fixé à quelques ℓ_P, c'est ~1e112–1e113 J/m³, contre ε_Λ ≈ 6e-10 J/m³ : un rapport ~1e122, le problème de la constante cosmologique.

## Q4 — Lecture [I]
- **Signe** : la mer de l'octet couplée au potentiel newtonien diminue 1/G (théorème pour tout couplage linéaire ; calcul pour les variantes non linéaires sans artefact). Elle **renforce** une gravitation existante, elle ne la **crée** pas. C'est précisément le comportement d'une polarisation gravitationnelle : la v26 l'utilise déjà (les rotors ajoutent le champ fantôme). Le signe positif covariant de Sakharov ne peut venir que de termes que ce calcul statique ne contient pas (métrique spatiale traitée de façon covariante, dynamique, mode de spin 2), et il dépend de la régularisation.
- **Valeur** : |κ| ~ 300–500 pour la réponse en gradient propre (si le signe était bon, d ≈ 0,1 ℓ_P).
- **Dépendance à la prescription** : forte pour le terme en k² dès que la métrique spatiale entre de façon non linéaire ; le résultat signé robuste est le théorème de concavité.

## Verdict E
- **C1** : (A) G induit négatif [D] ; (B) positif seulement par un artefact de moyenne des liens, négatif sinon [N].
- **C2 : NON.** Aucun couplage motivé ne donne G_ind > 0 avec κ d'ordre un dans ce calcul statique.
- **C3** : énergie du vide induite / ε_Λ ~ 1e122.
- **Conclusion** : sur réseau et en statique, la mer de l'octet ne fabrique pas G ; elle l'amplifie, ce qui est le rôle que la v26 donne déjà aux rotors. La gravitation induite de Sakharov, si elle s'applique, demanderait un calcul covariant et dynamique, et emporte avec elle le problème de la constante cosmologique.

## Ce que le dossier ne doit pas affirmer
1. Que l'octet induit un G attractif (le seul signe positif est un artefact).
2. Que Sakharov est réfuté en général (le calcul est statique, sur réseau, sans mode de spin 2).
3. Que |κ| ~ 300–500 est une prédiction (prescription, signe faux).
4. Que l'énergie du vide est réglée.
5. Que l'amplification de G par les rotors est ici démontrée pour la loi de la v26 (lien qualitatif [I]).
