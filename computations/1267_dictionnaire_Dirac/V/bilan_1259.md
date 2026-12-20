# 1259 — BILAN : dériver K_u, Π₀ et σ* par un dictionnaire BCS à paramètre d'ordre tensoriel (³He)

20 décembre 2026. Mode à temps limité : le rapport de V (V/V_1259.md, V/PROPOSITIONS.md écrit à 12:47 UTC avant les scripts de 12:50, v1_dictionnaires.py, v2_fenetre.py et sorties) tient lieu d'analyse. E l'a relu et a contrôlé Π₀ = 1,5 λ_kh ρ_crit c² (ρ_crit c² = 7,67×10⁻¹⁰ J/m³ pour H₀ = 67,4 ⇒ λ_kh = 3,0×10⁻⁶, dans la fenêtre α ∈ [3 ; 5]×10⁻⁶).

## Verdict
**Aucun des cinq dictionnaires GKR ↔ BCS ne dérive K_u, Π₀ ou σ*.**

## Détail
- **Comptage [D]** : trois échelles BCS (N(0), v_F, Δ) contre trois constantes GKR, c'est un ajustement. Π₀ n'est pas libre (fixé par α et H) ; Π₀/(ρ_nais σ*²) et K_u/(ρσ*²ℓ²) sont des définitions.
- **P1 (Clogston/Zeeman de la v27) [D]** : lois d'échelle en densité incompatibles (rapport gain/coût indépendant de ρ en BCS, ∝ ρ en GKR) ; quartique GKR négative contre β positifs en couplage faible.
- **P2 (Π₀ = condensation du vide perdue) [N]** : avec v = c, il manque un facteur ≥ 119 sur ℓ ; avec v = σ*, retour au piège de 1243 ; le meilleur accord apparent (332 kpc) donne k = 0,905, hors fenêtre 1247.
- **P3 (porteurs de 1 eV en BCS) et P4 (côté BEC) [N, C]** : à ρ_nais, Δ/E_F = 0,99 (pas de couplage faible) ; ℓ/ξ₀ = 1,6×10²⁶ ; K_u/(ħ²n/4m) = 8×10⁵¹ (échec du type 1244) ; dans les galaxies les paires se recouvrent.
- **Anti-numérologie [N]** : 150 + 25 combinaisons (P2), 2 460 monômes (grille globale) ; 3,9 % des candidats entre 1 kpc et 1 Gpc tombent à ±15 % de 349 kpc ; le nombre d'accords observés (5) est celui du hasard.

## Ce qui manque (une échelle par cible)
- K_u : une vitesse propre du milieu 10²–10⁴ fois sous c (ou un gap ≈ 10³ ħH) et une raideur indépendante de ρ ;
- σ* : une énergie de liaison par porteur ≈ 6,8×10⁻⁷ eV à 1 eV, que H_cell ne fixe pas ;
- Π₀ : la valeur de α.

## Seul apport net — pour la question de K_⊥ (1255, 1258)
³He fixe le **signe** de la raideur transverse selon la phase (régime GL, K₁ = K₂ = K₃) :
- phase polaire (axe orbital réel = q̂, plongement naturel d'un vecteur radial) : **k_⊥ = −2/3**, mauvais signe ;
- phase A avec l̂ = q̂ : **k_⊥ = +1** (> 0,29), mais au prix d'un ordre orbital chiral nouveau et d'un hérisson de l̂ (Mermin–Ho, de mémoire).
[D dans le dictionnaire, I pour l'identification.]

## Références
Vérifiées : BCS 1957 (Phys. Rev. 108, 1175) ; Leggett 1975 (RMP 47, 331) ; Vollhardt–Wölfle 1990 ; β_i et K_i de couplage faible (arXiv:0711.3225, 1908.04190). De mémoire : 1,764 ; 12/7ζ(3) ; Mermin–Ho.
