# 1259 — PROPOSITIONS (dictionnaires GKR ↔ BCS), écrites AVANT tout calcul de comparaison

Horodatage : 2026-12-20 12:47 UTC (sortie de `date -u` juste avant l'écriture). Aucun script de comparaison n'a encore été écrit ni lancé. Les seuls nombres utilisés ici sont ceux déjà imprimés dans CONTEXTE.md, CONTEXTE_HE3.md et la v27 (table des symboles). Rédigé par V, sans lecture d'aucun dossier E/.

## 0. Ce qui est déjà posé dans la v27 (à ne pas redécouvrir)
- v27, tableau « Dictionnaire GKR ↔ supraconducteur » : Π(λ) ∝ H² ↔ **énergie de Zeeman** (limite de Pauli–Clogston) [I] ; K_u ↔ métrique de Fubini–Study [D] ; loi des rotors ↔ équation de gap à point de Dirac, couplage critique [D].
- Π₀ n'est pas libre : Π₀ = (P/2)λ_kh 9H²/c², donc fixé par α (posé, 3×10⁻⁶) et H. σ* et K_u sont **ajustés** [A].
- Conséquence pour le comptage : les cibles réellement « à dériver » sont σ* et K_u ; Π₀ est à dériver au sens où α l'est.

## 1. Données BCS / ³He utilisées (à vérifier en ligne ensuite)
f_c = N(0)Δ²/2 ; Δ = 1,764 k_BT_c ; ΔC/C_N = 12/7ζ(3) = 1,43 ; ξ₀ = ħv_F/πΔ (Pippard) ou ħv_F/2πk_BT_c (convention ³He) ; coefficients de gradient de ³He en couplage faible K₁ = K₂ = K₃ ; β₁:β₂:β₃:β₄:β₅ = −1:2:2:2:−2 ; gaz de Fermi libre N(0) = 3n/(4E_F) par spin ; vitesse critique de Landau v_L = Δ/p_F ; densité superfluide ρ_s = ρ à T = 0 ; côté BEC du croisement : énergie de condensation par fermion → E_b/2.

## 2. Les dictionnaires proposés (motivation physique, entrées, sorties)

### P1 — « Clogston prolongé » (prolonge le tableau de la v27)
- Π(1) = Π₀/2 ↔ énergie de Pauli N(0)h² ; h ↔ ħ·g·K, K = 3H (la dilatation des tranches tient le rôle du champ de spin).
- σ*²ρ (chaleur latente par volume) ↔ énergie de condensation N(0)Δ²/2.
- K_u ↔ coefficient de gradient GL ; ℓ = √(K_u/Π₀) ↔ ξ.
- Motivation : reproduit déjà les seuils 1 : ½ : ¼ (Clogston–Sarma) ; caractère du premier ordre (quartique négative) ↔ régime de Pauli sous le point tricritique.
- Entrées micro : N(0), Δ, h (donc g), v_F. Sorties : Π₀, σ*², K_u (ℓ). Test structurel prévu : en BCS, l'énergie de Pauli **et** l'énergie de condensation sont toutes deux ∝ N(0), donc le seuil h_c = Δ/√2 est indépendant de la densité ; en GKR le coût Π₀ ne dépend pas de ρ et le gain ∝ ρ. Je m'attends à une incompatibilité de lois d'échelle, à vérifier.

### P2 — « Condensat du vide détruit dans le domaine »
- Le fond non polarisé (λ = 0) est la phase condensée ; un domaine actif est une région où ce condensat du vide est détruit (cœur normal de type I).
- Π₀ ↔ énergie de condensation du vide N_v(0)Δ_v²/2 avec Δ_v = g ħH (gap fixé par l'expansion : c'est la lecture « Π₀ ∝ H² » du protocole, signe corrigé : un coût d'activation = une condensation perdue).
- K_u ↔ raideur GL du vide ; ℓ ↔ ξ_v = C ħv_v/Δ_v, v_v ∈ {c (vitesse UV du mode d'horloge), σ*, …}, C nombre BCS (1/π, 1/(2π·1,764), …).
- σ*² ↔ énergie de brisure de paires du vide par unité de masse de charge (la charge agit comme impureté/champ destructeur).
- Entrées : N_v(0), g, v_v (C fixé par la convention BCS). Sorties : Π₀, K_u (ℓ), σ* non prédit (paramètre de couplage charge–vide). Une prédiction n'existe que si v_v et g sont fixés indépendamment ; alors ℓ = (C/g)·v_v/H est une **prédiction** de K_u à comparer à la fenêtre k ∈ [0,125 ; 0,42] (ℓ = 349√k kpc). Attention 1243 : sans v_v et g fixés ailleurs, c'est K_u réécrit.

### P3 — « Porteurs en BCS de couplage faible » (la charge, m c² ≈ 1 eV, ou ses constituants, forment un superfluide de Fermi apparié)
- n = ρ/m ; gaz de Fermi libre (v_F, N(0) fixés par n et m).
- σ*² ↔ énergie de condensation par unité de masse f_c/ρ = (3/4)(Δ/p_F)², soit σ* = (√3/2) v_L : la chaleur latente est le carré de la vitesse critique de Landau (lecture physique : la bascule galaxies/groupes à dispersion fixée ↔ destruction de l'appariement au-delà d'une vitesse critique).
- K_u ↔ raideur GL des porteurs (∝ N(0)ħ²v_F²/T_c², ou raideur de phase ħ²n_s/4m) ; ℓ ↔ ξ₀ des porteurs.
- Π₀ : hors dictionnaire (reste khronométrique).
- Entrées : m, Δ (n donné par le profil). Sorties : σ* (si Δ fixé), K_u, ℓ. Tests prévus : (a) σ* constant exige Δ ∝ p_F ∝ ρ^{1/3}, à comparer aux lois de gap connues ; (b) Δ/E_F à ρ_nais (couplage faible ?) ; (c) ordre de grandeur de ξ₀ et de ħ²n/m face à ℓ et K_u.

### P4 — « Côté BEC du croisement » (paires serrées ; la v27 classe déjà la paire de trios côté BEC [I])
- σ*² ↔ E_b/(2m) (énergie de liaison par unité de masse : constante, indépendante de ρ, comme σ*²).
- K_u ↔ raideur de phase ħ²n_s/(4m) (forme de Fubini–Study de 1244) ; ℓ ↔ longueur de cicatrisation.
- Π₀ : hors dictionnaire.
- Entrées : m, E_b (taille de paire a = ħ/√(mE_b)). Sorties : σ* (si E_b fixé), K_u. Test : amplitude de K_u ; position de ρ_nais par rapport au recouvrement des paires (k_F a ~ 1) — à traiter comme candidat à la numérologie (dépend de m posé).

### P5 — « Paramètre d'ordre tensoriel A_{αi} » (³He proprement dit : rapports sans dimension)
- Le champ d'état u (ou la polarisation X ∥ q̂) est l'amplitude d'un paramètre d'ordre p à axe orbital ; l'énergie de gradient est K₁∂_iA*∂_iA + K₂∂_iA*_{αi}∂_jA_{αj} + K₃∂_iA*_{αj}∂_jA_{αi}, K₁ = K₂ = K₃ (couplage faible).
- Ce dictionnaire ne fixe aucune échelle, mais il **prédit un rapport sans dimension** : raideur transverse / raideur longitudinale par rapport à l'axe d'ordre. Phase polaire (axe réel = q̂) ; phase A (l̂ = q̂) ; phase B (isotrope). À confronter au k_⊥ ≥ 0,23–0,29 demandé par 1255.
- β₁…β₅ en couplage faible : signe de la quartique à confronter au premier ordre de la sélection GKR (β/2 = −Π₀ − q²/8πG).

## 3. Règle de comptage annoncée avant calcul
Une relation compte comme **prédiction** seulement si toutes ses entrées micro sont fixées par une physique indépendante déjà dans la GKR (c, ħ, G, H, a₀, m c² = 1 eV, ρ_crit) ou par un nombre pur de BCS, sans ajustement sur la grandeur prédite. Toute combinaison numérique essayée est consignée dans le script (liste exhaustive) et l'estimation anti-numérologie compte **toutes** les combinaisons essayées, pas seulement les « bonnes ».

## 4. Pronostic écrit avant calcul (pour juger honnêtement ensuite)
Je m'attends à : (i) zéro dérivation de σ*, K_u ou Π₀ par P1–P4, faute d'une échelle micro indépendante (3 entrées BCS ↔ 3 cibles = ajustement) ; (ii) des incompatibilités de lois d'échelle en ρ (P1, P3) ; (iii) P5 seul pourrait livrer un nombre pur pertinent (pour K_⊥/K_u, pas pour K_u lui-même).
