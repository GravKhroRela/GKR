# 1219 — PROTOCOLE (temps limité) : un terme de bord (couche dipolaire) peut-il tenir la paroi ?

Écrit le 18 décembre 2026, avant tout calcul. Accord de l'auteur (« va y »).

## Point de départ
- 1215–1218 (V) : pour toute sphère stationnaire, Π(λ_c) + 2K_u∫u′²/r dr + C − J_c = 0 ; aucune voie interne ne fournit le gain manquant : ≥ 1,6–1,8 Π₀ en paroi large (R_h ≈ 480–550 kpc), 13–17 Π₀ à R_h ≈ 230–300 kpc, 55–76 Π₀ en paroi mince à r_ex (Voie lactée, M_b = 6e10 M☉). Π₀ = (P/2)λ_kh 9H²/c² = 3,45e-15 J/m³. La chaleur latente (gain ∝ ρλ) s'élimine du bilan ; l'horloge ne fait que la pénalité ; la pression du halo extérieur est insuffisante.
- Cahier des charges (discussion avec l'auteur, 18 déc.) : l'ingrédient manquant ne doit agir ni sur la charge à l'intérieur du domaine (la loi), ni sur le fond (la sélection), ni sur la raideur des rotors (la criticité ε_G ≲ 1e-4). Seule région restante : la paroi, où λ varie. Analogue : les charges liées de surface d'un diélectrique polarisé, σ_b = P·n.
- Remarque préalable (E, avant calcul) : un terme linéaire en ∇λ s'intègre par parties, G q̂·∇λ = ∇·(λG q̂) − λ∇·(G q̂) ; il équivaut donc à un terme de volume −λ∇·(G q̂). Pour G ∝ q (q le champ propre de la charge du domaine), ∇·q = 4πGρ_c : le terme est une chaleur latente de plus, qui s'élimine (1216). Pour G ∝ q², le terme de volume s'annule là où q ∝ 1/r (zone plate de la loi). À vérifier.

## Classe de termes testée
Densité d'énergie e_d = −(1/4πG) G(q, λ) q̂·∇λ, où q = 4πG|P_c,k| est le champ propre de la charge du domaine k (pas le champ total : pas d'effet du champ extérieur), et G une fonction de dimension (accélération)²·longueur construite avec les échelles de la théorie (a0, q, K_u, ℓ de paroi…) et un seul coefficient sans dimension.

## Questions
- **Q0 (D, N)** : la cohésion de la v26, −(κ/2)4πGλ|DX|² avec X = P_vac + λP_c, contient déjà à la paroi des termes croisés linéaires en ∇λ (entre λDP_c et P_c⊗Dλ). Les écrire et chiffrer leur poussée pour κ = 0,1 kpc² (1216 avait κ = 0).
- **Q1 (D)** : étendre l'identité de paroi de 1216 au terme e_d ; montrer par intégration par parties ce que vaut chaque forme de G (volume + bord) ; établir que G ∝ q équivaut à une chaleur latente et s'élimine ; trouver les formes de G dont la poussée vers l'extérieur survit au bilan complet (équation de u ET équilibre de la charge).
- **Q2 (N)** : pour les formes retenues, quel coefficient faut-il pour fournir le gain manquant de la Voie lactée (paroi large, R_h ≲ 550 kpc ; et paroi plus proche si possible) ? Ce coefficient est-il « naturel » (d'ordre un dans les unités de la théorie) ?
- **Q3 (contrôles)** : (a) loi à l'intérieur : force sur la charge et source dans l'équation de u en volume, écart de log g < 0,01 dex entre 10 et 100 kpc ; (b) fond cosmique : aucun effet (q = 0) ; (c) criticité : U''_pol(0) inchangé ; (d) seuils de sélection des groupes et amas, satellites et galaxies membres d'amas ; (e) stabilité : un terme qui rend la tension effective de la paroi négative rend la paroi instable aux ondulations (fragmentation du domaine) — vérifier ; (f) principe d'équivalence (le terme ne lit que le champ propre du domaine).

## Critères (fixés maintenant)
- C1 : identité étendue écrite ; la forme G ∝ q est bien une chaleur latente (OUI/NON).
- C2 : une forme de G, avec un seul coefficient d'ordre naturel, fournit le gain manquant d'une paroi large de la Voie lactée (OUI/NON) ; sinon, coefficient requis.
- C3 : contrôles (a)–(f) satisfaits (OUI/NON).
- Verdict favorable seulement si C2 et C3 sont OUI pour la même forme.

## V
Agent indépendant, code propre, ne lit jamais E/. Pas d'E séparé (temps limité) : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
