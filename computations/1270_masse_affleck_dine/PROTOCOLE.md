# 1270 — PROTOCOLE : la masse du boson fixée par l'abondance d'Affleck–Dine à M_UV = M_Pl,réd ?

Écrit le 20 décembre 2026, avant tout calcul. V lit ce fichier et V/CONTEXTE.md, rien d'autre du dossier (jamais E/).

## Idée à tester
Pour l'opérateur |Ψ|¹⁰/M_UV⁶, le nombre de quanta produit par entropie, n/s, ne dépend pas de m (puisque |Ψ_osc|⁸ ∝ H_osc² M_UV⁶ et T_osc² ∝ H_osc M_Pl). L'abondance observée fixe ρ_c/s = m · n/s. Si l'on pose que l'opérateur est exactement planckien, M_UV = M_Pl,réd = 2,435×10¹⁸ GeV, la masse du boson devient une prédiction : mc² = (ρ_c/s)/(n/s). Question : quelle masse, avec quelle incertitude, et est-elle dans la fenêtre observationnelle 2–3,4 eV (cœur 2,5–3 eV) ?

## Modèle (fixé ; unités naturelles ħ = c = k_B = 1)
- Champ complexe Ψ = φ₁ + iφ₂, lagrangien L = ½|∂Ψ|² − V, avec
  V = ½(m² − c_H H²)|Ψ|² + |Ψ|¹⁰/M⁶ + (A m /(6M³))(Ψ⁶ + Ψ*⁶),  M ≡ M_UV.
- Ère radiative, H = 1/(2t), g_* = g_*s = 106,75 (Modèle standard seul ; Ψ n'est pas thermique). Le terme c_H H² est gardé tout le long [P].
- Départ : solution d'attraction en module (R⁸ ≈ c_H H² M⁶/10 au départ, à H_i ≫ m) et phase θ₀. La phase θ₀ est celle que l'inflation a fixée (dossiers 889–890) ; ici c'est un paramètre, balayé uniformément sur une période (0, π/3).
- Grille : c_H ∈ {1, 3, 10} ; A ∈ {0,1 ; 0,3 ; 1} ; θ₀ : au moins 24 valeurs.
- Ce qui compte pour la masse volumique d'aujourd'hui : **tous les quanta** (les deux signes de charge), aucun canal d'annihilation n'étant connu hors des domaines [P]. Variante à rapporter : si seule la charge nette survivait.

## Grandeurs à calculer
1. K ≡ n/s (nombre total de quanta par entropie) à M_UV = M_Pl,réd, après la fin de l'oscillation non linéaire (ρ a³ constant à 10⁻³ près), pour chaque (c_H, A, θ₀).
2. ε = charge nette / nombre de quanta.
3. ρ_c/s aujourd'hui, à recalculer à partir de Planck 2018 (Ω_c h² = 0,120, entropie d'aujourd'hui).
4. m_préd = (ρ_c/s)/K : médiane, extrêmes, et dépendance en c_H, A, θ₀. Variante « charge nette seule » : (ρ_c/s)/(εK).
5. Systématiques : m ∝ (M_Pl,réd/M_UV)^{3/2} (donner m pour M_UV = M_Pl = 1,221×10¹⁹ GeV) ; sensibilité au départ H_i (au moins deux valeurs, par exemple 30 m et 100 m) et à g_*.
6. Contrôle de la formule de l'article, n/s ≃ 0,38 N_q (M_UV/M_Pl,réd)^{3/2} avec N_q ≃ 0,13–0,38, et de T_osc ≃ 24–26 TeV à 2,5–3 eV.

## Critères (fixés avant calcul)
- **Masse dérivée** : à M_UV = M_Pl,réd, pour tout c_H ∈ [1, 10], A ∈ [0,1 ; 1] et toute phase θ₀ hors d'un voisinage de mesure ≤ 10 % des phases de couple nul, m_préd varie d'un facteur ≤ 2 et recouvre 2–3,4 eV.
- **Compatible, non dérivée** : la plage recouvre 2–3,4 eV mais varie de plus d'un facteur 2, ou dépend surtout de θ₀ ou de A.
- **Échec** : la plage exclut 2–3,4 eV.
- Dans tous les cas, écrire franchement que le résultat repose sur M_UV = M_Pl,réd [P] et sur c_H en ère radiative [P, origine ouverte].

## Livrables
- E : code et sorties dans E/ ; V : rapport V/V_1270.md, scripts V/v1270_*.py et sorties.
- Statuts : [D] démontré, [C] calculé et recalculé indépendamment, [Ca] calculé une fois, [N] numérique, [P] posé, [O] ouvert.
- Ne rien forcer.
