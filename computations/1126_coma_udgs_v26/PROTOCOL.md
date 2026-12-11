# Dossier 1126 — Galaxies ultra-diffuses de Coma face à la v26 (membres d'un amas figé)

Écrit le 11 déc. 2026, avant tout calcul. E = Claude (E/), V = vérificateur indépendant (V/, ne lit jamais E/). Seul juge : les observations.

## Prédiction v26 (dossier 1124)
- Coma est non polarisable. Un membre est polarisable si la phase non polarisable est instable dans son domaine [0, r_J] (problème radial de 1124 : E2[u] = ∫4πr²[(K_u/2)u'² + (π²/4)Δ_s u²]dr, Δ_s = 𝒰1(q_s)/4πG − (ρ_s + ρ_amas)σ*² + 12,6 ρ̄_c σ*², u(r_J) = 0), avec la charge du membre = charge fantôme de la loi (q_s solution de 𝒱'(q_s) = g_b, ρ_s = div q_s/4πG), tronquée à r_J.
- Polarisé : loi d'une galaxie isolée, g = g_b + q_s, sans effet du champ de l'amas (1124 Q3).
- Non polarisable : charge-poussière. Variante (a) masse héritée gelée en place (même profil que la loi, tronqué à r_J) ; variante (b) effondrement froid de la charge privée de soutien, modélisé par M_c(r) → M_c(2r) (contraction d'un facteur 2, borne haute).
- Les deux variantes de l'état non polarisable bornent la prédiction ; l'état polarisé est la prédiction centrale.

## Données
`data/freundlich22_table1.csv` (Freundlich+22, table 1 ; 11 UDG ; extraction ar5iv à contrôler). M_b = (M/L)·L (gaz négligé). Sérsic (R_e, n), déprojection de Prugniel–Simien. σ observée : dispersion effective (ouverture R_e) sauf `central=1` (ouverture 0,5 R_e).

## Constantes
a0 = 3493 (km/s)²/kpc (1,132e-10 m/s²), σ* = 248 km/s, K_u = 6,1e12 M☉(km/s)²/kpc, G = 4,30091e-6. 𝒰1, 𝒱' comme dans l'article. Coma : NFW, M200 ∈ {1,0 ; 2,0}e15 M☉ (référence 1,3e15), c200 = 4 ; distance 3D au centre = d_mean de la table (variante : d projetée). r_J : M_s(r_J)/r_J³ = (3 − γ)M_Coma(R)/R³ avec la masse du membre (baryons + charge).

## Calcul
Jeans sphérique, anisotropie β constante ∈ {0 ; +0,5}, dispersion le long de la ligne de visée pondérée par la luminosité dans l'ouverture.

## Critères (fixés)
- C1 (état) : nombre d'UDG polarisées (référence 1,3e15, d_mean), et sensibilité.
- C2 (accord, état prédit, β = 0) : χ² sur 11 UDG avec erreurs observées (et erreur de M/L propagée). OUI si χ² ≤ 20,4 (11 + 2√22) ; PARTIEL si ≤ 40 ; NON au-delà. Même calcul pour β = 0,5 (rapporté).
- C3 : nombre d'UDG à 1σ et à 2σ.
- C4 : l'effet du champ extérieur, s'il existait (lecture rejetée « soutien commun » : 𝒱'(q) = g_b + g_ext, g_ext = champ total de Coma à d_mean), dégrade-t-il l'accord ? (contrôle interne de la construction, pas un critère de verdict).
- Verdict : C2.
