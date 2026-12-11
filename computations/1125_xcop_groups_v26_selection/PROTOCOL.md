# Dossier 1125 — X-COP et groupes X avec la sélection v26 (analytique d'abord)

Écrit le 11 déc. 2026, avant tout calcul. E = Claude (E/), V = vérificateur indépendant (V/, ne lit jamais E/).
Seul juge : les observations. Aucune comparaison à d'autres théories ne sert de critère.

## Idée (test non circulaire)
En v26, un point est soit polarisable (la charge porte exactement le champ fantôme : la masse suit la loi), soit non polarisable (charge ordinaire, quantité libre). Pour chaque objet et chaque rayon :
- **observé « à la loi »** si M_obs/M_loi ∈ [1/1,3 ; 1,3] (marge pour Υ et le profil de gaz), **« au-dessus »** si > 1,3, **« au-dessous »** si < 1/1,3 ;
- **état non polarisable stable** si E'(0) = [𝒰1(q_d) + q_d²/2]/4πG − ρ_d σ*² + pen_naiss ≥ 0, avec la charge DES DONNÉES (ρ_d, q_d = G M_c/r², M_c = M_obs − M_b) ; forcé si q_d ≥ a0 ;
- **état polarisable stable** si E'(1) = [𝒰1(q_φ) − q_φ²/2]/4πG − ρ_φ σ*² + pen_ret ≤ 0, avec la charge FANTÔME de la loi (q_φ solution de 𝒱'(q_φ) = g_b, ρ_φ = div q_φ /4πG) ;
- préférence globale : signe de Δ = 𝒰1(q)/4πG − ρσ*² + pen_coex pour chacune des deux charges.
pen_naiss / pen_coex / pen_ret = 25,1 / 12,6 / 6,3 × ρ̄_c σ*² (ρ̄_c = 0,26 ρ_crit, h = 0,7).
**Contradiction** : observé « au-dessus » alors que l'état non polarisable est instable (la v26 imposerait la loi) ; ou observé « à la loi » alors que l'état polarisable est instable ET l'état non polarisable stable avec une charge de données ≈ fantôme. Un état « au-dessous » de la loi est une contradiction s'il est polarisable-stable seulement (charge manquante).

## Constantes et loi
a0 = 3493 (km/s)²/kpc, σ* = 248 km/s, G = 4,30091e-6. 𝒰1(p) = p²[4(2+s)/(3(1+s)²) − 1/2], s = √(1 − p/a0). 𝒱'(p) = 2p[(1 − p/a0)^(−1/2) − 1] ; loi : g = g_b + q, 𝒱'(q) = g_b (symétrie sphérique).

## Données (dépôt GravKhroRela/GKR, data/)
- X-COP : `astro/content/07_clusters_groups_xcop/xcop_eckert19.csv` (Eckert+19, Ettori+19) : NFW (c200, R200), M_HSE500/200, f_gas500/200 ; f_* = 0,012 (R500), 0,010 (R200).
- Groupes : `web/gastaldello07_table4.csv` (16 groupes, NFW c_D, r_D, M_D à Δ ; f_gas à r_D ; L_K de la galaxie centrale).
- Hypothèses déclarées (variantes obligatoires) : gaz f_gas(r) = f_D (r/r_D)^β, β ∈ {0 ; 0,4} ; galaxie centrale Hernquist, M_* = Υ_K L_K, Υ_K ∈ {0,6 ; 1,0}, R_e = 4 kpc (M_*/1e11)^0,8 × {0,67 ; 1,5} ; masse totale = NFW publié.

## Tests et critères (fixés)
- **C1 (X-COP, état)** : aux rayons 0,1, 0,2, 0,5, 1 R500 et R200, les 12 amas doivent être « au-dessus » ET non polarisables stables. OUI si 12/12 à tous les rayons, PARTIEL si ≥ 10/12, NON sinon.
- **C2 (X-COP, niveau)** : en phase non polarisable avec la fraction cosmique, M_dyn = M_b/(f_b,cos Y_b), M_b = (f_gas + f_*)M_HSE, f_b,cos = 0,156, Y_b = 0,94 (R500) et 0,96 (R200) (posés, P). OUI si ⟨M_dyn/M_HSE⟩ ∈ [0,9 ; 1,15] aux deux rayons.
- **C3 (groupes, cohérence)** : aux rayons 0,05, 0,1, 0,2, 0,5, 1 R500 : nombre de couples (groupe, rayon) en contradiction dans TOUTES les variantes (contradiction robuste). OUI si 0, PARTIEL si ≤ 2 groupes touchés, NON sinon.
- **C4 (groupes, seuil)** : masse M500 au-dessus de laquelle tous les groupes sont « au-dessus » et non polarisables stables ; compatibilité avec le seuil de sélection (~1–2,5e13).
- Verdict global : OUI si C1–C3 OUI ; PARTIEL si un PARTIEL ; NON si un NON.
