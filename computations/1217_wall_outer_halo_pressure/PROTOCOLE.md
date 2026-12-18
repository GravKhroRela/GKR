# 1217 — PROTOCOLE (temps limité) : la pression du halo extérieur peut-elle tenir la paroi ?

Écrit le 18 décembre 2026, avant tout calcul. Accord de l'auteur (« va y »).

## Point de départ
- 1216 (V) : pour toute sphère stationnaire, F ≡ Π(λ_c) + 2K_u∫u′²/r dr + C − J_c = 0, avec C ≥ 0 (champ propre non compensé) et J_c = ∫ρ(𝒱′(q) − g_b)dr ; la chaleur latente s'élimine ; au-delà de r_ex, J_c ≤ 0, donc F > 0 : aucune paroi ne tient. Gain manquant pour la Voie lactée : ≥ 1,6–1,8 Π₀ (paroi large, R_h ≈ 480–550 kpc), 13–17 Π₀ (R_h ≈ 230–300 kpc), 55–76 Π₀ (paroi mince à r_ex). Π₀ = (P/2)λ_kh 9H²/c² = 3,45e-15 J/m³ = 5,10e7 M☉(km/s)²/kpc³.
- 1215 (V) : la charge extérieure a été traitée comme une poussière froide (pression nulle) ; « en dynamique il faudrait 140–440 ρ̄ au bord, ou un apport de 1,4–6,5e11 M☉/Gyr ».
- Article v26 : la chaleur latente L_sel = λ_tot ρ_𝒲 σ*² lit la densité totale de charge ; décision du 18 déc. : étiquettes de domaine ; la charge non étiquetée n'est pas soutenue et n'a pas de collisions avec la charge étiquetée.

## Idée testée
Hors du domaine, la charge est le reste du halo hérité : virialisée, de dispersion σ_h ~ V/√2, elle a une pression (flux d'impulsion). Si elle sent la marche de chaleur latente, la paroi reçoit d'elle une force vers l'extérieur. Mais la même marche l'attire dans le domaine et l'y concentre (facteur de Boltzmann ~ exp(σ*²/σ_h²)) : cette masse non soutenue s'ajoute au champ et peut casser la loi.

## Questions
- **Q1 (D)** : étendre l'identité de 1216 à une seconde composante de charge, non étiquetée, sans collisions, de dispersion σ_h(r) et d'anisotropie β(r), en équilibre de Jeans dans le potentiel total et la marche −σ*²λ. Deux lectures de la chaleur latente : (L1) elle lit toute la densité (v26) ; (L2) elle ne lit que la charge étiquetée. Écrire le terme P_ext que la composante chaude apporte au bilan, et montrer qu'il redonne 1216 quand elle disparaît.
- **Q2 (N)** : Voie lactée (M_b = 6e10 M☉ ; halo hérité réaliste, M200 ≈ 1–1,5e12 M☉, concentration de Dutton–Macciò, à préciser) : avec la charge hors du domaine prise comme la queue de ce halo (densité et σ_h de Jeans), P_ext atteint-il F pour une paroi à r ≥ r_ex (≈ 180 kpc), en paroi mince et en paroi large ? Contrôle rapide de la pression dynamique de l'accrétion (taux cosmologique réaliste).
- **Q3 (N)** : coût sur la loi. En L1, quelle masse non soutenue s'accumule dans le domaine, et de combien déplace-t-elle log g à 10, 30, 100 kpc, comparé au biais et à la dispersion de la relation de SPARC (−0,012 et 0,13 dex) ? En L2, reste-t-il une force sur la paroi ?

## Critères (fixés maintenant)
- C1 : identité étendue écrite, réduite à 1216 sans composante chaude (OUI/NON).
- C2 : P_ext ≥ F pour une paroi à r ≥ r_ex, au moins pour une paroi large (OUI/NON), chiffres à l'appui.
- C3 : la masse non soutenue accumulée déplace log g de moins de 0,05 dex entre 10 et 100 kpc (OUI/NON).
- Verdict favorable seulement si C2 et C3 sont OUI dans la même lecture (L1 ou L2).

## V
Agent indépendant, code propre, ne lit jamais E/. Pas d'E séparé (temps limité) : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
