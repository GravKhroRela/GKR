# 1104 — Lentilles faibles : les couches de transition épaissies par K_u touchent-elles la loi ?

Écrit avant tout calcul, le 9 décembre 2026, en autonomie.

## Contexte
L'article v26 donne K_u ≈ 6,1e12 M⊙(km/s)²/kpc (V_∞ ≈ 16,5 km/s), et le champ d'état s'annule au bord du domaine. La transition s'étend sur ≈ 4,4 (V_∞/V) r (1102, V). L'article compare la théorie aux lentilles KiDS-1000 (Mistele et al.) :
- sous 300 kpc, la théorie fait jeu égal avec la loi ;
- au-delà, elle décroche déjà, à cause de l'épuisement de la charge (r_ex ≈ 250, 260, 450–540 kpc pour M_b = 3e9, 3e10, 1e11 M⊙).
Question : la région où λ < 1 empiète-t-elle sur la zone où la loi est lue (≲ 300 kpc, et à l'intérieur de r_ex) ?

## Modèle (une galaxie isolée par tranche de masse)
- M_b = 3e9, 1e10, 3e10, 6e10, 1e11 M⊙ (les tranches de KiDS vont de ~3e9 à ~1e11).
- Halo hérité : M200 tiré de M* (relation de Kravtsov et al. 2018, M_b = 1,4 M* pour M* > 1e10 et 2 M* en dessous), c200 de Dutton–Macciò, charge = 0,84 × NFW.
- Bord du domaine : ρ_charge = 12,55 ρ̄_c.
- Champ de la charge q = G M_c(<r)/r² (domaine borné). Énergie de 1103 avec la pénalité relaxée, u = 0 au bord, K_u de v26 (et ×0,7, ×1,4 pour la sensibilité).
- On calcule λ(r) et r_0,9, le rayon où λ passe sous 0,9.

## Questions
- Q1. Valeurs de r_0,9 et de λ(100, 200, 300, 500 kpc) pour chaque masse.
- Q2. Position de r_0,9 par rapport à r_ex (épuisement, valeurs de l'article) et par rapport à 300 kpc.
- Q3. Effet sur la loi là où λ < 1. Pour une charge au repos, l'équilibre g_b + p = λ 𝒰1'(λp) n'existe que si λ dépasse un seuil :
  - calculer le champ obtenu en fonction de λ ;
  - en déduire l'effet sur la vitesse circulaire de lentille à 300 kpc.
- Q4. Le chiffre de l'article (déficit de 4,6σ au-delà de 300 kpc) change-t-il, en ordre de grandeur ?

## Critères
- OUI : r_0,9 ≥ min(r_ex, 300 kpc) pour toutes les masses : rien ne change là où la loi est lue.
- PARTIEL : r_0,9 compris entre 150 kpc et ce minimum pour une partie des masses.
- NON : r_0,9 < 150 kpc pour au moins une tranche de KiDS.
