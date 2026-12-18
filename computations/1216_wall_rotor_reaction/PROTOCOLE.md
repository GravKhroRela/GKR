# 1216 — PROTOCOLE (temps limité) : la réaction des rotors P(r) peut-elle tenir la paroi ?

Écrit le 18 décembre 2026, avant tout calcul. Accord de l'auteur (« oui pour tout »). Point de départ :
- 1215 (V) : force nette sur paroi + charge du bord, vers l'intérieur : [𝒱(q_L) + g_b(q_b − q_L)]/4πG + q_b²/8πG + Π(1) + P_Ku ; au bord, 𝒰1(q_b)/4πG + Π(1) + P_Ku ; recul en ~1 Gyr ; contrainte extérieure manquante ≈ 2,7–4e8 M☉(km/s)²/kpc³ à r_ex (≈ 5–8 D, D = 3,45e-15 J/m³).
- Note de l'auteur « Flux et occupations des six rotors » (R498–R499) : profil d'activité x(r), ℓ = √(K_u/D)/π = 111 kpc ; bilan radial exact K_u(u″ + 2u′/r) = x_u[D/(1+x)² − S(r) + P(r)], d'où ΔΠ = ∫_0^{x_c}[S − P − D/(1+x)²]dx = 2K_u∫(u′)²/r dr > 0 ; P(r) = n_ℓE_ℓ⟨K(z)⟩_r, force conjuguée à l'activité, mesurée dans l'état stationnaire du réseau ; calcul « à champ propre nul ».
- Remarque d'ordres de grandeur : l'énergie des rotors au bord (≈ 𝒰1(q)/4πG ≈ q²/8πG) est du même ordre que le terme d'autogravité non compensée q_b²/8πG.

## Questions
- **Q1 (D)** : écrire le bilan radial complet de la paroi en réunissant les deux calculs : champ d'activité u(r) (note de l'auteur) ET charge soutenue avec son champ propre (1215), dans une même énergie. Quelle est la condition d'existence d'une sphère stationnaire ?
- **Q2 (D)** : dans la v26, la force conjuguée à l'activité contient-elle déjà un terme qui dépend du champ propre (énergie de polarisation 𝒰1(q)/4πG libérée quand λ baisse, terme −λ²q²/8πG de l'énergie de sélection) ? Ce terme pousse-t-il vers l'extérieur ou vers l'intérieur ? Peut-il compenser q_b²/8πG ?
- **Q3 (N)** : pour un profil réaliste (Voie lactée, M_b = 6e10 M☉, K_u = 4e29 J/m, D = 3,45e-15 J/m³, σ* = 248 km/s), le bilan complet admet-il une sphère stationnaire avec r_paroi ≳ r_ex ? Sinon, quel profil de P(r) serait nécessaire et est-il compatible avec les bornes des rotors (énergie par cellule, saturation q < a0) ?

## Critères (fixés maintenant)
- C1 : bilan complet écrit, sans double comptage, et cohérent avec 1215 dans la limite de paroi mince (OUI/NON).
- C2 : un terme de la v26 (ou de la réaction des rotors) pousse vers l'extérieur avec l'ordre de grandeur requis (OUI/NON).
- C3 : une sphère stationnaire existe pour la Voie lactée avec r_paroi ≳ r_ex (OUI/NON) ; si NON, P(r) requis et sa compatibilité.

## V
Agent indépendant, code propre, ne lit jamais E/. Pas d'E séparé dans ce dossier à temps limité : le rapport de V tient lieu d'analyse, que E relira avant le bilan.
