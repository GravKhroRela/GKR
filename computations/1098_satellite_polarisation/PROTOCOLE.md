# 1098 — Le halo de charge d'un satellite est-il polarisé ?

Écrit avant tout calcul, le 9 décembre 2026.

## Pourquoi
D'après 1096, la cohésion porte des collisions entre quanta seulement là où λ(u) ≠ 0 (contact g = 4πGκλ³m²). Le décapage d'un satellite par collisions avec la charge de l'hôte (suite b de 1096) n'a donc de sens que si λ = 1 là où se trouve la charge du satellite, tout au long de son orbite. Il faut le vérifier avant de calculer quoi que ce soit sur le décapage.

## Règle de sélection utilisée (article v25, annexe C, sans modification)
Δ = 𝒰1(q) − ρ_W σ*² + (P/2) λ_kh K̄², avec 𝒰1(q) = (q²/4πG)[4(2+s)/3(1+s)² − 1/2], s = √(1 − q/a0), et B_q = q²/8πG, A = Δ + B_q.
- Un état non polarisable est instable si A < 0 (Δ < −B_q) : bascule spontanée.
- Un état non polarisable est métastable si 0 < A < B_q.
- Un état polarisable est instable si A > 2B_q.
- Pénalité dans une poche non polarisable : K̄ = 3H, soit (P/2)λ_kh 9H² = D = ρ_naiss σ*², avec ρ_naiss = 25,1 ρ̄_c (z = 0).
- σ* = 248 km/s, a0 = 1,132e-10 m/s², ρ̄_c = Ω_c ρ_crit (Ω_c h² = 0,12).

## Questions
- Q1. Le domaine polarisable de l'hôte (Voie lactée) couvre-t-il les orbites des satellites (péricentre et apocentre) ? On compare la densité de charge de l'hôte au seuil de coexistence 12,55 ρ̄_c et au seuil de retour 6,27 ρ̄_c, sur les orbites.
- Q2. Pour chaque satellite (8 sphéroïdes classiques, `data/astro/dsph_847.csv` ; Grand Nuage en plus) : marge de bascule spontanée M = ρ_W σ*² / (𝒰1(q) + B_q + D), au rayon de demi-masse et au péricentre. On prend q = champ interne + champ de l'hôte (alignés, borne haute du coût). On utilise ρ_W = densité moyenne dans r_1/2 (estimateur de Wolf, M = 3σ²r_1/2/G, r_1/2 = 4/3 r_h). Pour le champ de l'hôte, on prend un halo isotherme à V_c = 200 km/s ; on teste aussi 150 et 250 km/s.
- Q3. Hystérésis : un satellite né non polarisable (ou entré dans l'hôte non polarisable) peut-il le rester, c'est-à-dire se trouver dans la fenêtre 0 < A < B_q ? Et un satellite polarisable peut-il revenir à l'état non polarisable (A > 2B_q) ?
- Q4. Où un satellite n'est-il pas polarisé ? Cas q → a0 (cœurs d'amas, groupes massifs), et effet sur les collisions.
- Q5. Conséquence : le contact agit-il entre la charge du satellite et celle de l'hôte au même endroit (même λ) ? Lien avec la question ouverte des naines non polarisables (Draco, Ursa Minor, Sextans, Leo II).

## Critères
- OUI : M > 1 avec une marge d'au moins un facteur 10 pour tous les satellites, aux deux rayons et pour les trois V_c, et l'orbite reste dans le domaine de l'hôte.
- PARTIEL : M > 1 pour tous les satellites, mais avec une marge inférieure à 10 pour certains, ou bien une partie de l'orbite sort du domaine.
- NON : M < 1 pour au moins un satellite.

Aucun seuil ajouté à la main. Les chiffres sont des ordres de grandeur ; aucun ajustement.
