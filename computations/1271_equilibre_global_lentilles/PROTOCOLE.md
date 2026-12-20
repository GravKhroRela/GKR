# 1271 — PROTOCOLE : équilibre global à masse et énergie fixées — la courbe reste-t-elle plate jusqu'aux lentilles ?

Écrit le 20 décembre 2026, avant tout calcul. V lit ce fichier, V/CONTEXTE.md et la note de l'auteur indiquée dans CONTEXTE.md ; jamais E/.

## Question
Dans le modèle local de la note « Équilibre à masse et énergie fixées » (lecture S : condensat et nuage thermique soutenus ensemble ; cohésion κ ; gaz de Bose local à moment angulaire nul ; domaine borné de rayon R), l'exemple de la note donne une courbe de rotation qui chute au-delà du cœur (139 km/s à 300 kpc contre 202 pour la loi). Deux causes y sont mêlées : la masse de charge (30 M_b, sous les 87 M_b qu'exige la loi jusqu'à 1 Mpc) et la chaleur (excès (E − E_min)/(M V_f²) = 0,14, dans le budget 0,05–0,18 V_f² du dossier 1268). Question : avec la masse qu'exige la loi au bord du domaine, quelle énergie garde la courbe plate jusqu'aux rayons des lentilles, et cette énergie est-elle dans le budget de 1268 ? Que disent les lentilles KiDS-1000 ?

## Modèle (fixé)
- Équations de la note (pages 2 à 7), forme sphérique, convention de contact (sans terme de surface), fond ρ_bg = 0, baryons de Plummer de rayon 5 kpc et de masse M_b, V_f = (G M_b a₀)^{1/4}, a₀ = 1,132×10⁻¹⁰ m s⁻², κ = 0,1 kpc², mc² = 2,5 et 3 eV. Pas d'autre terme (pas de gradient quantique, pas de rotation).
- Rayon du domaine : R = r_ta = (2√2/π) V_f t₀, t₀ = 13,8 Gyr (2,54 Mpc pour V_f = 200 km/s) ; variante R = 1 Mpc.
- Masse de charge : M = f · M_alg(R), M_alg(R) = R² F⁻¹(g_b(R))/G, f ∈ {0,5 ; 0,75 ; 1}.
- Énergie : excès réduit e ≡ (E − E_min)/(M V_f²), balayé au moins sur {0,003 ; 0,01 ; 0,02 ; 0,05 ; 0,1 ; 0,18}.

## Questions
1. **Reproduction de l'exemple de la note** (V_f = 200 km/s, R = 1 Mpc, M = 30 M_b, E/(M_b V_f²) = 1,5, 3 eV) : t, r_f, M_c/M, V_c(300 kpc), E_min, excès pour r_f = 300 kpc. Critère : écart relatif ≤ 10⁻³.
2. **Cas réalistes** (V_f = 200 et 120 km/s ; 2,5 et 3 eV ; f ; e) : r_f, M_c/M, V_c/V_loi à 100, 200, 300, 500, 1000 kpc ; excès e₉₀ pour lequel V_c ≥ 0,9 V_loi jusqu'à 300 kpc, et jusqu'à 1 Mpc ; excès pour r_f = 300 kpc. V_loi est la vitesse de la loi algébrique (champ g = g_b + F⁻¹(g_b)).
3. **Lentilles KiDS-1000** (Brouwer et al. 2021, figure 3, quatre tranches de masse stellaire, R ≤ 1,5 Mpc, covariance complète) : χ² du profil d'équilibre en fonction de e (le même e dans les quatre tranches), M = M_alg(r_ta) (f = 1), à 3 eV (et 2,5 eV si le temps le permet), comparé à la loi sans bord (χ² = 141,6 dans le dossier 1269). M_b par tranche : libre, ou fixé aux valeurs du meilleur ajustement de la loi sans bord (log M_b = 10,32 ; 10,79 ; 10,93 ; 11,12), avec au moins un réajustement local ; préciser lequel. Rien au-delà de R.
4. **Lecture** : le budget de chaleur de 1268 (e_s = 0,05–0,18 V_f²) permet-il une courbe plate jusqu'à 300 kpc et 1 Mpc ?

## Critères (fixés avant calcul)
- **Compatible** : à f = 1, il existe e ≥ 0,05 (dans le budget de 1268) avec Δχ² ≤ +4 face à la loi sans bord.
- **Tension** : seuls des e < 0,05 donnent Δχ² ≤ +4 (il faut une charge plus froide que le budget de 1268).
- **Échec** : aucun e ≥ 0,003 ne donne Δχ² ≤ +4.
- Rapporter séparément l'effet de la masse (f) et celui de la chaleur (e).

## Livrables
E : code et sorties dans E/ ; V : V/V_1271.md, scripts V/v1271_*.py, sorties. Statuts [D], [C], [Ca], [N], [P], [O]. Ne rien forcer.
