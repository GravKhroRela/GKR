# 1202 — E : quelle raideur de flux la mer de Dirac de l'octet induit-elle ?

18 décembre 2026. Code : cellules du noyau (reprises dans e1202.py) ; sorties ci-dessous. Unités : d = ħc = 1, b = 2t = 1, charge de lien unité.

## Q1 — Contrôle à deux sites [D]
Deux sites, un lien, loi de Gauss G_i = E_sortant − E_entrant − (n_i − n̄_i) = 0. En chaîne ouverte, E est fixé par les charges, et la transformation de jauge ψ_2 → U ψ_2 absorbe la phase du lien dans la matière : le hamiltonien ne dépend plus de E que par un terme électrique nu (g0²/2)E². Sans ce terme, la raideur de flux est nulle ; avec lui, elle vaut g0²/2. **Une raideur induite ne peut venir que de la réponse d'un milieu étendu.** **C1 : OUI.**

## Q2 — Susceptibilité du vide de l'octet [D, N]
- Clifford : Γ₀ = σ_z⊗1, Γ_{1,2,3} = σ_x⊗σ_{x,y,z} (anticommutation vérifiée).
- Énergie au second ordre dans un champ uniforme ε le long de x (transitions de la mer négative vers les bandes positives) : ΔE/V = −½χ ε², χ = (1/V)Σ_p Σ_{c,v} 2|⟨c|∂_{p_x}h|v⟩|²/(E_c − E_v)³.
- Forme fermée [D] : Σ_{c,v}|⟨c|∂_x h|v⟩|² = Tr(P₊ ∂_x h P₋ ∂_x h) = 2b²cos²p_x(1 − n_x²), n_x = b sin p_x/E (car Tr(ĥΓ₁ĥΓ₁) = 4(2n_x² − 1)) ; d'où
  χ(M) = ∫ d³p/(2π)³ · b² cos²p_x (1 − b² sin²p_x/E²)/(2E³).
  Vérifié contre la diagonalisation directe à 1e-6 près (M = 0,5 : 0,170809 ; M = 1 : 0,076342).
- Comportement aux petites masses [D] : près de chacun des huit points de Dirac (p_j ∈ {0, π}), la moyenne angulaire de 1 − p_x²/E² donne 2/3 et l'intégrale ∫ 4πp²dp/(2π)³ · (2/3)/(2p³) donne ln(1/M)/(6π²) par point ; donc **χ ≈ (4/3π²) ln(b/M) + B** (huit points de Dirac).
- Valeurs [N] (grilles N = 200, 400, 800 ; convergence à 1e-6 sauf M = 0,02, 4e-4) :

| M/b | 3 | 1 | 0,3 | 0,1 | 0,05 | 0,02 |
|---|---|---|---|---|---|---|
| χ | 0,00748 | 0,0763 | 0,2465 | 0,4022 | 0,4971 | 0,6214 |
| χ − (4/3π²) ln(b/M) | — | 0,076 | 0,084 | 0,091 | 0,0924 | 0,0929 |

  D'où, aux petites masses, **χ ≈ 0,1351 ln(b/M) + 0,093** [N].
- **Conséquence** : à flux fixé par Gauss, l'énergie électrique induite est ε²χ/2 avec ε = flux/χ (relation D = χ ε), soit J = 1/(2χ) par flux au carré et par cellule : **J ∝ t/ln(t/M)**, c'est-à-dire **n = 0 à un logarithme près**, et non n = 2. Pour M ≫ b, χ tend vers ≈ b²/(4M³) (0,0075 à M = 3, contre 0,0093 pour l'asymptote) : J ∝ M³/b², soit n → 3 dans ce régime.

## Q3 — Couplage induit [Ca]
Avec la normalisation de l'électrodynamique (1/g² = χ par unité de charge, en unités ħc = 1), g²_ind/4π = 1/(4πχ) ≈ 3π/(16 ln(t/M)) aux petites masses : ≈ 0,0085 pour M/b = 1e-30 (χ ≈ 9,4), ≈ 0,04 pour M/b = 1e-6 (χ ≈ 2,0). **Il faudrait 1e-61 à 1e-56.** Le vide de Dirac de l'octet induit un couplage d'ordre 1e-2, comme toute électrodynamique induite, soixante ordres de grandeur trop grand. **C3 : NON.**

## Q4 — L'argument d'universalité pour une seule espèce [D, I]
- L'argument de 1201 (le principe d'équivalence impose n = 2) compare des porteurs de masses différentes. Si une seule espèce de masse au repos fixe est soutenue (principe de l'auteur : seule la charge se polarise ; la v26 lit la masse au repos |Ψ|², dossier 1068), un ordre n quelconque donne un G effectif fixe : **le principe d'équivalence n'impose pas n = 2 dans ce cas**. La condition s'écrit alors κ(M/t)^n t = 2πG M²/(c⁴d) et lie M, t et d.
- n = 2 n'est exigé que si plusieurs états internes de masses différentes sont soutenus (duo chargé et duos neutres, états excités) : chacun devrait peser selon sa masse. Pour des états liés, un flux qui compte des quanta ne peut de toute façon pas suivre l'énergie de liaison (1201, V : spin 2 requis).
- **C4 : NON dans sa forme générale** ; la réserve de 1201 est renforcée.

## Verdict E
- C1 : OUI (contrôle).
- C2 : la mer de Dirac de l'octet induit une raideur d'ordre n = 0 (logarithme) aux petites masses, n = 3 aux grandes ; jamais n = 2. **NON.**
- C3 : NON (couplage induit ~1e-2).
- C4 : NON pour une seule espèce.
- **Conclusion** : κ n'est pas un nombre d'ordre un produit par la mer de Dirac des rotors ; la raideur induite est celle d'une électrodynamique ordinaire. Faire de la raideur des rotors la constante G demande un mécanisme d'une autre nature (couplage à l'énergie, spin 2).

## Ce que le dossier ne doit pas affirmer
1. Que le modèle à deux sites donne une raideur (il n'en a pas sans terme nu).
2. Que la mer de Dirac de l'octet donne n = 2.
3. Que le couplage induit peut atteindre (m/M_P)² sans réglage.
4. Que le principe d'équivalence impose n = 2 pour une seule espèce.
5. Que le résultat exclut toute gravitation induite : il exclut celle qui passerait par un flux U(1) de nombre de l'octet.
