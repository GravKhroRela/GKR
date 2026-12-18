# 1202 — BILAN : la raideur de flux induite par la mer de Dirac de l'octet — électrodynamique ordinaire, pas G

18 décembre 2026. E : E/ANALYTIQUE.md, e1202.py. V : V/V_1202.md, q1_two_sites.py, q2_vacuum_susceptibility.py, q3_induced_coupling.py (code indépendant, n'a pas lu E). Accord de l'auteur pour calculer κ dans un petit modèle.

## Résultats

| Question | Retenu | Contenu |
|---|---|---|
| Q1 contrôle | **OUI [D] (E = V ; V généralise)** | Sans terme E² dans le hamiltonien, la raideur de flux est exactement nulle, sur tout réseau et pour toute matière (V : l'opérateur W = exp(−iΣ e_l θ_l) commute avec H et relie les secteurs de Gauss) ; avec un terme nu g0², elle vaut g0²/2 ; avec un fermion mobile, K = g0²/2 − g0⁴t²/(8s³) (V). |
| Cadre | **correction (V)** | Le protocole confondait deux limites : 1/g²_eff = 1/g0² + χ_vac, J = t g0²/(1 + g0²χ). « Pas de terme électrique dans le hamiltonien » est g0² = 0 (J = 0) ; « J ∝ 1/χ_vac » est g0² → ∞ (pas de terme dans le lagrangien : électrodynamique induite). La mer de Dirac ne peut que diminuer g². |
| Q2 susceptibilité | **[D, N] (E = V)** | χ(M) = ∫d³p/(2π)³ b²cos²p_x(1 − b²sin²p_x/E²)/(2E³) (E : forme fermée par Tr(P₊∂hP₋∂h) = 2b²cos²p_x(1 − n_x²), vérifiée contre la diagonalisation directe ; V : quatre méthodes indépendantes, accord 1e-8). **M ≪ b : χ = (4/3π²) ln(b/M) + 0,093** (huit cônes de Dirac, chacun comme un fermion de QED) ; **M ≫ b : χ = b²/(4M³)**. Exposant effectif de J = t/χ : de 0 (en 1/ln) à 3 ; il ne vaut 2 qu'au point isolé M/t ≈ 3 (V). **Pas de raideur du second ordre en M/t.** |
| Q3 couplage induit | **NON [Ca] (E = V)** | g²_ind/4π = 0,589/(ln(b/M) + 0,688) (V) ; ≈ 1/120 à 1/110 pour d = ℓ_P (m = 6 meV à 2 eV), de l'ordre de α : **3e53 à 3e58 fois** la cible (m/M_P)². L'atteindre par la mer seule demanderait ln(b/M) ~ 1e55–1e60 : la cible ne s'obtient qu'en posant g0² à la main. |
| Q4 universalité | **NON [D, I] (E = V)** | Avec une seule espèce de porteurs, l'argument « le principe d'équivalence impose n = 2 » (1201) est vide : κ s'ajuste pour tout n. Le principe d'équivalence exige que la source soit l'énergie totale (liaison des duos, états internes) ; une charge U(1) conservée compte des porteurs, avec un écart ~Δ(B/2m) entre corps (contrainte ~1e-15, MICROSCOPE, de mémoire, V). Points signalés (V, à vérifier dans la construction) : l'échange U(1) entre charges de même signe est répulsif, et une source « de charge » ne dévie pas la lumière. |

## Verdict
- **C1 : OUI.** Contrôle démontré, généralisé à tout réseau.
- **C2 : NON.** La mer de Dirac de l'octet couplée à un flux de nombre donne une électrodynamique induite : J ∝ t/ln(t/M), puis M³/t² ; jamais le second ordre.
- **C3 : NON.** Couplage induit ~1/120, 53 à 58 ordres de grandeur trop grand.
- **C4 : NON.** L'argument d'universalité de 1201 est retiré pour une seule espèce.
- **Conséquence** : la voie « flux U(1) des rotors = gravitation » est fermée ; il faut coupler la mer à l'énergie (spin 2, Sakharov) — dossier 1203.

## Réserve (V)
J = t/χ est une estimation à une boucle dans le régime de Coulomb ; avec 1/g0² = 0 strictement, la théorie est fortement couplée à l'échelle du réseau ; le régime de Coulomb n'est plausible que pour M/b ≲ 1e-3 [I].

## Ce que le dossier ne doit pas affirmer (fusion E et V)
1. Que g²/4π = Gm²/ħc ou u_pol''(0) = 4πG découle du hamiltonien des rotors ou de l'octet.
2. Que la raideur induite est du second ordre en M/t.
3. Que « pas de terme électrique nu » est compatible avec J ∝ 1/χ.
4. Que le principe d'équivalence impose n = 2 pour une seule espèce.
5. Que la proximité de g²_ind/4π avec α est un résultat physique.
6. Que le résultat exclut toute gravitation induite (il exclut celle qui passerait par un flux U(1) de nombre).
