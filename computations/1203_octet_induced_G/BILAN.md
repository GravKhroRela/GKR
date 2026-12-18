# 1203 — BILAN : G induit par la mer de Dirac de l'octet (Sakharov sur réseau) — NON : κ est un paramètre de régularisation

18 décembre 2026. E : E/ANALYTIQUE.md, e1203.py, e1203_runs.py. V : V/V_1203.md, common.py, check_exact_vs_lindhard.py, kexpansion.py, mass_scan.py, sign_test.py, summary_numbers.py (code indépendant, n'a pas lu E). Accord de l'auteur pour le calcul de Sakharov.

## Résultats (V corrige E sur deux points importants)

| Question | Retenu | Contenu |
|---|---|---|
| Convention de signe | **[D, N] (V)** | E = ∫[A(∇Φ)² + ρΦ] : stationnarité ∇²Φ = ρ/2A, G = 1/(8πA) ; A > 0 attire, A < 0 repousse (vérifié sur une feuille 1D et deux masses 3D par FFT). Cas test avec la vraie mer (feuille gaussienne, L = 32, M = 0,3) : hessienne définie négative en (A) comme en (B), réponse répulsive. |
| Validation | **[C]** | E : l'énergie de la mer sur réseau redonne −2Σ_pE(p) à la précision machine. V : diagonalisation exacte = formule du second ordre (Lindhard + contact) à 1e-9 (φ seul) et ~1e-6 ailleurs ; intégrales convergées à 7 chiffres. |
| Q1 lapse seul (A) | **V corrige E [D]** | La concavité (E, Ky Fan) est vraie, mais **le terme en k² est exactement nul** (identité de Ward : h² = E²𝟙, le sommet vaut ½[h(p) + h(p+q)] + O(q²), l'élément interbande est O(q²)) ; le premier terme est en −|c₄|k⁴. Les valeurs de E (Ā ∝ −7e-8, −1,1e-6, −5,5e-6, −1,6e-5 pour n = 1–4, rapports 1 : 16 : 78 : 234) sont en k⁴ ; **l'ajustement « A₂ ≈ −1,3e-4 » de E était un artefact d'ajustement**. Le lapse seul ne donne **aucun** terme newtonien (κ infini) : il ne faut pas écrire « A < 0 ». |
| Le lapse seul ne teste pas Sakharov | **[D] (V)** | En RG, l'énergie statique est (1/8πG)∫[0·(∇φ)² + 2∇φ·∇ψ − (∇ψ)²] (ψ : potentiel de la métrique spatiale) ; le terme convexe en (∇Φ)² n'apparaît qu'après la contrainte ψ = φ. L'attraction vient du terme croisé ; le mode conforme ψψ est de mauvais signe ; K_φφ = 0 aussi en RG. **Contrôle remarquable** : les coefficients infrarouges universels de M² ln M mesurés sur le réseau, (K_tot, K_φψ, K_ψψ) = (+0,0338, +0,034, −0,034), reproduisent la prédiction du noyau de chaleur pour 8 fermions de Dirac, (+, +, −)/3π² = ±0,0338 : la mer de l'octet a la structure covariante dans l'infrarouge, au pourcent près. **Mais l'ultraviolet ne l'a pas** : en lecture « mean », K_φψ = +0,0995 et K_ψψ = +0,199 au lieu de valeurs opposées. |
| Q2 métrique complète (B) | **NON [N] (E = V)** | K(mean) = 0,40 (κ ≈ 0,31, d ≈ 3,2 ℓ_P) contre ≈ 0 ou négatif en lecture « avgf » ; l'écart vaut **exactement −t/2** (t ≈ −0,795, énergie d'un lien ; V) : **κ ≈ 0,31 est un artefact de discrétisation** (E l'avait identifié comme ≈ |A₀|/12). Partie universelle K ≈ 0,057M² + (1/3π²)M² ln M, de mauvais signe pour M < 0,19 b. Le terme en k⁰ non covariant (a₀ ≈ e₀ ≈ −2,39) domine : réponse complète répulsive sur toute la zone, de portée ~d. |
| Q3 énergie du vide | **[Ca] (E = V)** | e₀ ≈ −2,39 ħc/d⁴ (−3,14 à M = 1) ; avec d ≈ 3 ℓ_P, |e₀| ≈ 1e112 J/m³, soit ~2e121 fois ε_Λ, de signe opposé. |

## Verdict
- **C1** : (A) terme en k² nul, puis répulsif en k⁴ ; (B) réponse complète répulsive, coefficient en k² de signe dépendant de la prescription.
- **C2 : NON.** Un κ d'ordre un exige de retirer à la main un terme en k⁰ dominant et de choisir une lecture de la moyenne des liens.
- **C3** : énergie du vide ~2e121 ε_Λ, signe opposé.
- **Conclusion** : sur réseau et en statique, la mer de l'octet ne fournit pas G ; κ est un paramètre de régularisation, pas une prédiction. Seule la structure infrarouge est covariante.

## Rétractations (E)
- « Le lapse seul induit un 1/G négatif » : faux ; le terme en k² est nul (V).
- « La mer des rotors amplifie G, elle ne le crée pas » (interprétation donnée à l'auteur) : retirée ; elle reposait sur le signe du terme en k² du lapse, qui est nul.

## Ce que le dossier ne doit pas affirmer (fusion E et V)
1. Que le lapse seul donne A < 0 (c'est A = 0 ; le lapse seul ne teste pas Sakharov).
2. Que (B) donne κ ≈ 0,3 ou fixe d ≈ 3 ℓ_P.
3. Que κ est une prédiction du modèle.
4. Que l'énergie du vide est compatible avec ε_Λ.
5. Que la structure infrarouge correcte fournit G.
6. Que la mer des rotors amplifie G.
7. Que Sakharov est réfuté en général (calcul statique sur réseau ; ultraviolet non covariant).
