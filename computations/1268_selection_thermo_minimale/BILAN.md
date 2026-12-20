# 1268 — BILAN : la sélection thermodynamique de la loi dans la GKR minimale (mc² ≈ 2,5–3 eV)

20 décembre 2026. Protocole écrit avant calcul (PROTOCOLE.md). Vérificateur V indépendant, sans accès à E/ (rapport `V/V_1268.md`, scripts `V/lib1268.py`, `V/v1_theoreme.py` … `V/v5_controles.py`, sorties `*_out.txt`). Relecture E ci-dessous.

## Contrôles E
- Proposition A : un gaz de Bose saturé (z = 1) à T uniforme a P = k_BT ζ(5/2)/λ_T³, indépendante de la densité ; il ne peut donc pas être hydrostatique là où g ≠ 0. ✔ [D, immédiat]
- Marche de décondensation : en régime profond, χ(r) = m∫_r^{R_B} U₁′(q) dr′ ≈ m V_f²[ln(r_f/r) + (1 − r_f/R_B)], soit 0,7 V_f² au bord du condensat (r_f = 300 kpc, R_B = 1 Mpc) et ~7–8 V_f² à 1 kpc, plus la région baryonique : ordre de V (0,7 à 13 V_f²) retrouvé. La formule μ_*/m = Φ_tot(r_f) + ∫U₁′ est vérifiée par V par dérivation numérique de l'énergie, écart ≤ 4×10⁻⁸ (relu dans `v1_theoreme_out.txt`). ✔
- Part normale dans r_f : ρ_n = ρ_sat = ρ(r_f) uniforme contre ρ ∝ r⁻² ⇒ M_n/M_c = 1/3 exactement ; V trouve 0,334–0,337 avec le profil exact. ✔
- Section efficace : σ/m = 3,6×10¹⁶ m²/kg = 3,6×10¹⁷ cm²/g à 3 eV (calcul E indépendant). ✔
- Frontière de cohérence (F1) : 0,30–1,01 Mpc, comme E et 1269. ✔

## Résultats
1. **Le théorème est faux si la composante normale n'est pas soutenue [D].** Deux obstructions : (A) un gaz de Bose saturé ne peut pas être hydrostatique dans un champ non nul ; (B) un quantum de condensat soutenu est au-dessus d'un quantum normal au repos au même endroit de χ(r) = m∫_r^{R_B} U₁′(q) dr′ (0,7 V_f² au bord du condensat, ~13 V_f² à 1 kpc). La décondensation est exothermique : l'entropie n'a pas de maximum à la loi. L'identité de déficit gagne deux termes sans signe, (μ_* − μ_n)(N_c − N_{c*}) et −(1/8πG)∫(|δg_n|² + 2δg_n·δq). À 3 eV, une collision prend 0,6 s à 10 kpc : l'instabilité est immédiate, et la normale tomberait au centre.
2. **Lecture S, qui rétablit le théorème [D].** Le vide critique soutient toute la charge du domaine, condensée ou thermique ; le condensat dit seulement où le vide est critique. Identité de déficit avec un seul terme positif de plus, (1/m)∫(w_* − μ)ρ_c dV ; unicité ; C_V > 0 ; la frontière de cohérence devient une conséquence du théorème.
   - Prix : la composante thermique soutenue n'est liée que par les baryons et remplit tout le domaine critique ; un condensat n'existe que si la chaleur retenue reste sous ~0,1–0,3 V_f² (domaine de 1–2 Mpc). À l'équilibre, la courbe de rotation remonterait au-delà de ~1,5–2 r_f [C] : prédiction pour les lentilles, ou contrainte. L'étalement prend 4–30 Gyr.
   - V juge la règle des satellites compatible avec S : est soutenue la charge du mode dominant de chaque domaine, condensée ou non [C].
3. **Lecture L [D, N].** Une liaison ε_b ≳ 7–14 m V_f² (2–5×10⁻⁶ mc²) par quantum soutenu rétablit z ≤ 1. Mais c'est une marche, et le terme gravitationnel de la normale reste.
4. **Chaleur [N, C].** Une charge née froide et soutenue dès son retournement ne reçoit que e_s ≈ 0,05–0,18 V_f² (Voie lactée), contre 0,75 V_f² pour une chute libre. Dans r_f, la normale porte 1/3 de la charge. Ce budget laisse un condensat avec r_f ≈ 0,6–1,1 Mpc.
5. **Temps [Ca, N].** Thermalisation et condensation locales instantanées ; conduction nulle (10¹⁵ Gyr). Goulot macroscopique, indépendant de m : la loi s'installe jusqu'à 238–325 kpc dans la Voie lactée en 10–13,8 Gyr (111–151 kpc pour une période complète) ; naines : 75–160 kpc.
6. **Couches du vide [N, D].** Θ₉₉ = 2,62455166×10⁻⁷ retrouvé ; nouveau : Θ₉₉ ≈ 6,56×10⁻³ g_b/a₀ (linéaire par criticité), d'où s_T ≤ c√(ε · 6,56×10⁻³ g_b/a₀), ε = E_c/mc². Un gap E_c ~ mc² suffit partout, sauf au bord de cohérence des naines (1,3–2,7 mc²).
7. Seize équations exactes en LaTeX (rapport V, Q5).

## Verdict
La sélection thermodynamique tient, mais pas dans la formulation « le vide ne soutient que le condensat ». La réparation la plus économique est la lecture S. Le choix entre S et L revient à l'auteur. **La v28 ne peut pas présenter le théorème global sans ce choix.**

## Croisement avec 1269
- Lecture S et enveloppe : 1269 ajuste les lentilles avec une enveloppe isotherme non soutenue au-delà de r_f. En lecture S, la partie de l'enveloppe qui reste dans le domaine est soutenue et tend, à l'équilibre, à faire remonter la courbe. Il faut confronter ce profil aux lentilles (0,5–1,5 Mpc).
- Séparation des modes (1269) : la lecture S ne la règle pas ; elle demande aussi de dire à quel mode appartient la charge thermique.

## Références
Vérifiées en ligne par V : Affleck & Dine 1985 ; Uehling & Uhlenbeck 1933 ; seuils d'Antonov via Chavanis (astro-ph/0103159). De mémoire, non vérifiées : contraste 709, Lynden-Bell & Wood 1968, Padmanabhan 1990 (revue/volume/page), Dalfovo et al. 1999.
