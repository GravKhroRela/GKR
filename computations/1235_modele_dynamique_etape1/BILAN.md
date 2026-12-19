# 1235 — BILAN : rendre le modèle dynamique (1) — inventaire du statique, raideur payée par le mouvement

19 décembre 2026. Protocole écrit avant calcul ; V indépendant (`V/V_1235.md`, scripts v1–v4, lib1235.py), relu par E. Aucun dossier E/ lu par V. Références vérifiées en ligne (Gor'kov ; Kopnin & Sonin ; borne Lyman-α ≈ 2×10⁻²⁰ eV).

## Verdict : aucun candidat ne dérive K_u ; aucun statut de la v27 ne change
1. **Inventaire [D, Ca]** : dynamiques : métrique, horloge, condensat, champs u_k, baryons. Figés : polarisation du vide P_v et couches de l'Étage II (approximation quasi statique + contrainte d'inégalité) ; multiplicateurs (vraies contraintes, doivent rester instantanés) ; 𝒲, Ĉ (régulateurs posés) ; règles d'étiquette 3–4 (hors de l'action) ; lecture de la charge au repos (posée). Le seul statique qui pèse est celui des rotors. L'Étage II instantané est justifié par les temps si l'inertie est celle des liens (J_b ~ κ, période ~6 500 ans) ; pas pour des rotors-spins ½ au pas de Planck, qui seraient gelés (ω ~ 10⁻⁸³ s⁻¹).
2. **Exigence (b) de la v27 [D, N]** : une inertie portée par ∂_t P_v seul laisse le front au-delà de c pour tout J_b (le 1,0006 de la v27 retrouvé) ; une cohésion écrite de façon covariante (inertie sur ∂_t𝐗 entier) met le front exactement à c, et couple d'elle-même les rotors au courant de la charge (exigence (c)), avec un poids c_s²/c² ~ 10⁻¹²–10⁻⁸.
3. **Candidat A (la charge porte la raideur) [D, N, C]** : forme exacte K_A = (π²/4)ħ²ρ/m² (Fisher–Rao, inertie au même terme, front à c) ; mais K_A/K_u ≈ 10⁻⁴⁸–10⁻⁴² dans la fenêtre 6–12 meV ; il faudrait m ≈ 1,5×10⁻²⁴–1,5×10⁻²³ eV, 10³–10⁴ fois sous la borne Lyman-α. Une raideur ∝ ρ détruit le tri des naines par la vitesse et force une paroi mince à r_ex. Correction du protocole : la fenêtre de la v27 va jusqu'à 3,4–4,5 eV (observations) ; 1,8 eV est une exigence de construction ; la convergence resserre à 6–12 meV.
4. **Candidat B (trios sautant sur le réseau) [D, N, C]** : au point de Dirac, raideur ∝ gap ∝ champ, nulle en champ nul (Kopnin–Sonin) ; si les trios sont la charge, on retombe sur A ; trios du vide : attraction exacte V = −2t_b, de signe opposé à la fenêtre de condensation de la charge, sauts de 10¹⁸–10²⁰ eV ; trios au meV au pas de Planck : 2×10⁻¹⁷ K_u.
5. Aucun ne pousse la paroi (lemme de signe).

## Pour la suite
Relecture [I] : K_u = (π²/4)ε_Λλ_*², λ_* = 0,552 kpc ≈ √(3κ) à 0,8 % : interprétation, non dérivation.
Étape 2 recommandée : dynamique inertielle et covariante des rotors à l'Étage I (forme LaTeX de travail dans `V/V_1235.md`, non proposée pour la v27) ; critères : fronts ≤ c, énergie bornée, limite statique identique, écart à la criticité < 1,3×10⁻⁴, couplage au courant de la charge chiffré.
Étape 3 : paroi avec la charge en mouvement (ondes progressives, impulsion du milieu, flux) ; elle ne peut tester que des effets proprement dynamiques.
