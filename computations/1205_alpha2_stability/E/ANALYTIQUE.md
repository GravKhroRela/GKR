# 1205 — E : stabilité de α = 2

Code : e1205.py.

## Fonction des rotors [N]
F(y) = ½y² + G(y), G(y) = 1/27 − (1/9 + y²)^{3/2} + |y|³ (traité v062b, λ = 1). W_t = min_y[F + (z − y)²/2] redonne z³ − 45z⁴/8 (z = 1e-3 : 9,9442e-10 contre 9,9438e-10) et l'asymptote z²/4 − z/12 + 13/432 − 1/(108z) (z = 200 : écart 4e-10). Le tableau SPARC de la note est reproduit exactement (g_N = 1 → 1,67146 ; 3 → 3,86603 ; 10 → 10,97344).

## Q1 [D, N] — précision requise, borne unilatérale
Avec ε = 1 − α_eff/2, η = 1, a_rot = a0 :
| g_N/a0 | ε = 1e-4 | ε = 1e-3 | ε = 1e-2 |
|---|---|---|---|
| 1e-3 | −0,16 % | −1,6 % | −15 % |
| 1e-4 | −0,50 % | −4,9 % | −38 % |
| 1e-5 | −1,6 % | −15 % | −71 % |
L'effet devient notable quand ε ≳ √(g_N/a0). **Borne : ε ≲ 1e-3** pour un effet ≤ 5 % jusqu'à g_N = 1e-4 a0. **Pour ε < 0 (α_eff > 2), il existe un champ spontané sans source a_sp ≈ |ε| a_rot/η** (1,0e-3 a0 pour ε = −1e-3) : le vide est instable, l'accélération ne tend plus vers zéro loin des masses. La borne est donc unilatérale : **0 ≤ ε ≲ 1e-3**, et α_eff > 2 est exclu dès |ε| ~ quelques 1e-4 par les régions de très faible accélération.

## Q2 [D] — ce que renormalise la matière
Une matière invariante de Lorentz, couplée à la seule métrique, ne connaît pas le feuilletage : ses boucles induisent des termes covariants (structure de la RG, terme du lapse seul nul, cf. 1203), donc elles renormalisent 1/G d'Einstein–Hilbert et pas le coefficient α/(16πG) du khronon. Avec 1/G_tot = 1/G_nu + 1/G_ind : α_eff = α_nu · G_tot/G_nu, donc à α_nu = 2 : **ε = (1/G_ind)/(1/G_tot)**, la fraction de 1/G induite par la matière, positive pour le signe de Sakharov (côté stable). **La symétrie de Weyl relie α au G nu, pas au G total : la coïncidence revient sous la forme « le khronon doit connaître le G total à 1e-3 près ».**

## Q3 [Ca] — ordres de grandeur
- Parties finies (m² ln m) des particules connues : ε ~ m²/(6π M_Pl²) ~ 1e-35 (quark top) : négligeable.
- Partie dépendant de la coupure : 1/(16πG_ind) ≈ NΛ²/(96π²), ε = NΛ²/(6π M_Pl²). ε ≤ 1e-3 ⇒ **Λ ≤ 1,7e18 GeV (N = 1), 1,7e17 GeV (N = 100)**.
Lecture : α = 2 survient aux corrections de matière calculables ; il exige que la part de 1/G venant de l'ultraviolet de la matière soit inférieure à 1e-3 du total, ou que la complétion ultraviolette respecte le rapport (hypothèse non démontrée). C'est la question de Sakharov (1203) à l'envers : ici, il faut que G ne soit *pas* induit.

## Q4 [D, N] — rotors à température finie
F''(0; T) = 1 − 3∫_0^{1/3} tanh(Δ/T)dΔ = **3 ln2 · T** à petite T (contrôle numérique exact à 1e-4 près jusqu'à T = 0,03). Dans W_t : W_t''(0) = c₂/(1 + c₂), d'où **ε_rot = 2η c₂/(1 + c₂) ≈ 6 ln2 · η T ≈ 4,2 T** (T en unités où l'écart maximal des rotors vaut 1/3). Signe : ε > 0 (côté stable). Borne : **T ≲ 2,4e-4**, soit T ≲ 7e-4 fois l'écart maximal. La tangence est une propriété de l'état fondamental : **les rotors doivent être découplés de tout bain thermique** (rayonnement fossile, baryons, condensat) à ce niveau. Leur échelle d'énergie physique n'est pas fixée ici [O] ; si elle est de l'ordre du meV, le rayonnement fossile (0,23 meV) donnerait ε ~ 0,1–1 s'il thermalisait les rotors.

## Q5 [I] — verdict E
**CONDITIONNEL.** Protègent α_eff = 2 : la symétrie de Weyl au niveau nu ; le fait que la matière de Lorentz ne renormalise pas le terme du khronon ; la petitesse des corrections finies (1e-35). Ne le protègent pas : la part ultraviolette de 1/G (coupure ≲ 1e17–1e18 GeV exigée), et la température des rotors (T/Δ_max ≲ 7e-4). Le côté α > 2 est interdit (vide instable), ce qui fait de α = 2 une borne plutôt qu'un point isolé : tout effet qui pousse α_eff vers le bas est toléré jusqu'à 1e-3.
