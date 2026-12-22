# 1279 — CONTEXTE pour V

Loi : 𝒱'(q) = 2q[(1−q/a₀)^{−1/2} − 1] = g_b, g = g_b + q ; 𝒱(q) = a₀²(1−s)³(5/3+s), s = √(1−q/a₀) ; 𝒰₁ = 𝒱 + q²/2, 𝒰₁'' = 1/s + 1/s³ − 1. Gap y : g_b + 2q = 12 a₀ y, q = 6a₀ y s. a₀ = 1,132×10⁻¹⁰ m s⁻². G = 4,30091×10⁻⁶ kpc (km/s)²/M☉.

Équilibre sphérique de la charge au repos, cohésion constante : 𝒱'(q) − κ(q'' + 2q'/r − 2q/r²) = g_b, minimum de ∫r²{𝒱(q) − g_b q + (κ/2)(q'² + 2q²/r²)}dr. Pour GL-B : (κ/2)(w'² + 2w²/r²), w = q/s. Pour n = 2 : (κ₀/2)𝒰₁''(q)²(q'² + 2q²/r²). Bords : q(0) = 0, q = loi en 2 r_last.

Vitesse : V² = r(g_b + q). Données : /home/claude/gkr/data/sparc/SPARC_Lelli2016c.mrt (données dès la 99ᵉ ligne ; champs : 1 nom, 3 D, 4 e_D, 6 i, 7 e_i, 8 L[3.6] en 10⁹ L☉, 14 M_HI en 10⁹ M☉, 18 Q) et rotmod/<nom>_rotmod.dat (r, V_obs, e_V, V_gas, V_disk, V_bul). V_bar² = V_gas|V_gas| + Υ_d V_disk|V_disk| + 1,4Υ_d V_bul|V_bul|. Hors du dernier point, g_b ∝ r⁻² ; sous le premier, g_b linéaire en r. Un facteur de distance f_D multiplie r par f_D et V_bar² par f_D ; l'inclinaison multiplie V_obs et e_V par sin i_cat/sin i. M_b = 0,5 L + 1,33 M_HI.

Gaz de Bose (B1) : à s_T² = k_BT/m, ρ_sat = ζ(3/2) m⁴(√(2π)s_T/h)³ ; hors du condensat ρ = ρ_sat Li_{3/2}(e^{−u})/ζ(3/2). Équilibre : H' = g_b − 𝒱'(q), (r²q)' = 4πG r²ρ, H = s_T² u + 4πGκ(ρ_sat − ρ) si H > 0 ; condensat ρ − ρ_sat = −H/(4πGκ) si H < 0 ; q(0) = 0, q(R) = GM/R².

Règles : rien dans /tmp ; pas de pip install (numpy et scipy disponibles ; ni sympy ni mpmath) ; jamais kill/pkill ; 2 cœurs, partagés avec un autre calcul : écrire les boucles chaudes en C si le calcul dépasse quelques minutes (gcc -O3). Calculs par mcp__plugin_claude-science_code__submit.
