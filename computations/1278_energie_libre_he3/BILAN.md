# 1278 — BILAN : l'équation d'état de la GKR dérivée de l'énergie libre BCS de l'hélium 3

20 décembre 2026. E : formes fermées et contrôles (E/e1278.py), SPARC (E/e1278_sparc.py). V : dérivations et contrôles indépendants (V/v1278_q1q4.py, v1278_q4_relax.py, v1278_q5.py), E/ jamais lu. Accord E–V sur Q1 à Q4 ; sur Q5, accord sur le sens, la borne dépend du découpage.

## Verdict

L'énergie libre de couplage faible de l'hélium 3, restreinte à la famille polaire → PdB, redonne la **loi profonde** de la GKR sans hypothèse (terme y³, racine de Milgrom), et la criticité y prend une forme simple : **T_c⊥ = T_c∥/e** [D]. Elle ne redonne la **loi complète** (saturation à a₀, a_sat = a_prof, ⅝) que si la densité d'états des quasi-particules est **coupée au gap maximal Δ_e** : la GKR est exactement l'hélium 3 polaire tronqué à W = 1 [D]. Avec la coupure usuelle du couplage faible (ω_c ≫ Δ_e), la polarisation ne sature pas et SPARC exclut le modèle dès L = ln(2ω_c/Δ_e) ≈ 2 [N, C]. Le vide de la GKR est une phase polaire sans mer de Fermi profonde : sa bande s'arrête au gap [I].

## Résultats

1. **Spectre [D, N]** : pour d(k) = Δ_∥ ẑ k_z + Δ_⊥(x̂k_x + ŷk_y), E² = ε² + Δ_e²μ² + y², y = Δ_⊥, Δ_e² = Δ_∥² − Δ_⊥² (contrôle à 10⁻¹⁵). La partie qui dépend de y vaut −2∫N_pol(E)[√(E²+y²) − E]dE (le facteur 2, les deux signes de ε, manquait au protocole ; V). N_pol = (π/2)E/Δ_e exactement sous Δ_e ; au-delà, x·arcsin(1/x), x = E/Δ_e. Contrôle : Δ_P(0)/k_BT_c = π e^{1/3−γ} = 2,461689 (E et V), valeur connue de la phase polaire.

2. **Criticité [D, N]** : avec des couplages λ_∥, λ_⊥, le coefficient de y² s'annule pour 1/λ_⊥ = 1/λ_∥ + 1, soit **T_c⊥/T_c∥ = 1/e = 0,3679** : la brisure de paires doit abaisser la température critique transverse à 1/e de la polaire. Même coefficient à Δ_∥ ou Δ_e fixé, l'équation de gap polaire étant satisfaite (V ; contrôle 3×10⁻¹²). Énergie : Ω(y) = (π/3Δ_e)y³ − y⁴/4Δ_e² à Δ_e fixé ; la relaxation de Δ_e (δΔ_e² = −3y²) laisse le terme y³ intact et donne −y⁴/Δ_e² (E et V, numérique à 10⁻³ près). La brisure de paires est modélisée par un λ_⊥ réduit, non par Abrikosov–Gor'kov [I].

3. **La GKR comme hélium 3 tronqué [D, N]** : densité coupée à W Δ_e, normalisée au couplage critique, unité fixée par ρ(0) = 3. Avec S(W) = W arcsin(1/W) + arccosh W et Δ_e = π/(6S) :
   - a_sat/a_prof = π[W² arcsin(1/W) + √(W²−1)]/(2S²) ;
   - C(W) = 1/2 + S[arcsin(1/W)/W + √(1 − 1/W²)]/(2π²) ;
   - **W = 1** : noyau K = √(1+9y²) − 3y à 10⁻¹⁵, a_sat/a_prof = 1 et C = 5/8 exactement. Le « bord net de la bande » de la v28, d'où vient le ⅛, est le gap maximal de la phase polaire.
   - W = 2 : 1,075 et 0,635 ; W = 10 : 1,97 et 0,703 ; W = 10⁴ : 264 et 1,05.

4. **Couplage faible standard [D, N]** : K(y) = 1 − [½ln(1+η²) + η arctan(1/η)]/(L+1), η = y/Δ_e, L = ln(2ω_c/Δ_e) (contrôle à ω_c fini à 10⁻⁸ pour L = 8). Loi profonde identique (a_prof = BΔ_e(L+1)/π) ; entre Δ_e et ω_c, K ≈ ln(2ω_c/y)/(L+1), pas de plateau : q croît au-delà de a₀ (L = 6 : q = 8,9 a₀ à g_b = 72 a₀), et ne sature qu'à Bω_c/(L+1). Avec relaxation, Δ_e s'annule en y = Δ₀e^{−1/3} et l'état devient la phase B, sans changer ces régimes (V).

5. **SPARC [N, C]** (2696 points, 147 galaxies, résidus moyennés par galaxie dans chaque intervalle, échelle s des masses baryoniques) : le minimum est en W = 1 (E : χ² = 16,3 sur 19 intervalles, s = 0,92 ; V : 12,9 sur 16, s = 0,915).
   - Famille W, s libre : W ≲ 4,2 (intervalles de 0,2 dex, E et V) à 6,2 (0,25 dex, V) ; s = 1 : W ≲ 1,7–1,85, mais la loi elle-même ajuste mal à s = 1 (χ² = 45 pour E). Le critère « à 10 % près » n'est pas tenu : W et s se compensent, et la borne dépend du découpage d'environ 40 %.
   - Famille L (couplage faible), s libre : Δχ² = +6,4 (L = 2), +12 (3), +21 (4), +44 (6), +69 (8). Le couplage faible, qui demande L grand, est exclu.

## Ce qui change pour la GKR

- Dérivation indépendante de la loi profonde depuis une théorie établie [D] ; la condition de criticité a un sens de laboratoire, T_c⊥ = T_c∥/e [D].
- a₀ comme saturation, l'égalité a_sat = a_prof et le ⅝ ne viennent pas de l'hélium 3 générique : ils demandent la troncature au gap, que les données favorisent [D, C]. La v28 devrait le dire dans le dictionnaire (point ii) : « la loi profonde est universelle ; sa forme complète exige une bande qui s'arrête au gap ».
- La troncature n'est pas une hypothèse de plus pour la GKR [D] : une couche a l'énergie Δ = |n·m|/3, qui ne peut dépasser 1/3 parce que |n·m| ≤ 1 ; la bande s'arrête au gap par géométrie. Ce qui diffère de l'hélium 3 est l'origine de la densité linéaire : angle et énergie cinétique ε dans l'hélium 3, direction et longueur du pseudo-spin dans la GKR (« 2 = 1 + 1 ») ; l'hélium 3 a, pour chaque direction, toute une échelle d'états en ε, que la GKR n'a pas [I]. Le modèle ne change pas ; le dictionnaire (point ii) doit le dire.
- Ouvert [O] : protocole Q5 à refaire avec découpage et a₀ fixés d'avance si une borne fine sur W est voulue.
