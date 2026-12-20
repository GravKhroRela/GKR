# 1278 — CONTEXTE pour V (autonome ; tiré de la v28 de la GKR)

## La loi et l'énergie des couches

Couches d'énergie ξ ∈ [0, 1/3], densité d'états N(ξ) = 3ξ, soit une distribution des couches ρ(ξ) = N(ξ)/ξ = 3, uniforme, normalisée (∫ρ dξ = 1 : c'est la criticité). Énergie des couches au couplage critique :
F(y) = y²/2 + G(y), G(y) = ∫₀^{1/3} N(ξ)(ξ − √(ξ² + y²)) dξ.
Équation de gap avec source (B = 6 a₀) : y = g_b/(2B) + y K(y), K(y) = ∫ N(ξ) dξ/√(ξ² + y²) = √(1 + 9y²) − 3y.
La loi : g_b = 2B y [1 − K(y)], q = g − g_b = B y K(y). Champ faible : q ≈ √(a₀ g_b) ; champ fort : q → a₀ = B ∫N dξ.

Pour une distribution quelconque ρ des couches (normalisée, pente ρ(0)), la v28 donne :
- a_sat/a_prof = 2 ρ(0) ⟨Δ⟩ (a_prof : échelle de la loi profonde q² = a_prof g_b ; a_sat : limite de q en champ fort) ;
- coefficient de l'approche du plateau d'une charge froide, V_c² = V_f² + C G M_b/r + … : C = 1/2 − pf⟨Δ⁻²⟩/(8 ρ(0)²), pf = partie finie d'Hadamard ; pour ρ uniforme, C = 5/8 = 1/2 + 1/8 ; formule valable si ρ′(0) = 0.

## Le dictionnaire hélium 3 (v28)

La couche Δ = |n·m|/3 est le gap de la phase polaire, Δ_P |cos θ_k| ; la phase polaire a une ligne de nœuds équatoriale et une densité d'états linéaire à basse énergie, qui ne diffère de celle des couches que d'un facteur π/2 et par une queue au-delà de Δ_P. Ajouter une composante transverse y (famille polaire → phase B distordue, PdB) ferme la ligne de nœuds ; le postulat de criticité U″(0) = 4πG place le vide à l'extrémité T = 0 de la ligne polaire → PdB, qui est continue en couplage faible (Hisamitsu et al. 2020). Dans l'aérogel nématique, des brins lisses conservent p_z : la composante polaire garde sa température critique (théorème d'Anderson polaire), les composantes transverses voient la leur abaissée par la brisure de paires (Fomin 2018).

Théorie de couplage faible de l'hélium 3 (rappel standard) : paramètre d'ordre triplet d(k), énergie de quasi-particule E_k² = ε_k² + |d(k)|² pour un état unitaire, gap equation de BCS avec coupure ω_c sur ε, T_c = (2e^γ/π) ω_c e^{−1/λ}.

## Données

SPARC : /home/claude/gkr/data/sparc/SPARC_Lelli2016c.mrt (lignes de données à partir de la 99ᵉ ; champ 6 = inclinaison, champ 18 = qualité Q) et /home/claude/gkr/data/sparc/rotmod/<nom>_rotmod.dat (colonnes r [kpc], V_obs, e_V, V_gas, V_disk, V_bul [km/s]). g_b = (V_gas|V_gas| + 0,5 V_disk|V_disk| + 0,7 V_bul|V_bul|)/r ; g_obs = V_obs²/r ; a₀ = 1,132×10⁻¹⁰ m s⁻² = 3,493×10³ (km/s)²/kpc. Lire ces fichiers sans les modifier.

## Règles de travail

Rien dans /tmp ; pas de pip install ; jamais kill/pkill. Calculs dans l'outil de calcul de Claude Science (mcp__plugin_claude-science_code__submit), scripts copiés dans V/ avec leurs sorties.
