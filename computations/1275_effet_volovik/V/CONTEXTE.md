# 1275 — CONTEXTE pour V (autonome)

## Action de la v28 (extraits utiles)

Signature (−,+,+,+). Horloge T(x) : Q_T = √(−g^{μν}∂_μT∂_νT), normale n_μ = −∂_μT/Q_T, accélération a_μ = n^ν∇_ν n_μ, courbure extrinsèque K = ∇_μn^μ. Bloc khronométrique L_kh = (P/2)(α a_μa^μ − λ_kh K²), α = 3×10⁻⁶, λ_kh = α/(1−2α). Condensat Ψ (boson complexe, mc² ≈ 2,5–3 eV), L_TΨ = (c²λ_C²γ/2)|(n^μ∂_μ + iQ_T/λ_C)Ψ|², γ = 10⁻⁷ : verrouille le rythme de la phase du condensat sur celui de l'horloge.
Étage II (sur chaque tranche Σ_T de l'horloge) : L_II = −P_vac·g_T − χ_D U₁(|X|) + μ_vac(−D·P_vac) + ϖ_ρ[ρ_s − ρ̄_s − Δ_hφ_c] + … − (κ/2)4πG χ_D|DX|², X = P_vac + P_c, P_c = −Dφ_c, Δ_hφ_c = ρ_s − ρ̄_s. g_T = c²DΞ est l'accélération lissée de l'horloge. D, Δ_h : dérivée et laplacien sur la tranche. « L'action ne lit les vitesses de la charge que par l'Étage I, et l'Étage II ne la lit que par sa densité soutenue au repos et sa polarisation. »
Mouvement par rapport au feuilletage (v28, champ faible) : « Le mouvement des galaxies par rapport au feuilletage ne corrige la loi qu'à ≲ 2×10⁻¹¹, sans les corrections d'ordre un des théories de Blanchet et Marsat » [C]. « Une galaxie ne déforme presque pas les tranches : K − 3H/c ~ 10⁻⁶ H/c dans son voisinage. »

## Les couches (rotors)

Un rotor de la couche Δ ∈ [0, 1/3] est un vecteur interne S = (d, z) de norme Δ ; d est tangent aux tranches, z selon la normale. Dans un champ réduit y (tangent), énergie ½|y − d|² + ½(Δ − z)², minimum ½(√(Δ² + y²) − Δ)². Δ = |n·m|/3, n et m deux directions indépendantes dont l'une est isotrope ; m est la normale de l'horloge dans l'espace interne (dossier 1273). « La construction utilise la norme euclidienne de l'espace interne, que fournit le feuilletage ; avec la seule métrique lorentzienne, un rotor vivrait sur un hyperboloïde et la minimisation n'aurait pas de borne inférieure. »
Loi : g_b = 2B y[1 − K(y)], q = B y K(y), B = 6a₀, K(y) = ∫₀^{1/3} N(ξ)/√(ξ²+y²) dξ, N = 3ξ ; champ faible q ≈ √(a₀g_b), y ≈ (1/6)√(g_b/a₀).

## Dossier 1273 (perturbation P3, décalage Doppler)

Décalage δ = w(cos β cos θ_k + sin β sin θ_k cos φ) de l'énergie des couches (ξ = |cos θ_k|/3) ; à T = 0, les couches d'énergie E < |δ| sont retournées. ε_G(y→0) = (2/π) arccos[(1 − r²)/√((1+r²)² − 4r² cos²β)], r = 3w, ≈ (12/π) w sin β ; nul pour β = 0 tant que w < 1/3. À y fini : noyau K_w(y) = ∫₀¹ (c/3)/E · occ(c) dc, c = cos θ_k, E = √((c/3)² + y²), occ = 1 si E ≥ w sin θ_k, sinon 1 − (2/π) arccos(E/(w sin θ_k)) (β = π/2). Loi intacte (à 10⁻⁴) tant que w < y ; à g_b = 4×10⁻⁵ a₀, 99 % du supplément exige w ≤ 1,16×10⁻³.

## Hélium 3

Autti et al. 2020 : E(p) = ε(p) + p·v_s ; vitesse critique de Landau nulle, écoulement stable jusqu'à ≈ 0,2 cm/s ; N(0) = N_F v_s/c, c = Δ_P/p_F.

## Résultats anciens (version antérieure de la théorie, à réévaluer)

Dossiers 892 et 899 (début décembre 2026, version où l'Étage II couplait l'horloge au condensat par un lissage et un couplage γρ(Q_T − Ω)²) : le feuilletage est entraîné par la masse locale ; repère privilégié local = celui du halo de condensat (fraction entraînée d = 0,92–0,99 aux rayons mesurés) ; corrections ∝ (w/v_c)² r|∇d|. Le dossier 899 a corrigé 897 : le multiplicateur de lissage est nul dans un domaine borné ; la raideur de l'horloge vaut 2γΔ∞ρc².

## Données

SPARC (Lelli et al. 2016) : /home/claude/gkr/data/sparc/rotmod/*_rotmod.dat (colonnes : Rad [kpc], Vobs, errV, Vgas, Vdisk, Vbul [km/s], SBdisk, SBbul ; distance en en-tête) et /home/claude/gkr/data/sparc/SPARC_Lelli2016c.mrt (table des galaxies : inclinaison, qualité Q, etc.). a₀ = 1,132×10⁻¹⁰ m s⁻². g_obs = V²/R, g_bar = (Υ_d V_disk|V_disk| + Υ_b V_bul|V_bul| + V_gas|V_gas|)/R. Vitesse du Groupe local par rapport au fond cosmique ≈ 600–630 km/s.
