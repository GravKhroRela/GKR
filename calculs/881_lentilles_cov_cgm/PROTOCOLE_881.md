# PROTOCOLE 881 — fixé AVANT calcul (3 déc. 2026)

Suite de 880 (critère non atteint : +18,2). Trois pistes, sans ajustement a posteriori.

1. Covariances (correction de la statistique, pas un paramètre libre).
   Vc² = g R avec g(R) = 4G ∫_0^{π/2} ΔΣ(R/sinθ) dθ (Mistele et al. 2024, exact).
   ESD supposés indépendants entre anneaux (bruit de forme ; hypothèse standard, cf. Mistele & Durakovic 2024).
   Matrice A discrète (interpolation linéaire en ln R, ΔΣ ∝ 1/R au-delà du dernier anneau).
   σ_ΔΣ² déduits par moindres carrés positifs de diag(A D Aᵀ) = σ_g,stat², calculés par tranche et par échantillon.
   Les erreurs systématiques sont ajoutées en diagonale.
   χ² = rᵀ C⁻¹ r sur R ≤ 300 kpc (sous-matrice de C complète).
2. CGM d'après la littérature.
   - f_CGM ∈ {0,3 ; 0,5} (Bregman+22 ≈ 0,3 ; Oren+24 jusqu'à ~0,8 ; Das+23 : suffisance baryonique à haute masse).
   - Profil β ∈ {0,45 (actuel) ; 0,35 (étendu)}, r_c = 0,1 R200, normalisé dans R200.
   - Dispersion des halos σ = 0,2 dex. Contraction de Blumenthal. Environnement de Mistele.
   - Ancrage observationnel : pour un halo M200 = 2×10¹² M☉, M_gaz(250 kpc) ≤ 1,26×10¹¹ M☉ (Bregman+22, 0,98 ± 0,28, à 1σ).
     Une combinaison qui viole cet ancrage est NON physique.
3. Isolement : sensibilité seulement (b_e × 1,5), hors critère ; Mistele/Brouwer jugent l'isolement fiable ≤ 300 kpc.

CRITÈRE : G − loi ≤ +9 (échantillon All, χ² avec covariance) pour au moins une combinaison physique (ancrage respecté).
Rapporter aussi LTG, ETG, ΛCDM, et le χ² diagonal.
