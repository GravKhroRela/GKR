# Protocole 931 — Cosmologie linéaire de GKR dans CLASS (fixé avant tout calcul, 3 déc. 2026)

## Données (non fiables par principe, dans `untrusted/planck_pr3/`)
Planck 2018 (PR3), miroir IRSA : spectres regroupés TT (R3.01), TE et EE (R3.02), TT non regroupé, et spectre théorique du meilleur ajustement ΛCDM TTTEEE+lowl+lowE+lensing (R3.01).
Code : CLASS v3.4.4 (lesgourg/class_public, commit 3ad9caf), compilé dans Claude Science.

## Étape A — Validation de l'outil (ΛCDM)
- Paramètres : ceux du fichier `base_2018_plikHM_TTTEEE_lowl_lowE_lensing.ini` livré avec CLASS (meilleur ajustement Planck 2018).
- Comparaison : D_ℓ lensés TT, TE, EE de CLASS avec le fichier théorique de Planck (produit par CAMB).
- Critères (fixés d'avance) :
  1. |ΔD_ℓ^TT|/D_ℓ^TT < 0,5 % pour 30 ≤ ℓ ≤ 2 500 ;
  2. sur chaque bin des spectres regroupés, |D_ℓ(CLASS) − D_ℓ(Planck théorie)| < 0,2 σ_bin pour TT, TE et EE ;
  3. χ² diagonal des spectres regroupés : |χ²(CLASS) − χ²(théorie Planck)| < 2 sur l'ensemble TT+TE+EE.
  Les spectres théoriques sont évalués au centre de chaque bin (la matrice de regroupement n'est pas publiée dans ces fichiers ; même traitement pour les deux modèles).
- Si A échoue, on s'arrête et on cherche la cause avant toute étape B.

## Étape B — GKR (E)
Structure (D, dossier 911) : baryons, photons et neutrinos ne couplent qu'à la métrique ; le secteur sombre de GKR est une poussière au premier ordre, à des corrections près. On ajoute dans CLASS, comme paramètres, les trois écarts identifiés en 911, dans le cadre de la matière noire couplée à un khronon (Blas, Ivanov, Sibiryakov, JCAP 10 (2012) 057 ; Audren, Blas, Ivanov, Lesgourgues, Sibiryakov, arXiv:1410.6514) :
1. renormalisation de G dans l'équation de Friedmann et dans l'équation de Poisson : G_cos/G_N − 1 = O(α), valeur de référence α = 1e-7, fenêtre [2e-8, 1e-6] ;
2. fraction Y de l'inertie de la poussière liée au repère de l'horloge : Y = γΔ∞, valeur de référence 1e-5 ;
3. terme de ressort, (kℓ_Ψ)² ≲ 3e-11 aux échelles du fond diffus.

Les équations sont prises dans les articles cités, sans réglage. Pour que les écarts soient mesurables numériquement, on calcule aussi Y = 1e-3, 1e-2 et 1e-1, et G_cos/G − 1 = 1e-4, 1e-3 et 1e-2 ; on vérifie la linéarité de la réponse, puis on l'extrapole aux valeurs de GKR.

Sorties : ΔC_ℓ/C_ℓ (TT, TE, EE, φφ), ΔP(k)/P(k) à z = 0, Δσ8, Δ(fσ8) à z = 0,5, Δχ² sur les spectres regroupés de Planck.

Critère de verdict (fixé d'avance) : GKR est indiscernable de ΛCDM au niveau linéaire si, aux valeurs de référence,
- max |ΔC_ℓ/C_ℓ| < 1e-3 pour 2 ≤ ℓ ≤ 2 500 ;
- |Δχ²| < 0,1 sur les spectres regroupés ;
- |Δσ8/σ8| < 1e-3.
Sinon, l'écart est chiffré et rapporté tel quel, avec la valeur de α ou de Y à partir de laquelle Planck le verrait (Δχ² = 4).

## Étape V (contrôle indépendant)
V ne lit pas E. Code séparé, en jauge newtonienne, écrit de zéro : équations linéaires sous-horizon de la poussière et des baryons avec les deux mêmes corrections, intégrées de z = 100 à 0 sur le fond ΛCDM. Comparaison avec E sur le taux de croissance f(k, z) et sur ΔP/P à k = 0,1 h/Mpc. Accord requis : écart relatif sur la correction < 10 % (correction amplifiée, Y = 1e-2).

## Ce qui n'est pas fait
Pas de chaînes MCMC ni de vraisemblance officielle de Planck (clik), impossibles à installer ici : comparaison à paramètres fixés.

## Avenant 1 (écrit avant tout calcul de l'étape B, 3 déc. 2026)
Après lecture de l'article d'Audren et al. (PDF déposé, copié dans `untrusted/arxiv_1410.6514/`), deux corrections aux valeurs de référence, sans changer les critères :
1. **Y.** La valeur Y = γΔ∞ ≈ 1e-5 venait du dossier 911, écrit avec γ = 0,1. Avec γ = 1e-7 (dossiers 922–925) et Δ∞ ∈ [3e-5, 1e-2], Y ≤ 1e-9. Valeur de référence : Y = 1e-9.
2. **α.** Le « α = 1e-7 » de la version initiale confondait deux constantes. Dans le cadre d'Audren et al., α est le couplage du khronon à la gravité. En GKR, α_T = 0 : l'horloge ne couple à la métrique que par la charge, si bien que G_cos = G_N au premier ordre (modèle de référence) et que les termes en α des équations (22)–(23) sont de l'ordre de la fraction d'énergie de l'horloge, γΔ∞² ≲ 1e-11. Ils sont omis dans l'implémentation (ordre dominant en α), ce qui est déclaré.
3. **Paramètres de l'équation du khronon.** c_χ² = 2Δ∞ (vitesse de l'horloge, D) ; β/α et B ne sont pas fixés par GKR : on prend les valeurs khronométriques avec condition PN (β/α = 1/2, B = 3c_χ² − 1) et on teste β/α = 0, B = 0 comme variante. Terme de masse c_χ²k_{Y,0}² : nul (variante) et 10³ H0² (variante) pour encadrer.
Les runs amplifiés (Y = 1e-3, 1e-2, 1e-1) restent ceux du protocole ; l'extrapolation se fait à Y = 1e-9.

## Avenant 2 (après les runs de l'avenant 1, avant ceux-ci ; 3 déc. 2026)
Erreur de correspondance relevée en relisant l'action de l'article (§ Action, bloc khronométrique) : GKR **a** un bloc khronométrique,
L_kh = (P/2)(α a² − λ_kh K²), β = 0, λ_kh = α/(1 − 2α), α = 1e-7 (fenêtre [2e-8, 1e-6]). L'avenant 1 s'appuyait sur un modèle de référence
antérieur (α_T = 0) et sur Δ∞ pour c_χ. Correspondance correcte avec Audren et al. (λ ≡ c2, β ≡ c1 + c3, α ≡ c4 + c1) :
α = 1e-7, β = 0, λ ≈ α ⇒ c_χ² = (β + λ)/α = 1/(1 − 2α) ≈ 1 ; β/α = 0 ; B = (β + 3λ)/α ≈ 3 ;
G_N/G_cos − 1 = (α + β + 3λ)/2 ≈ 2α = 2e-7 ; terme de masse c_χ² k_{Y,0}² = 3 Y Ω_dm H0²/(α(1 − Y)).
Les termes en α omis dans (22)–(23) sont donc d'ordre 1e-7 (et non 1e-11) : toujours quatre ordres sous les critères.
Runs ajoutés (même code, mêmes critères) : c_χ² = 1, β/α = 0, B = 3, terme de masse cohérent avec α = 1e-7, Y = 1e-3, 1e-2, 1e-1 ;
et, pour isoler l'effet du terme de masse, les mêmes avec terme de masse nul. Les runs de l'avenant 1 restent rapportés comme variantes.
