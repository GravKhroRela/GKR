# 1246 — PROTOCOLE : dériver V_∞ (vitesse seuil des naines) d'un critère de stabilité de la charge

Écrit le 19 décembre 2026, avant tout calcul. Ordre de l'auteur : « lance tout et reviens avec des résultats ». Identité (1243) : K_u = πσ*²V_∞²/(2G), donc **dériver K_u ⇔ dériver V_∞ ≈ 16,5 km/s**, la plus petite vitesse asymptotique d'une galaxie polarisée (tri des naines, seuil de Hardy). Lecture de E [I] : ℓ² = πV_∞²/(2Gρ_nais) = λ_J²/2, où λ_J = V_∞√(π/Gρ_nais) est la longueur de Jeans d'un milieu à la densité de naissance ρ_nais = f_n ρ_crit (f_n = 3λ_kh c²/2σ*² ≈ 6,58) avec V_∞ comme vitesse du son. Piste : V_∞ fixé par un seuil de stabilité gravitationnelle de la charge, non par une liaison microscopique. Analytique d'abord. Vocabulaire : « charge temporelle » / « la charge » ; jamais « matière noire/sombre », « énergie sombre », « écrantage » ; **jamais « poser la paroi »**. Ne jamais utiliser f_n ≈ 2π²/3 (coïncidence, 1243).

## Références
v27 (`V/gkr_v27_ref.tex`) : tri des naines, V_∞, seuil de Hardy (constante 1/4), N = σ*⁴/4πGK_u = σ*²/(2π²V_∞²) ≈ 11,3, sélection (gain de chaleur latente σ*², pénalité Π₀, ρ_nais), loi et V⁴ = GM_b a₀, cohésion κ, fréquence ω₀² = 4πGρ𝒱'', phonon de la charge (c_s), bascule à σ_iso ≈ σ*. Rapports `V/ref_V_*.md` : 1233, 1240 (naines isolées, K_u ≳ 0,12 K_u,v27, Grand Nuage), 1243, 1244.

## Questions
1. **Comment V_∞ entre aujourd'hui [D].** Retracer exactement la dérivation du seuil des naines dans la v27 (Hardy, barrière, rôle de K_u, de σ*, de Π₀) ; montrer en quoi V_∞ est la seule donnée ajustée et ce qu'elle encode physiquement.
2. **Critères de stabilité candidats [D, N].** Pour un domaine polarisé naissant (densité ρ_nais, support par la loi, chaleur latente σ*², pénalité Π₀), écrire les critères disponibles dans l'action sans K_u : (a) Jeans de la charge à ρ_nais (ω_J = √(4πGρ_nais) = √(3f_n/2)H ≈ 3,14H ; vitesse de la charge, dispersion σ*, c_s de la charge, a₀ et H) ; (b) seuil de la loi profonde : galaxie dont le domaine actif atteint r ~ √(GM_b/a₀) avant la densité de naissance (relation entre V⁴ = GM_b a₀ et ρ_nais) ; (c) temps : formation avant que la pénalité ∝ H²(z) ne ferme ; (d) tout autre critère suggéré par la structure (autosimilarité, bascule à σ*, rapport V_∞/σ* = 1/(π√(2N))). Pour chacun : la vitesse seuil qu'il donne en fonction de (G, a₀, H, σ*, λ_kh, c, κ) **sans K_u**, et sa valeur numérique.
3. **Comparaison aux données [C].** Comparer chaque prédiction à V_∞ ≈ 16,5 km/s et à la borne K_u ≳ 0,12 K_u,v27 (1240), c'est-à-dire V_∞ ≳ 5,7 km/s. Données des naines isolées (Read et al. 2017/2019 ; LITTLE THINGS ; vérifier en ligne) : vitesse des plus petites galaxies qui suivent la loi. Dépendance en z prédite (V_∞ constant dans la v27).
4. **Risque de coïncidence [N].** Faire le comptage « regarder ailleurs » comme 1243 (combien de combinaisons simples des vitesses et taux tombent à 10 % de 16,5 km/s) ; un critère ne compte que s'il est dérivé de l'action avec son coefficient.
5. **Synthèse franche.** V_∞ est-il dérivable ? Si oui, K_u l'est ; sinon, ce qui reste.

## Critères
Verdict par question ; statuts ; chiffres vérifiés numériquement ; références vérifiées en ligne sinon « de mémoire, non vérifié ». Aucune coïncidence présentée comme dérivation.

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité : le rapport de V tient lieu d'analyse, relu par E.
