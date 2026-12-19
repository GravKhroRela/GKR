# 1229 — PROTOCOLE : nouvelle passe pépites sur le modèle stabilisé

Écrit le 19 décembre 2026, avant tout calcul. Demande de l'auteur : « refaire une passe pépite maintenant que notre modèle est bien stable ». Référence : la v27 du 19 déc. (copie `V/gkr_v27_ref.tex`), qui contient déjà les pépites 1222–1228 (annexe A : « Lecture de paires », « Géométrie du champ d'état », « Dictionnaire et limites de l'analogie », tableau 5, « La loi des rotors, une équation de gap critique », « Le point critique de Dirac et ses exposants »). **Analytique d'abord ; le numérique ne sert qu'à vérifier.**

Vocabulaire (décision de l'auteur) : « charge temporelle » ou « la charge », jamais « matière noire/sombre » ; pas d'« énergie sombre ».

Une pépite est une relation exacte ou structurelle, nouvelle par rapport à la v27, si possible avec une conséquence observable chiffrée. Verdicts : NOUVELLE, DÉJÀ DANS LA v27, FAUSSE, COÏNCIDENCE ; statuts [D]/[N]/[C]/[I]/[O]/[P].

## Pistes (liste d'E ; aucune n'est acquise)
- **P1 — Le seuil de Clogston cosmique.** L'article dit que la pénalité d'expansion, Π₀ = (P/2)λ_kh 9H²/c², « tient le rôle de l'énergie de Zeeman ». Si Π suit H(z)², alors à toute époque : ρ_nais(z) = Π(z)/σ*² en unités de ρ_crit(z) est constant ; ℓ(z) = ℓ₀/E(z) ; V_∞ = (2GK_u/πσ*²)^{1/2} ne dépend pas de z ; rayon de naissance r_nais(V, z) ∝ 1/E(z). Établir ces lois depuis l'action (vérifier que Π suit bien H(z)² et non H₀²), puis chiffrer : (a) cohérence avec la phrase « une galaxie de plus de ~50 km/s se polarise vers z ≳ 7 » ; (b) cohérence avec RC100 (z = 0,6–2,5 ; la loi à a₀ constant reproduit la fraction au rayon effectif) : les régions mesurées sont-elles polarisables à leur z ? (c) évolution en z de la bascule galaxies/groupes (seuils 25,1 / 12,6 / 6,3 ρ̄, bascule à 5×10¹²–1,2×10¹³ M☉ aujourd'hui) : une masse de bascule qui dépend de z serait une prédiction ; (d) ce que l'on ne peut pas dire (les parois ne sont pas des équilibres : un domaine né tôt garde-t-il sa taille ?). Lecture supraconductrice : l'expansion est le champ qui casse les paires ; il faiblit avec le temps.
- **P2 — Le champ moyen est-il exact ?** Les exposants β = 1, γ = 1, δ = 2 sont de champ moyen. Pour une théorie de Landau à terme |q|³, la dimension critique supérieure n'est pas 4. Les fluctuations peuvent-elles les changer ? L'Étage II est un problème elliptique classique sur les tranches, sans bruit : dire si cela rend le champ moyen exact, et ce qu'il en serait dans la réalisation quantique à quatre états (critère de Ginzburg, nombre de rotors par volume de cohérence si l'article permet de l'estimer).
- **P3 — Le mode d'amplitude du champ d'état.** Le champ d'état u (lagrangien −K_u/2 (∂u)², chaleur latente, pénalité) a-t-il un mode d'oscillation propre autour de l'état polarisé (analogue du mode de Higgs, 2Δ en BCS) ? Fréquence, longueur associée (comparer à ℓ et à ℓ/c), amortissement par la charge. Observable ou non.
- **P4 — Rapports d'amplitude universels au point de Dirac.** Au-delà des exposants : rapport des susceptibilités de part et d'autre de ε_G = 0, rapport des coefficients du champ résiduel et de la constante effective, saut éventuel d'une dérivée seconde de l'énergie. Nombres purs, à vérifier.
- **P5 — La normalisation de Tully–Fisher depuis Λ.** M_b = V⁴/(G a₀) avec a₀ = c²√(Λ/72) : chiffrer M_b/V⁴ en M☉ (km/s)⁻⁴ depuis Planck seul, avec la correction 5/8 si elle pèse ; comparer aux mesures publiées (citer seulement ce qui est vérifié) ; dire si l'article le dit déjà.
- **P6 — Le point critique est-il protégé ?** La présence de charge, de baryons ou d'un champ extérieur décale-t-elle la raideur effective (un ε_G induit, comme un dopage déplace un point critique) ? Si oui, la loi profonde serait détruite dans les milieux denses ; si non, dire quelle structure de l'action protège λ = 1 (le coefficient −(1−λ)²/8πG du champ propre s'annule à λ = 1).
- **Autres** : toute relation inattendue rencontrée en route.

## Critères
- Verdict et statut pour chaque piste ; formules vérifiées numériquement quand c'est possible ; constantes : H₀ = 67,4 km/s/Mpc, α = 3×10⁻⁶, Π₀ = 3,45×10⁻¹⁵ J/m³, σ* = 248 km/s, K_u ≃ 4×10²⁹ J/m, V_∞ ≃ 16,5 km/s, ℓ = 349 kpc, a₀ = 1,132×10⁻¹⁰ m/s², Ω_m = 0,315.
- Ne retenir que ce qui est exact ou chiffré, nouveau et utile ; dire franchement quand une piste est vide.
- Pour chaque pépite retenue, proposer une phrase LaTeX prête à insérer (français, notations de la v27).

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité : pas d'E séparé ; le rapport de V tient lieu d'analyse, relu par E avant le bilan.
