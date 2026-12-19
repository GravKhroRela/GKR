# 1230 — PROTOCOLE : une région liée paie-t-elle l'expansion ? (piste A pour la paroi, piste C en garde-fou)

Écrit le 19 décembre 2026, avant tout calcul. Accord de l'auteur : « on va faire ce que tu recommandes ». Référence : v27 du 19 déc. (copie `V/gkr_v27_ref.tex`). **Analytique d'abord.** Interdit : proposer de « poser la paroi » (fixer sa position à la main). Vocabulaire : « charge temporelle » / « la charge » ; jamais « matière noire/sombre » ni « énergie sombre ».

## Contexte
- La paroi d'un domaine ne tient pas au-delà du rayon d'épuisement r_ex : il manque au moins 1,6 Π₀ (paroi large), 13–17 Π₀ (paroi vers 230–300 kpc), 55–76 Π₀ (paroi mince) pour la Voie lactée ; le déficit vient surtout de la pénalité Π et de la raideur K_u (question ouverte « La paroi des domaines », bilan complet et voies fermées (i)–(vii)).
- La pénalité est −(P/2)λ_kh λ_tot K̄², K̄ = 𝒲[K] courbure des tranches de l'horloge. Comme λ_kh = α/(1−2α) donne c_s = c (équivalent à α₂ = 0, imposé par les pulsars), l'horloge est raide : K − 3H/c ~ 10⁻⁶ H/c dans une galaxie. La pénalité est donc payée au taux cosmique même dans un halo lié au repos.
- Dossier 1229 : la bascule galaxies/groupes se fait à V_f/√2 = σ* par le coût du champ, la pénalité n'entrant que par le bord ; V_∞ (naissance des naines) ne contient pas Π.

## Piste A — la pénalité lit l'expansion de la charge
Variante A1 : remplacer K̄ par θ̄_c/c, où θ_c = ∇_μ u_c^μ est l'expansion du courant de la charge (u_c^μ = j^μ/|j|, courant conservé du condensat), lue à travers un lissage. Sur le fond, θ_c = 3H : Π₀ inchangé. Dans un halo lié où la charge est au repos (soutenue), θ̄_c ≈ 0.
Variante A2 : même idée avec le flot moyen de toute la matière lissé sur une grande échelle (Mpc), si A1 pose problème.
Questions :
1. **Définition.** θ_c est-il bien défini et lisse (multi-flots, vitesse de phase du condensat, charge non polarisée à dispersion) ? Quelle échelle de lissage faut-il pour que les mouvements internes ne paient pas une pénalité énorme ? Chiffrer : avec θ ~ V/L dans une galaxie, (θ/3H)² ~ 10⁴–10⁵ ; avec le lissage actuel ℓ_Ψ = 0,5 pc, que coûterait le moindre écoulement de la charge dans un domaine (comparer à σ*²ρ et à l'énergie cinétique de la charge) ? Le terme raidit-il la charge contre la compression (effet sur la convergence vers la loi, sur l'accrétion) ?
2. **Paroi.** Refaire le bilan de paroi (identité de la v27 : Π(λ_c) + 2K_u∫u'²/r dr + C − J_c = 0) avec Π → Π(θ̄_c) nul dans la région liée et égal à Π₀ au-delà du rayon de retournement. Existe-t-il une sphère stationnaire ? Où est la paroi pour la Voie lactée (comparer r_ex, R₂₀₀, rayon de « splashback », rayon de retournement) ? Le déficit dû à K_u seul est-il couvert ?
3. **Ce qui ne doit pas casser.** Fond non polarisable (λ = 0 sur le fond : le terme ne touche pas la cosmologie linéaire ?) ; naissance des naines (V_∞) ; bascule galaxies/groupes et parois des groupes (1,9 / 0,24 R₅₀₀) ; non-percolation le long de la toile (borne basse de α : filaments et feuillets ont θ ≠ 3H) ; principe d'équivalence (la matière ordinaire ne voit toujours que la métrique ?) ; causalité, stabilité, positivité de l'énergie ; conservation du tenseur.
4. **Signature.** Si A marche : prédiction observable (bord des domaines lié au rayon de retournement ou au splashback ; lentilles).

## Piste C — ce que les observations exigent
Taille minimale du domaine polarisé exigée par SPARC (dernier point ≤ 0,42 r_ex) et par les lentilles faibles (RAR de Mistele et al. 2024 jusqu'à ~1 Mpc ; vérifier en ligne), en distinguant ce qu'exigent les observations de ce qu'exige la construction (l'inventaire de charge borne déjà la loi au-delà de r_ex).

## Critères
Verdict par question ; statuts [D]/[N]/[C]/[Ca]/[I]/[O]/[P] ; chiffres vérifiés numériquement. Si A1 échoue, dire pourquoi et si A2 évite l'échec. Ne rien forcer.

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
