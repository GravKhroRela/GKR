# Correspondance entre les résultats calculés de l'article et les scripts

L'article marque **C** (calculé puis recalculé par un second code indépendant) ou **Ca** (calculé une fois) 86 résultats numériques. Cette table relie chacun au script qui le produit et indique l'état de sa vérification dans ce dépôt.

**États possibles :**
- **reproduit** : le script tourne depuis le dépôt et redonne le chiffre de l'article ;
- **script présent** : le script est dans le dépôt, mais la comparaison chiffre par chiffre n'est pas encore faite ;
- **données manquantes** : le script est présent, mais la table d'entrée n'a pas été conservée ;
- **à reconstruire** : le code d'origine n'a pas été conservé et doit être réécrit.

Passe de validation complète (3 déc. 2026) : 139 scripts, 123 sans erreur au premier passage ; 9 des 16 échecs étaient des questions d'ordre ou d'arguments, réglées ci-dessous et relancées sans erreur ; restent RC100 (données), 812 (données), 880 (durée) et un fragment.

Commande type, depuis la racine : `python lancer.py <script> [arguments]`. `lancer.py` exécute le script depuis la racine et retrouve les fichiers voisins qu'il ouvre par un nom simple, y compris ceux d'un script qu'il lit lui-même.

**Arguments et ordre d'exécution.**
- `882_cgm_sz` (E et V) prend les quatre f_CGM par tranche de Mistele : `0.30 0.36 0.52 0.49` (valeurs centrales, Das et al. 2023 et Bregman et al. 2022).
- `879_sparc_halo_baryonique/e_879b.py` lit la sortie de `e_879.py` : lancer `e_879.py` d'abord.
- `817_banc_GKR0/V` : lancer `sB_fit.py` (Ud = 0,5 par défaut) puis `sB_fit.py 0.6`, ensuite `sB_tenue.py`, `sB_convergence.py`, `sI_degenerescence.py`, `sI_info.py`.
- `833_critere_epoque/V` : lancer `v833_zones.py` avant `v833_detail.py`, `v833_kids.py` et `v833_tests.py`.
- `881_lentilles_cov_cgm/E/e_881c.py` prend f_CGM, β et le facteur sur b_e : `0.3 0.45 1.0` (cas de référence, Δχ² = +11,9).
- `880_lentilles_dispersion/e_880.py` dépasse 20 minutes.
- `850d_selection/E/bord_exact.py` est un fragment lu par un autre script du même dossier ; il ne se lance pas seul.
- `812_super_spirales_bis/E/e_812.py` attend une table de super-spirales au format de l'époque (avec une colonne `logjs`) que le dépôt ne contient pas ; la table de Di Teodoro et al. 2023 du dépôt n'a pas ce format.
- `795_rc100` attend la table de Nestor et al. 2023, qui n'est pas dans le dépôt.
- Les figures et fichiers intermédiaires (`.png`, `.npz`, `.npy`) sont écrits à côté des scripts et ne sont pas suivis par git.

## Action, constantes, estimateur (sections 3 et 4)

| Résultat | Statut | Script | État |
|---|---|---|---|
| Masses grave/inerte des deux branches, $(1-\gamma)/(1+\gamma)$ | D, C | `calculs/922_estimateur_pair/principe_equivalence_branches.py` | reproduit |
| Estimateur pair : dispersion vraie retrouvée avec 0, 10 et 45 % d'antiquanta ; zéro dans le mode homogène | C | `calculs/922_estimateur_pair/estimateur_melanges.py` | reproduit |
| Effet du filtre $\ell_f$ sur $\sigma^2$ (≈ 1e-4 près de $\sigma_*$, 0,2 % à 1 500 km/s) | C | `calculs/922_estimateur_pair/estimateur_melanges.py` (colonne « filtré ») | reproduit (mesuré à 10 λ_C ; varie comme $\ell_f^2$) |
| Seuils effectifs le long de profils NFW (252–254 km/s ; 275–500 km/s dans un amas) | C | — | à reconstruire |
| Intégrale des rotors, $\tilde G$, $\tilde D$, écart de 3,53393 % à MOND « simple » | D, C | `calculs/930_reconstructions/rotors_loi_spinodale.py` | reproduit |
| Exposant $p$ : vitesse $c_s^2 = c^2/(p-1)$, finitude au cœur des trous noirs | D, C | — | à reconstruire |
| Vitesses du système couplé à $\gamma = 10^{-7}$ | Ca | — | à calculer |
| Limite de faible occupation dans les amas | Ca | — | à reconstruire |
| Borne basse de $\alpha$ (naines en mouvement rapide) | C | — | à reconstruire |

## Structure canonique (section 5)

| Résultat | Statut | Script | État |
|---|---|---|---|
| Énergie normale de l'Étage II dans des disques exponentiels ($\max|P_{vac}|/|P|$, $\varepsilon_{II} \ge 0{,}55\,U_u$ ou jusqu'à $-0{,}35\,U_u$) | C | — | à reconstruire |
| Densité normale totale positive dans ces disques (facteur > 1e9) | C | — | à reconstruire |
| Trou noir statique : $N(r_s) = 0{,}3439$, $r_{UH} = 0{,}7095\,r_s$ | C | `calculs/930_reconstructions/trou_noir_sonde.py` | reproduit (0,343889 ; 0,70955) |
| Raccord à profil d'écoulement prescrit, déplacement de $N(r_s)$, branches selles | C | — | à reconstruire |
| Adjoint du lagrangien local à poids gelés (6e-9) | C | `calculs/925_verifications/adjoint_positivite.py` | reproduit |

## Équations, sélection des phases (sections 6 et 7)

| Résultat | Statut | Script | État |
|---|---|---|---|
| Potentiel effectif du condensat en phase souple ; expulsion $a_r$ | D, C | `calculs/850d_selection/`, `calculs/850_confinement/` | script présent |
| Spinodale $g_* = 0{,}228\,a_0$, $\Sigma_* \simeq 30\,M_\odot\,\mathrm{pc^{-2}}$ | D, C | `calculs/930_reconstructions/rotors_loi_spinodale.py` | reproduit (0,2284 $a_0$ ; 29,5) |
| Naissance : $g_b \gtrsim 4\,g_c$, masse minimale $\sim 10^5\,M_\odot$ | C | `calculs/853_naissance_baryons/`, `calculs/850d_selection/` | script présent |
| Probabilités de naissance (SPARC, Draco, Ursa Minor, Sextans, Leo II, Fornax) | C | `calculs/853_naissance_baryons/E/e_853.py`, `calculs/847_naines_spheroidales/` | script présent |
| Propagation : coût de sélection 5 à 20 fois sous l'énergie du ressort | C | — | à identifier |
| Rayon critique d'une poche souple (~2 pc, ~0,4 pc) | Ca | — | à identifier |
| Systèmes chauds : dispersion de Jeans, bulle souple ≤ 1,3 kpc, transition vers $10^{13,1}\,M_\odot$ | C | `calculs/859_deux_fluides/`, `calculs/860_elliptiques/`, `calculs/809_depairage/` | script présent |
| Masse ajoutée par une loi étendue à 1 Mpc (+90 %, +200 %) | C | `calculs/843_bord_gauss/`, `calculs/838_plateau_lentilles/` | script présent |

## Structure causale et champ faible (sections 7 et 8)

| Résultat | Statut | Script | État |
|---|---|---|---|
| Cônes de l'Étage I, vitesse de front de l'horloge | D, C | — | à reconstruire |
| Vitesse de groupe des branches du condensat avec le filtre | C | `calculs/922_estimateur_pair/causalite_filtre.py` | reproduit |
| Positivité cinétique : flot local à 0,9 c, flot moyen relativiste | C | `calculs/925_verifications/adjoint_positivite.py` | reproduit |
| Borne nodale $\lambda_{kh} > 2{,}6\times10^{-68}$ | D, C | — | formule analytique ; contrôle numérique à reconstruire |
| Système solaire : $3\times10^{-18}\,\mathrm{m\,s^{-2}}$ à Saturne, $|Q_2| \simeq 6\times10^{-31}\,\mathrm{s^{-2}}$ | C | — | à reconstruire |
| Binaires larges ($5\times10^{-5}$ à 10 000 UA ; $1{,}2\times10^{-3}$ à 30 000 UA) | C | — | à reconstruire |
| Mouvement par rapport au feuilletage : correction $0{,}3\times4\gamma\Delta_\infty(w/c)^2/\alpha$, régime rigide | C | — | à reconstruire |
| Paramètres $\alpha_1$, $\alpha_2$ effectifs de l'Étage II (~1e-13) ; rayonnement d'ordre $\alpha$ | Ca | — | estimations analytiques |

## Cosmologie (section 9)

| Résultat | Statut | Script | État |
|---|---|---|---|
| Croissance linéaire : taux de poussière pour $\gamma$ de $10^{-7}$ à 0,5 | C | `calculs/925_verifications/croissance_lineaire.py` | reproduit |
| Redistribution : signal supprimé par $(kR_G)^2$ | Ca | `calculs/886_lss_cov/` | script présent |
| Spectres du fond diffus et P(k) : GKR = ΛCDM à ≲ 2e-8 près (Y ≤ 1e-9, α = 1e-7), CLASS confronté à Planck 2018 | C | `calculs/931_class/` | reproduit (nouveau, dossier 931) |

## Confrontations (section 10)

| Résultat | Statut | Script | État |
|---|---|---|---|
| SPARC : biais −0,012 dex, dispersion 0,133 dex (2 693 points) ; χ² réduit médian 3,37, Υ = 0,43 | C | `calculs/817_banc_GKR0/` (banc), `calculs/833_critere_epoque/` | script présent |
| SPARC, 169 galaxies sur 175 à moins de 5 % de la loi | C | `calculs/879_sparc_halo_baryonique/e_879.py`, `V/v_879.py` | reproduit |
| Correction de disque jusqu'à 0,14 dex | C | — | à reconstruire |
| Lentilles (Mistele 2024) : χ² = 63,6 / 72,6 / 115,5 | C | `calculs/882_cgm_sz/E/e_882.py 0.30 0.36 0.52 0.49` ; contrôle `V/v_882.py` mêmes arguments | reproduit (E : 63,6 / 72,6 / 115,5 ; V : G − loi = −10,2) |
| Lentilles : tardives 41,6 ; gaz chaud uniforme Δχ² = 11,9 | C | `calculs/880_lentilles_dispersion/`, `calculs/881_lentilles_cov_cgm/` | script présent (880 dépasse 15 min) |
| KiDS-1000 : loi et fonction « simple » indiscernables (χ² = 83,6 et 85,1) | C | `calculs/871_lentilles_loin/` | à ajouter |
| X-COP : $M_{dyn}/M_{HSE} = 1{,}05\pm0{,}14$ et $1{,}06\pm0{,}24$ | C | `calculs/845_budget_baryons/` | script présent |
| Boulet : cœurs figés | C | `calculs/856_boulet/` | script présent |
| Groupes X figés jusqu'à 100–500 kpc, +0,2 à +0,5 dex | C | `calculs/860_elliptiques/` | script présent |
| Super-spirales (Di Teodoro 2023) : 13 halos souples, 2 figés | C | `calculs/861_super_spirales_sigma/` | script présent |
| Naines sphéroïdales classiques | C | `calculs/847_naines_spheroidales/`, `calculs/854_naines_sparc_amas/` | script présent |
| RC100 : fraction de masse manquante 0,32 prédit, 0,29 observé | C | `calculs/795_rc100/` | données manquantes (transcription de la table 3 de Nestor et al. 2023 non conservée) |
| RC100 sous la règle de conservation | Ca | `calculs/795_rc100/` | données manquantes |

## Questions ouvertes et barres (section 11)

| Résultat | Statut | Script | État |
|---|---|---|---|
| Défaut de verrouillage dans les halos virialisés | C | — | à reconstruire |
| Seuil de croisement et valeurs de $\alpha$ correspondantes | D, C | — | à reconstruire |
| Barres : densité de condensat disponible jusqu'à la corotation | C, Ca | — | à reconstruire |
| Barres : couple du condensat libre, 0,07–0,17 du couple ΛCDM, ℛ ≈ 1,24 à 5 Gyr (sous l'hypothèse adiabatique) | Ca | `calculs/932_barres_couple/E/e_932_sim.py 300000` puis `e_932_analyse.py` | nouveau (dossier 932), V à faire |

## Secteur primordial (annexe C)

| Résultat | Statut | Script | État |
|---|---|---|---|
| Abondance $n_c \simeq 0{,}24$–$0{,}27\,m|\Psi_{min}|^2$ | Ca | `calculs/925_verifications/primordial_fond.py` | reproduit (reconstruction) |
| Charge par quantum 0,1–0,3, au plus 0,5 | Ca | `calculs/925_verifications/primordial_fond.py` | reproduit (reconstruction) |
| Part non quadratique 0,05–0,4 % à $T_{osc}$, sous 1e-3 avant 2,5–4 $t_{osc}$ | Ca | `calculs/925_verifications/primordial_fond.py` | reproduit (reconstruction) |
| Amplification des perturbations ≤ $e^{5,4}$, pas de fragmentation | Ca | `calculs/925_verifications/primordial_perturbations.py` | reproduit (reconstruction) |
| Suivi du minimum induit sur 14 décades (0,75–1,05) ; $\rho_\Psi/\rho_{rad}$ | Ca | — | à reconstruire |
| Condition (iii) sur le signe de la charge | Ca | — | à reconstruire |
| Isocourbures d'inflation et rapport tenseur–scalaire | Ca | `calculs/886_lss_cov/primordial/` | script présent |

Les résultats des études antérieures au dossier 787, et ceux des dossiers 897 à 920, n'ont pas de code conservé : ce sont les lignes « à reconstruire ». Les reconstructions déjà faites sont dans `calculs/922_estimateur_pair/`, `calculs/925_verifications/`, `calculs/926_audit/` et `calculs/930_reconstructions/`.
