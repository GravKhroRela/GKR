# 1235 — PROTOCOLE : rendre le modèle dynamique (1) — inventaire du statique, et raideur payée par le mouvement des porteurs

Écrit le 19 décembre 2026, avant tout calcul. Demande de l'auteur : « je veux pousser au maximum le modèle et le rendre totalement dynamique ; étant donné que la charge se déplace, il faut attaquer ce problème ». Références : v27 (`V/gkr_v27_ref.tex`) ; rapports 1227, 1232, 1233, 1234 (`V/ref_V_*.md`). **Analytique d'abord.** Interdit : « poser la paroi ». Vocabulaire : « charge temporelle » / « la charge » ; jamais « matière noire/sombre », « énergie sombre », « écrantage ».

Programme en étapes. Ce dossier est l'étape 1 (inventaire et Gor'kov cinétique) ; les étapes suivantes (dynamique complète des rotors à l'Étage I ; paroi en mouvement avec la charge) seront protocolées d'après ses résultats.

## Constat
- 1233 : K_u n'est pas déductible ; chez Gor'kov la raideur normalisée vaut τ n ħ²/4m (Vagov et al. 2012) : c'est l'énergie **cinétique** des porteurs appariés ; les rotors de la GKR sont statiques et n'ont rien pour la payer.
- Question ouverte « Rotors dynamiques » de la v27 : passer la dynamique des rotors à l'Étage I demande (a) une action d'énergie positive qui garde la bonne densité gravitationnelle, (b) une inertie des liens portée par la même déformation que la cohésion (sinon le front dépasse c à la paroi, v/c ≥ 1,0006), (c) le couplage au courant du condensat, à la métrique et à l'horloge, avec la stabilité du système couplé.
- 1227 : un pseudo-spin dynamique du champ d'état (phase de Berry, Fubini–Study, effet tunnel) tourne sur place ; il ne déplace rien (théorème gyrotrope).
- La charge, elle, se déplace : condensat Ψ de bosons (paires de trios [I]) avec un terme cinétique (𝓛_Ψ), masse m non fixée (fenêtre 2×10⁻²⁰ eV ≲ m ≲ 1,8 eV dans l'article ; vérifier).

## Questions
1. **Inventaire [D].** Dresser la liste exacte de ce qui est dynamique (terme cinétique, vitesse de propagation) et de ce qui est instantané ou figé dans l'action de la v27 : métrique, horloge, condensat, champs d'état u_k, polarisations de l'Étage II, rotors et couches, lissage, étiquettes. Pour chaque élément statique, dire si ce caractère est une approximation (régime quasi statique justifié par des temps), une contrainte (multiplicateur) ou un postulat, et ce que coûterait de le rendre dynamique (degrés de liberté, causalité, énergie positive).
2. **Candidat A : l'activité comme appariement de la charge, raideur cinétique du condensat.** Si l'activité λ est l'état d'appariement de la charge (paires de trios), la raideur de Ginzburg–Landau vient de l'énergie cinétique ħ²/2m du condensat : K ~ ħ²n/(4m) × (normalisation). Établir la forme exacte depuis 𝓛_Ψ (et 𝓛_TΨ) ; chiffrer. Estimation d'E (ordre de grandeur seulement) : pour atteindre K_u = 4×10²⁹ J/m avec ρ = 10⁻²² à 10⁻²⁰ kg/m³ il faudrait m ~ 10⁻²⁴ eV, sous la fenêtre de l'article : vérifier ou corriger. Une telle raideur dépend de la densité (∝ ρ/m²) : nulle là où la charge s'épuise (paroi au-delà de r_ex), forte dans les naines. Conséquences : tri des naines (le seuil de Hardy à raideur constante devient quoi ?), bilan de paroi, compatibilité avec la masse m demandée ailleurs (convergence, cœurs, forêt Lyman-α si m très faible).
3. **Candidat B : trios mobiles sur le réseau des rotors.** Des porteurs (trios) sautant d'un site à l'autre avec une amplitude t (vitesse caractéristique v ~ td/ħ) donnent une raideur de type Gor'kov K ~ n_t t d² × (facteur) liée à leur appariement. Écrire le modèle minimal (sauts + appariement à point de Dirac, cohérent avec l'équation de gap de l'annexe), calculer la raideur, dire ce qui est déduit et ce qui est posé, et si elle peut valoir K_u sans contredire le reste (échelle du meV des trios, ε_p ≈ 0,56 meV ; pas de Planck κ_ℓd² = πℓ_P²).
4. **Ce que chaque candidat change.** Pour A et B : forme de la raideur (constante, ∝ ρ, ∝ q²…), tri des naines (V_∞), part K_u du déficit de paroi, inertie et causalité à la paroi (exigence (b) de la v27), énergie positive, principe d'équivalence.
5. **Synthèse et suite.** Le candidat le plus prometteur, ce qu'il faudrait écrire dans l'action (forme LaTeX), et le protocole recommandé pour l'étape 2 (dynamique complète des rotors à l'Étage I) et l'étape 3 (paroi avec charge en mouvement). Dire franchement si aucun candidat ne tient.

## Critères
Verdict par question ; statuts [D]/[N]/[C]/[Ca]/[I]/[O]/[P] ; chiffres vérifiés numériquement ; références vérifiées en ligne (Gor'kov, raideur superfluide, modèles de bosons/fermions sur réseau, contraintes sur la masse d'un condensat très léger). Ne rien forcer.

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
