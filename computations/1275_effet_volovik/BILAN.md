# 1275 — BILAN : effet Volovik — le mouvement par rapport au feuilletage ne remplit pas la ligne de nœuds

20 décembre 2026. E : E/e1275.py (SPARC), e1275_b.py (relation d'accélération radiale de lentille KiDS). V : V/v1275_loi.py, v1275_sparc.py ; E/ jamais lu par V.

## Verdict

**Il n'y a pas d'effet Volovik dans la GKR [D, E et V].** L'action de la v28 ne laisse aucune vitesse entrer dans l'énergie des couches : l'Étage II ne lit que des quantités prises sur la tranche de l'horloge (champ des baryons tangent, densité soutenue au repos), et l'étiquette d'une couche, Δ = |n·m|/3, est une direction interne paire, non une impulsion. Un décalage linéaire δ = w(n·v̂) est interdit ; le premier terme permis est d'ordre (v/c)², w_eff ~ 4×10⁻⁶ à 600 km/s, peut-être multiplié par α, très loin de tout seuil (accord avec la correction ≲ 2×10⁻¹¹ de la v28). C'est une différence de fond avec l'hélium 3, où l'étiquette d'une quasi-particule est son impulsion.

## Résultats

1. **Dictionnaire [D, O]** : l'hypothèse (a) (aucune vitesse n'entre) découle de l'action telle qu'écrite. L'hypothèse (b) (boost entre repère de la charge et repère de l'horloge) est indécidable en l'état : il faudrait construire les rotors dans le repère de la charge (z ∥ u), ce que l'action ne fait pas ; même alors, le boost décalerait le champ y → y + O(v/c), non l'énergie des couches (V).
2. **Référentiel [Ca, V]** : dans la v28, le feuilletage n'est pas entraîné par une galaxie (δK ~ 10⁻⁶ H/c, vitesse d'entraînement de l'ordre du mm/s). Le repère pertinent serait le repère cosmique (≈ 600 km/s pour le Groupe local). L'entraînement des dossiers 892 et 899 appartenait à une version antérieure (couplage de lissage) et ne vaut plus.
3. **Loi modifiée pour un décalage hypothétique w [D, C]** : 1 − K_w(0) = (2/π) arctan(3w) exactement ; à y fini, δK = (6w/π)[√(1 − a²) − a arccos a], a = y/w (V) ; loi exactement intacte pour y ≥ w ; sous le seuil, g_obs → g_b π/(12w) (pente 1, écart négatif). Seuil de 1 % : y* = 0,90 w, g_b* = 29,9 w² a₀ (V) ; E retrouve w_max ≈ 1,16×10⁻³ à 4×10⁻⁵ a₀ (dossier 1273).
4. **SPARC [N, E et V]** : aucun point sous 10⁻³ a₀ (minimum 7,35×10⁻³ a₀ avec la sélection de la v28, 2 696 points, 147 galaxies ; 1,8×10⁻³ a₀ sans coupure). SPARC n'a pas de levier sur cet effet : toutes les hypothèses sont compatibles, borne w ≲ 4×10⁻² seulement (V). La prémisse du protocole (« dans la gamme de SPARC ») était fausse.
5. **Lentille KiDS (hors protocole, E) [N, indicatif]** : relation d'accélération radiale de Brouwer et al. 2021 (galaxies isolées, 15 points de 1,2×10⁻⁵ à 3,5×10⁻² a₀, covariance complète, g_obs = 4GΔΣ). Sans gaz chaud, les données sont 30 à 50 % au-dessus de la loi entre 2×10⁻⁵ et 10⁻³ a₀ (χ² de la loi : 131 pour 15 points), et un décalage w ≥ 10⁻³ aggraverait l'accord (borne Δχ² ≤ 4 : w ≤ 1,0×10⁻³, soit v ≤ 300 km/s si w = v/c). Avec gaz chaud, les données tombent sous la loi aux plus faibles champs (0,18 à 1,2×10⁻⁵ a₀) et un w ~ 3×10⁻³ « améliore » le χ² de 340 : signe des systématiques (gaz chaud aux grands rayons, conversion approchée), non d'un effet. Pas de borne robuste par cette voie.

## Points à signaler

- **Libellé « 4×10⁻⁵ a₀ »** : c'est le champ le plus faible testé par la lentille, non par SPARC (≥ 7×10⁻³ a₀). Les bilans 1272–1274 et le contexte de 1272 le disaient « de SPARC » : à corriger dans le texte, les bornes restent justes.
- **Relation de lentille en forme RAR** : avec les masses stellaires fixées et g_obs = 4GΔΣ, la loi a χ² = 131/15 sans gaz chaud ; l'ajustement des profils ΔΣ par tranche avec M_b libre (dossiers 1269, 1271) reste la confrontation de référence.

## Conséquences pour la théorie

1. La GKR est immunisée contre l'effet Volovik par la structure de son vide : les couches sont des directions internes, non des impulsions. La v28 peut l'énoncer dans le dictionnaire de l'hélium 3 (annexe A), comme une limite de l'analogie.
2. Si une complétion future construisait les couches dans le repère de la charge, la loi aux champs les plus faibles des lentilles mesurerait la vitesse par rapport au fond cosmique ; c'est un test de cette complétion, non de la v28.
