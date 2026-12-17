# 1194 — E : le facteur 2 et le complément dans les rotors

17 décembre 2026. Code : e1194.py (algèbre, cadran A, SPARC, amas) ; sorties e1194_sparc_{moster,capped,vflat}.csv. Unités a0.

## Q1 — Limite de Newton [D]
Pour A = 0, F_0(y) − F_0(0) = y²/2 : ℰ = 72[y²/2 + (z − y)²/2 − n z/12] est quadratique. Stationnarité :
- ∂_y : y − (z − y) = 0 ⇒ y = z/2 ;
- ∂_z : (z − y) − n/12 = 0 ⇒ z = n/6.
Donc **g = 6z = n exactement** : le vide de contraste nul donne Newton, sans réglage. Le partage reste égal : relais 2a = 6y = n/2, direct n/2. Contrôle numérique : g/n = 1,000, relais/n = 0,500.
Aux bornes : A = 1 donne la loi g⋆(n) (champ faible g ≈ √n, champ fort g ≈ n + 1) ; A = 0 donne Newton. **C1 : OUI.**

Lecture : « vide strictement non polarisé » = contraste A = 0 ; la contrainte cosmologique de l'auteur est exactement la limite de Newton du modèle réduit.

## Q2 — Le couplage charge–rotors [D pour l'algèbre, P pour le terme]
Terme ajouté 72·c·q·y/12. L'équation en z est inchangée (z = y + n/12) ; l'équation en y devient F_A′(y) − (z − y) + c q/12 = 0, soit F_A′(y) − y = (n − c q)/12 : **les rotors voient n_eff = b + (1 − c) q.** Avec c = 1, ils ne voient que les baryons, et g = 2a(b) + n/2 = G_A(b) − b/2 + n/2 = G_A(b) + q/2. **C2 : OUI pour l'algèbre.**
- **Condition cosmologique** : à A = 0, le couplage donne g = b + (1 − c/2) q (contrôle : 0,55 pour n = 0,7, q = 0,3, c = 1). La charge compterait pour moitié même dans le vide non polarisé, ce qui changerait le CMB. Il faut donc **c = 0 hors domaine** : le couplage n'existe que dans un domaine ouvert, là où la charge est polarisée (sa polarisation P_c est nulle dans le fond non polarisé). Forme minimale : c = 1 dans le domaine, 0 dehors, liée à l'ouverture du domaine et non à A.
- **c = 1 naturel ou réglé ?** Si les rotors répondent à X = P_v + Σλ_k P_c,k et que la charge porte déjà la polarisation qu'elle induirait, sa source dans le canal du relais est déjà comptée : c = 1 correspond à λ = 1 (la charge polarisée entière). Ce n'est pas dérivé ici : **c = 1 est posé** (C2 PARTIEL sur ce point).

## Q3 — Le complément par le contraste [D pour l'équivalence, P pour la règle]
Avec c = 1, g(A) = 2a_A(b) + (b + q)/2 croît de **b + q/2 (A = 0)** à **g⋆(b) + q/2 (A = 1)** (monotone en A, car a_A(b) croît avec A à b fixé). Contrôle : b = 1, q = 0,3 : g = 1,150 / 1,413 / 1,822 pour A = 0 / 0,5 / 1 ; règle du maximum 1,672, dans l'intervalle.
Donc :
- si q/2 < p⋆(b), il existe un unique A ∈ ]0, 1[ qui donne g = g⋆(b) : les rotors complètent ;
- si q/2 ≥ p⋆(b), même A = 0 dépasse la loi : A = 0, g = b + q/2.
**La règle g = b + max(p⋆, q/2) équivaut à « A = la valeur qui donne la loi, bornée à [0, 1] ».** C3 : OUI pour l'équivalence, **PARTIEL** pour l'origine : aucun principe variationnel n'est trouvé ici qui fixe A sur la loi (à A libre, F_A décroît avec A et pousse A → 1, donc vers g⋆(b) + q/2, au-delà de la loi). Il faut un terme qui pénalise g > g⋆(b) ou qui donne au contraste une cible ; c'est la loi d'évolution non unitaire de 1191, toujours posée.

**Bilan de la moitié non relayée [I].** Dans le domaine, la charge garde sa masse inerte et passive (elle tombe comme les baryons) ; sa masse active ne vaut que la moitié directe, l'autre moitié est absorbée dans la polarisation du milieu, dont l'énergie et l'impulsion sont portées par les rotors. L'action–réaction entre charge et baryons est rompue dans le domaine (la charge attire deux fois moins qu'elle n'est attirée) ; l'impulsion manquante passe par les rotors. À écrire dans une action complète (O).

## Q4 — SPARC, règle g = g_b + max(p⋆, g_c/2) [N]
153 galaxies, Υ 0,5/0,7.

| Masse de halo de la charge | à 5 % de la loi | écart max médian (q90) | pente M_b–V (règle / loi) | dispersion log V (règle / loi) | dispersion ajoutée |
|---|---|---|---|---|---|
| (a) Moster 2013 | 72 % | 0 (26,8 %) | 3,68 / 3,87 | 0,032 / 0,024 dex | 0,028 dex |
| **(b) Moster plafonné, M200 ≤ M*/0,0351** | **93 %** | **0 (0)** | **3,87 / 3,87** | **0,024 / 0,024** | **0,000** |
| (c) V200 = V_flat (sensibilité) | 78 % | 0 (24,6 %) | 3,87 / 3,87 | 0,024 / 0,024 | 0,002 |

Avec des halos de spirales sans coude (b), la règle donne la loi dans 93 % des galaxies et n'ajoute aucune dispersion à Tully–Fisher. **C4 : OUI** (avec la masse de halo (b), posée). Les échecs de (a) viennent des naines riches en gaz et des grandes spirales auxquelles la relation de Moster donne des halos de groupe.

## Q5 — Groupes et amas avec le facteur 2 [Ca]
Rapport règle / ΛCDM et règle / loi :

| M200 | 0,05 R500 | 0,1 | 0,2 | 0,5 | R500 |
|---|---|---|---|---|---|
| 1e13 | 0,62 / 1,03 | 0,57 / 1,17 | 0,54 / 1,21 | 0,57 / 1,00 | 0,84 / 1,00 |
| 1e14 | 0,55 / 1,75 | 0,54 / 1,91 | 0,53 / 1,74 | 0,54 / 1,25 | 0,64 / 1,00 |
| 1e15 | 0,53 / 2,73 | 0,54 / 2,41 | 0,54 / 2,00 | 0,55 / 1,49 | 0,55 / 1,07 |

- **Forme** : un excès sur la loi concentré au cœur, plus fort dans les grands amas, qui s'éteint vers R500 : c'est la forme décrite par la carte cible (cœur, troncature dans R500, croissance avec la masse).
- **Amplitude** : la masse totale ne vaut que 0,53–0,64 de ΛCDM dans les amas ; à R500 l'excès sur la loi est nul sauf à 1e15 (0,34 fois la masse de gaz ; 0 à 1,3 selon la fraction de gaz). Si les masses de lentille des amas sont celles de ΛCDM, il manque un facteur ~1,8. **C5 : NON à R500** (excès < 0,2 M_gaz sauf à 1e15) ; la forme est bonne, l'amplitude trop faible d'un facteur ~2.
- Tension : les galaxies veulent la charge à moitié, les amas la veulent entière. Issue possible [O] : le demi-couplage n'opère que dans les domaines des galaxies (domaine ouvert), pas dans les amas ; à relier au critère d'ouverture.

## Verdict E
- Le facteur 2 est déjà dans les rotors (partage égal R73) et Newton est exact dans le vide non polarisé (A = 0) [D].
- Un couplage charge–rotors c = 1, actif seulement dans les domaines ouverts, réduit la charge à sa moitié directe [D pour l'algèbre, P pour le terme].
- La règle du complément = le contraste A choisi pour donner la loi, borné à [0, 1] [D] ; le principe qui fixe A reste à trouver [P].
- SPARC : 93 % à 5 % de la loi et Tully–Fisher intact avec des halos de spirales sans coude [N].
- Amas : bonne forme, amplitude trop faible d'un facteur ~2 si la charge y est aussi divisée par 2.

## Ce que ce dossier ne doit pas affirmer
1. Que le couplage c = 1 est dérivé de X = P_v + Σλ P_c (c'est une lecture).
2. Que la règle du maximum découle d'un minimum d'énergie (A libre irait à 1).
3. Que la relation masse stellaire–halo plafonnée est mesurée (posée, inspirée des spirales sans coude).
4. Que les amas sont reproduits.
5. Que l'action–réaction et l'impulsion sont réglées (O).

## Amendement A — la charge en excès est expulsée hors du domaine (proposition de l'auteur)

### Q6 [D]
Sans couplage (c = 0), avec la charge restante q′ : n = b + q′, g(A) = 2a_A(n) + n/2, croissant en A, de g(0) = n = b + q′ (Newton, Q1) à g(1) = g⋆(b + q′). Comme g⋆ est croissante, g⋆(b + q′) ≥ g⋆(b) toujours ; la loi g⋆(b) est donc dans l'intervalle **ssi b + q′ ≤ g⋆(b), c'est-à-dire q′ ≤ p⋆(b)**. L'expulsion rend le couplage inutile : le cadran A suffit, et la charge restante pèse entièrement (pas de masse active réduite, pas de rupture action–réaction dans l'état final). **C6, première partie : OUI.**

### Q7 [Ca]
(a) **Fraction à expulser** (trop-plein : g_c ≤ p⋆ en tout point observé, halos plafonnés (b), 153 galaxies) : quantiles 10 / 25 / 50 / 75 / 90 % = 0 / 0 / **0,11** / 0,26 / 0,47 ; aucune expulsion requise dans 31 % des galaxies. Expulser exactement la moitié est donc plus que nécessaire pour la plupart ; les chiffres SPARC de Q4 avec g_c/2 (93 % à 5 %) s'appliquent tels quels à l'expulsion de moitié.
(b) **Énergie** (Voie lactée, M200 = 1,7e12 plafonné, moitié de la charge sortie jusqu'à la paroi, potentiel de la loi) : 1,6e53 J (paroi à 1 Mpc), 2,4e53 J (2 Mpc), soit 1,6–1,9 M_exp V_f² ; énergie du vide du domaine 6,6e58 J et 5,3e59 J : rapport **2,5e-6 et 4,6e-7**. Le vide paie sans difficulté.
(c) **Hors domaine** (Newton, charge expulsée en coquille 1–2 Mpc) : V_c = 86, 86, 85, 70 km/s à 1 / 1,5 / 2 / 3 Mpc (loi 173) pour M* = 6e10 ; 38, 38, 38, 31 km/s (loi 111) pour M* = 1e10. La vitesse chute de moitié au passage de la paroi : test par lentilles faibles au-delà de 1 Mpc (hors du domaine des mesures plates citées).
(d) **Amas non polarisés** : pas d'appoint, pas d'expulsion, la masse est celle de ΛCDM ; l'échec d'amplitude de Q5 disparaît. Les galaxies membres d'un amas (domaines polarisés à l'intérieur d'un milieu non polarisé) y versent leur charge expulsée.

### Ce que la variante exige [P, O]
- **Une force sur la charge pendant l'expulsion** : le principe d'équivalence de la charge est violé de façon transitoire (formation), puis la charge restante tombe librement.
- **Une barrière à la paroi** : sinon la charge expulsée retombe dans le domaine (accrétion continue). La paroi doit retenir la charge à l'extérieur : force localisée à la paroi.
- **Satellites** : un satellite est un sous-domaine polarisé dans le domaine polarisé de l'hôte ; sa charge restante (≤ son p⋆) doit survivre au passage de la paroi de l'hôte et à son domaine. À calculer (risque de type 1100).
- **Le critère « polarisé / non polarisé »** (galaxies oui, amas non) est posé par l'auteur ; il faut le relier à une grandeur (accélération, dégénérescence, état du domaine).
- **Lien possible [I]** avec 1189/1191 : une masse doit être compensée à la paroi (47 M_b à 450 kpc selon V 1191) ; la charge expulsée s'y accumule (~28 M_b pour la Voie lactée à 1 Mpc). Signe et grandeur à confronter.

## Amendement A, suite — ce que la v26 dit de la phase (lecture de gkr_v26_2.tex, demande de l'auteur)
La v26 contient déjà le critère « polarisé / non polarisé » : un bilan d'énergie local (§ sélection de phase, annexe sélection).
- **Gain** : chaleur latente σ*² par unité de masse de charge en phase polarisable (σ* = 248 km/s, statut A).
- **Coûts** : énergie de polarisation de la charge (~ q²/8πG) et pénalité d'expansion là où les tranches s'étendent ; coût de gradient du champ d'état (K_u, V∞ ≈ 16,5 km/s) pour les petits domaines.
- **Résultats v26** : fond non polarisable (pénalité ≥ 7,8 × chaleur latente) ; naissance au-dessus de 25 fois la densité moyenne de charge aujourd'hui (hystérésis 1 : ½ : ¼) ; halo hérité polarisable jusqu'à 1,9 R500 pour M500 = 5e12, 0,24 R500 pour 1,2e13, nulle part au-delà de ~2,5e13 ; cœurs d'amas forcés non polarisables où le champ de la charge atteint a0 ; bascule observée entre 5e12 et 1,2e13 (elliptiques X suivent la loi, groupes > 1,7e13 demandent de la masse) ; X-COP non polarisables : M_dyn/M_hydro = 1,05 ± 0,14 contre 0,67 sous la loi ; membres d'amas polarisables au-dessus de V ≈ 30–55 km/s ; satellites dans le domaine de leur hôte : non polarisables (une seule polarisation par milieu, borne de Poincaré), poussière qui tombe avec ses étoiles (1143 : densités à 150 pc des sphéroïdes à 0,17 dex).
- **Conséquences pour l'expulsion** [I] : (1) « galaxies oui, amas non » est exactement la sélection v26 ; (2) les satellites dans l'hôte ne sont pas polarisés : pas d'expulsion, pas de risque de type 1100 ; (3) le fond non polarisé respecte la contrainte cosmologique ; (4) le coût de polarisation croît avec le champ de la charge : le même bilan pourrait fixer la charge qu'un domaine garde (déclencheur naturel de l'expulsion) — à calculer.
- **Réserves** : (a) la sélection v26 a été calculée avec une charge qui porte tout le supplément ; avec q′ ≤ p⋆ le coût de polarisation change, les seuils (5e12–2,5e13, V ≈ 30–55 km/s) sont à recalculer ; (b) une naine polarisée avant sa chute (vitesse > 23–27 km/s selon la v26) aurait expulsé une partie de sa charge intérieure : cela pourrait abaisser les densités à 150 pc que 1143 reproduit avec des halos hérités intacts ; (c) la paroi : la v26 note qu'aucun équilibre statique stable n'est à la loi avec une paroi libre ; la barrière qui retient la charge expulsée est ce même problème ouvert.

## Amendement A, suite 2 — expulsion par vagues (auteur : « la charge en trop est expulsée par vague et tombe dans un domaine non polarisé »)
- **C'est le mécanisme de refroidissement de la v26** (§ convergence) : l'énergie en excès se loge dans des quanta rapides qui franchissent la marche du domaine (σ*²) et s'évadent. Les échanges sont internes à la charge : l'impulsion totale de la charge (restante + vagues) est conservée, son centre de masse tombe librement [D, comme 1192 Q1]. Aucune force de volume sur la charge à l'intérieur du domaine.
- **Seule force non gravitationnelle restante : la marche de la paroi**, potentiel −σ*²λ (force σ*²∇λ dans la couche, point ouvert de la v26). Elle retient la charge dedans ; une vague ne sort que si elle franchit la marche et le puits : v ≳ √(2(σ*² + ΔΦ)) ≈ 630 km/s depuis ~10 kpc dans une Voie lactée (ΔΦ ≈ V_f² ln 100). Une vague plus lente retombe et regagne σ*² en rentrant.
- **Bilan d'énergie [Ca, approché]** (disque exponentiel en sphérique, halos plafonnés, paroi à 1 Mpc, trop-plein g_c ≤ p⋆) : charge à expulser 2,2e11 M☉ (7 % de la charge sous 1 Mpc) pour M* = 6e10 ; 7,8e9 (1 %) pour 1e10 ; ~0 pour 1e9. Énergie de champ libérée (∫(g_c² − g_gardé²)/8πG dV, approximation du coût de polarisation) contre énergie requise (montée à la paroi + marche) : 1,1e16 contre 3,5e16 M☉(km/s)² (rapport 0,31) ; 8,6e13 contre 8,7e14 (0,10). L'énergie libérée par la charge en trop ne suffit pas seule : il faut le réservoir des rotors (1191 : 10²–10⁴ fois l'énergie cinétique de la charge) ou le vide. À refaire avec le vrai coût de polarisation U de la v26.
- **Destin** : la charge sortie est une poussière dans le milieu non polarisé (fond, filaments, groupes, amas) ; elle tombe vers les puits non polarisés : les amas reçoivent la charge expulsée par leurs galaxies — cohérent avec des amas à charge entière.
- **Test à faire** : la marche agit sur toute charge qui franchit une paroi, y compris celle d'un satellite qui entre dans le domaine de son hôte (aspiration σ*²∇λ, v26) : séparation charge/étoiles au passage de la paroi, à chiffrer.

## Amendement A, suite 3 — paroi progressive, sans falaise (auteur)
λ passe de 1 à 0 sur une épaisseur L. La marche totale reste σ*² (énergie par unité de masse de charge), mais la force devient σ*²/L.
- **Satellites [Ca]** (données dsph_847.csv ; gravité interne à r_h estimée par 3σ²/(4r_h/3)) : un satellite garde sa charge et accélère d'un bloc si σ*²/L < g_int. L minimal : Draco 58, Ursa Minor 87, Carina 156, Sextans 213, Leo I 73, Leo II 71, Sculptor 72, Fornax 130 kpc. **Avec L ≳ 200–300 kpc, aucun sphéroïde classique n'est séparé de sa charge à son rayon de demi-lumière** ; la paroi progressive transforme le coup de pied en accélération d'ensemble. Reste une violation d'équivalence au niveau des corps dans la couche : un satellite dominé par la charge reçoit f_c σ*²/L de plus qu'un corps sans charge (amas globulaire, courant stellaire) au même endroit — 61 à 205 (km/s)²/kpc pour L = 1000–300 kpc, à comparer à la gravité de l'hôte (60–100 à 300–500 kpc). Test : traceurs du halo externe (Leo I, Leo T, courants lointains).
- **Charge de l'hôte dans la couche [Ca]** : force/gravité = (σ*²/V²)(r/L) : 2,05 (L = r) et 0,68 (L = 3r) pour V = 173 km/s ; 5,0 et 1,7 pour V = 111 ; 24,6 et 8,2 pour V = 50. Pour rester sous la gravité, il faut L ≳ (σ*²/V²) r : ~2r pour la Voie lactée, ~25r pour une galaxie à 50 km/s. La charge de l'hôte est aspirée vers l'intérieur (point ouvert v26) ; elle peut repasser au-dessus de p⋆ et être réexpulsée par vagues : un régime de circulation (aspiration par la couche, évaporation par vagues) à étudier.
- **Expulsion** : l'énergie totale à fournir est inchangée (la marche σ*² est seulement étalée).
