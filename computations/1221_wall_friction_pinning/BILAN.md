# 1221 — BILAN : l'ancrage ou le frottement des parois, comme dans un aimant

18 décembre 2026. Dossier à temps limité : V seul (V/V_1221.md, scripts et sorties dans V/), relu par E. Analytique d'abord, avec contrôle numérique par EDP 1D.

## Verdict : NON (C1 OUI, C2 NON, C3 NON)

Aucun frottement ni ancrage ne fige la paroi au-delà de r_ex tout en laissant le domaine grandir jusqu'à cette taille.

## Résultats

**Q1, frottement [D, N, C].**
- Avec un amortissement de Rayleigh (K_u/c²)Γ_u u̇ sur le champ d'état, l'identité exacte d'une paroi stationnaire donne v₀ = F/(η_u∫u′²), avec η_u = τ_uΠ₀. En relativiste, v = v₀/√(1+v₀²/c²) < c : la causalité est préservée. L'EDP 1D confirme à 0,1 %.
- Pour un recul inférieur à 0,1 r_ex en 10 Gyr, il faut τ_u ≥ 370–742 Gyr, soit 27 à 54 âges de l'Univers. L'analogue du α de Gilbert vaudrait ~1e5, alors que α ≪ 1 dans les aimants.
- Le chiffre de l'article (« 3 à 10 Gyr »), lu comme τ_u, laisse la paroi reculer de 670 à 4 450 kpc. Il n'est cohérent que comme temps local loin dans le domaine. À redéfinir dans la v27.
- **La même mobilité vaut pour l'avancée et pour le recul.** Avec τ_u ≥ 370 Gyr, le domaine de la Voie lactée n'atteint que 150–200 kpc à z = 0, au lieu de ~310 kpc. Il n'étiquette que 64–78 % de la charge, d'où r_ex′ = 116–141 kpc. Pour r_ex′ ≥ 0,9 r_ex, il faudrait τ_u ≲ 150–200 Gyr : fenêtre vide, avec un écart d'un facteur 2 à 5.
- La naissance dans les cœurs denses n'est pas affectée.

**Q2, ancrage [D, N, C].**
- Le coût de champ ne crée aucun accrochage, car q ne lit que la charge étiquetée, qui est lisse. Seule la chaleur latente σ*²δρ accroche, en lecture L1, et rien en lecture L2.
- Accrochage collectif (Larkin) par les sous-halos : P_c ≈ 0,01–0,7 Π₀, soit 1–16 % de F.
- Borne cohérente absolue : poussée plus ancrage ≤ 0,48–0,89 F.
- Inhomogénéités requises : 8 à 180 fois l'inventaire ΛCDM le plus généreux. De plus, les ancres sont mobiles : les sous-halos traversent la paroi en 0,24–6 Gyr.

**Q3, sources physiques.** Aucune n'atteint le niveau requis :
- collisions de la fraction normale : trop faibles d'un facteur 4 à 3e3 ;
- émission d'ondes : nulle à l'ordre v ;
- horloge figée : ≤ 0,5 Π₀ ;
- inertie des liens : impose v* ≤ 6–8 km/s, ce qui borne les domaines à 70–100 kpc ;
- défauts du réseau des rotors : contraste requis ≥ 460 ;
- oscillateurs de la charge : adiabatiques.

**Q4, contrôles.**
- Groupes et amas : NON. Les états métastables entre 1,2e13 et 1e14 M☉ restent polarisés au-delà d'un temps de Hubble, ce qui casse la sélection.
- Frottement dans le référentiel de l'horloge : exclu, car une galaxie à 600 km/s serait freinée en 3–9 Myr.
- Frottement dans le référentiel de la charge : non défini au-delà de r_ex ; il se réduit à la friction collisionnelle.
- Fond cosmique : inchangé. Pas de bosse, mais une loi tronquée à 0,64–0,78 r_ex.

## Ce que l'analogie de l'aimant enseigne
Dans un aimant, la poussée sur la paroi vient de l'extérieur (le champ appliqué) et les défauts sont fixes. Dans la GKR, la poussée vient du domaine lui-même et change de signe au bord, et les « défauts » sont des sous-halos en orbite. Le frottement ne trie pas l'avancée du recul : il ne peut que ralentir les deux. Or, près de r_ex, le domaine ne peut pas avancer (1220). Le frottement ne fait donc que figer un domaine trop petit.

## Erreurs du protocole relevées par V
1. η_w = η_u∫u′², et non η_u divisé par l'épaisseur.
2. Le chiffre de l'article n'est pas reproductible sans sa définition.
3. Pour un frottement fort, le test pertinent est l'état à z = 0, et non une tenue de 10 Gyr.
4. Le référentiel du terme u̇ n'était pas précisé, alors que ce choix est décisif.
5. Il n'existe pas de « fluctuations du coût de champ ».

## Conséquences
- La famille « frottement et ancrage » est fermée. Avec 1215–1220, toutes les voies internes et dissipatives sont fermées.
- À porter dans la v27 (question ouverte « paroi ») :
  - remplacer « 3 à 10 Gyr » par le chiffre défini : τ_u ≥ 370–742 Gyr pour tenir la paroi, incompatible avec la croissance (τ_u ≲ 150–200 Gyr) ;
  - phrase : un frottement est symétrique et ne trie pas l'avancée du recul.
- Ce qui reste : un mécanisme qui distingue l'avancée du recul (un cliquet). Exemple : une polarisation irréversible à l'échelle de temps cosmique, donc une hystérésis plus forte que celle de l'article. Mais 1220 montre que l'obstacle est aussi l'avancée elle-même, qui n'atteint pas r_ex. Un cliquet ne suffit donc pas sans une raison pour que le domaine atteigne r_ex.

Limites : symétrie sphérique ; front 1D sur un NFW extrapolé ; relaxation de la charge non couplée [O] ; bruit de fluctuation–dissipation non évalué [O].
