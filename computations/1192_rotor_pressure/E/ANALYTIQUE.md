# 1192 — E : une pression interne de la charge, fournie par les rotors

17 décembre 2026. Analyse d'abord, puis contrôles numériques (e1192.py, noyau de calcul partagé). Unités : a0 = 1,132e-10 m/s² = 3493 (km/s)²/kpc ; G = 4,301e-6 kpc (km/s)²/M☉.

## Réponse courte à la question de l'auteur
La force qui empêche la charge de tomber vers le centre, sans toucher au principe d'équivalence, est **le gradient de sa propre pression**, −∇P/ρ, exactement comme pour le gaz d'une étoile. Elle vient de l'**agitation de la charge** (dispersion de vitesses σ²), que les rotors entretiennent en leur cédant de l'énergie, jamais de l'impulsion. Image : une étoile ne s'effondre pas parce que son gaz est chaud, et pourtant elle tombe librement autour de la Galaxie ; sa pression ne pousse pas l'étoile, elle se pousse elle-même.

## Q1 — Principe d'équivalence [D]
**Énoncé.** Soit une force par unité de volume f = −∇·Π, Π tenseur symétrique qui s'annule hors de la charge (Π = P·1 pour une pression ; P peut dépendre de champs extérieurs, de la position, des rotors). Pour tout morceau de charge isolé, de domaine D(t) au bord duquel ρ → 0 :

∫_D f dV = −∮_∂D Π·n dS = 0  ⇒  d(M v_cm)/dt = ∫_D ρ g_ext dV.

Le centre de masse suit donc exactement la même loi que celui d'un corps composé de baryons de même distribution de masse : chute libre au sens des corps (principe faible), dans tout champ extérieur, uniforme ou non (les effets de marée sont les mêmes que pour un corps baryonique). Les forces internes sont nulles en résultante par troisième loi de Newton ; en relativité, c'est ∇_μ T^μν = 0 pour la charge seule (fluide parfait, ou tenseur de dispersion de Jeans), dont la limite newtonienne est ci-dessus.

**Condition sur le thermostat.** L'équation d'impulsion ne doit recevoir **aucun terme source** : le thermostat agit sur l'équation d'énergie (ou sur la forme de la distribution des vitesses) et conserve l'impulsion localement. Forme admissible : un opérateur de relaxation de type BGK vers une maxwellienne de **vitesse moyenne locale u de la charge** et de température Θ(x). Contre-exemple non admissible : un frottement −γ(v − u_vide) vers le référentiel du vide ou de l'horloge ; il donne ∫ f dV = −γ M (v_cm − u_vide) ≠ 0 et viole le pilier, comme le soutien de la v26 (1100).

**Différence avec la v26.** Le soutien U1′(4πG|P_c|) était une force de volume extérieure à la charge : sa résultante sur un morceau isolé n'était pas nulle, d'où la séparation charge/étoiles d'un satellite en 40–150 Myr (1100). La pression, elle, a une résultante nulle sur tout morceau isolé.

**Ce qu'il faut demander à l'auteur.** Un élément de fluide sous pression n'est pas en chute libre (il est soutenu par ses voisins, comme le gaz d'une étoile). Si le pilier signifie « tout corps tombe comme les baryons », la pression est admissible. S'il signifie « chaque élément de charge suit une géodésique », aucune force, même interne, ne peut empêcher la charge de tomber, et la question n'a pas de solution.

**Archimède.** Un morceau de charge plongé dans la charge d'un autre système reçoit la poussée Archimède −∮P_ext dS = ∫ρ_ext g dV : c'est la seule force « extérieure » nouvelle, et elle est fixée par le principe lui-même (Q4).

## Q2 — Pas d'équation d'état universelle [D]
Dans la zone plate, la loi donne g = V_f²/r et une charge qui porte presque tout le champ : ρ_c = (1/4πG r²) d(r² p)/dr → V_f²/(4πG r²). L'équilibre dP/dr = −ρ g avec P = P(ρ) donne P′(ρ)·(−2ρ/r) = −ρ V_f²/r, soit **P′(ρ) = V_f²/2 pour toutes les densités parcourues par le plateau** (un facteur 100 en ρ pour un facteur 10 en r). Deux galaxies de V_f différentes dont les plateaux partagent une densité ρ* exigeraient P′(ρ*) = V_f1²/2 = V_f2²/2 : contradiction. Or les densités de plateau se recouvrent (ρ ∝ V_f²/r², avec r de quelques kpc à des centaines). Aucune P(ρ) à constantes universelles ne convient : **la température doit venir d'un champ qui connaît M_b**, ici les rotors.

## Q3 — Une température fixée par les rotors [P pour la forme, D et N pour les conséquences]
**Forme posée [P].** Θ(x) = p²/(2|∇p|), où p est le supplément de la loi calculé avec les baryons (U1 : 𝒱′(p) = g_b/a0, en unités a0). C'est la combinaison locale la plus simple de p et de son gradient qui a la dimension d'une vitesse au carré ; elle ne dépend d'aucune origine (au contraire de p·r/2).

**Zone plate [D].** En régime profond p = √(GM_b a0)/r = V_f²/r, |∇p| = V_f²/r², donc **Θ = V_f²/2 exactement**, d'où σ⁴ = GM_b a0/4 sans réglage. Une charge isotherme à σ² = V_f²/2 en gravité ordinaire tend vers la sphère isotherme singulière ρ = σ²/(2πG r²), dont le champ est g = 2σ²/r = V_f²/r : **le champ de la loi**. Toutes les solutions régulières de la famille (paramètre libre : la densité centrale) convergent vers elle, avec des oscillations amorties en ln r (perturbation ∝ r^(−1/2)). Contrôle : Θ/(V_f²/2) = 1,0001 à 300 kpc (masse ponctuelle) et 1,0002 (Plummer).

**Transition [N].** Équilibre d(ρΘ)/dr = −ρ(g_b + GM_c(<r)/r²), M_b = 6e10 M☉, meilleure normalisation sur une grille (densité centrale × rayon de départ), écart max de V_c à V_loi sur 1–500 kpc :

| Baryons | meilleur écart max | V/V_loi à 5 / 10 / 20 / 50 / 100 / 300 / 500 kpc |
|---|---|---|
| masse ponctuelle | 12,5 % | 0,88 / 0,88 / 1,12 / 1,04 / 0,94 / 0,91 / 0,94 |
| Plummer a = 3 kpc | 7,8 % | 0,94 / 0,99 / 0,99 / 0,94 / 0,93 / 0,97 / 0,99 |

Même en choisissant la normalisation au mieux (un paramètre par galaxie que les rotors ne fixent pas), l'écart dépasse 5 % et décroît lentement (en r^(−1/2)). Cause : l'équilibre hydrostatique à Θ(r) donné et l'équation de champ de la loi sont deux conditions pour une seule fonction ρ ; elles ne coïncident qu'asymptotiquement. C'est le même constat que 1116 (4–30 %) et 1118 (bosse absente des données) : la forme Θ = p²/(2|∇p|) le réduit sans le supprimer.

**Bulbes [Ca].** En champ fort, p → a0 (1 − 4a0²/g_b²), donc |∇p| devient très petit et **Θ croît vers le centre** : Θ ≈ g_b³/(16 a0² |∇g_b|). Bulbe de Hernquist 1e10 M☉, a = 0,5 kpc : σ_Θ = 340 / 303 / 247 / 164 km/s à 0,05 / 0,1 / 0,2 / 0,5 kpc, soit Θ/V_c² = 16 / 7,7 / 3,5 / 1,25. La charge est plus chaude que la profondeur du puits du bulbe : la **contraction exponentielle** qui faisait échouer l'isotherme dans les bulbes compacts (1118, 98 % de ΣΔBIC) **ne se produit pas**. En contrepartie, la charge n'y porte pas le supplément p ≈ a0 ; l'écart reste petit devant g_b (p/g_b < 1/12 sous 0,5 kpc). À confronter à SPARC galaxie par galaxie (non fait ici).

## Q4 — Satellites [Ca]
Sphéroïde nain M_* = 1e7 M☉, r_1/2 = 0,3 kpc, à 80 kpc d'une Voie lactée de 6e10 M☉ (V_f = 173 km/s, g_hôte = 40 (km/s)²/kpc) :
- Le champ du satellite domine sous r_eq = √(GM_sat/g_hôte) = 1,0 kpc (g_sat(r_1/2) = 239). Là, p et ∇p sont ceux du satellite : **Θ = V_f,sat²/2 = 194 (km/s)², σ = 14 km/s**, et non la température de l'hôte (15 000, σ = 123 km/s). La température est locale ; la charge du satellite n'est pas chauffée à celle de l'hôte dans son cœur.
- Pressions : P_sat = 1,5e10 / 5,6e9 / 1,4e9 à 0,3 / 0,5 / 1 kpc ; P_hôte = 1,3e9 ; pression dynamique ρ_hôte v² = 3,5e9 (M☉ (km/s)²/kpc³). Le cœur (≲ 0,5 kpc) tient ; la couche 0,5–1 kpc est arrachable, mais elle est au bord du domaine du satellite.
- Poussée d'Archimède : (ρ_hôte/ρ_sat) g_hôte / g_int = 0,0000 / 0,0002 / 0,0013 à 0,3 / 0,5 / 1 kpc : négligeable.
- **Condition de collisionnalité.** Un thermostat BGK conserve l'impulsion totale mais échange de l'impulsion entre deux flots de charge qui s'interpénètrent (satellite à 200 km/s dans la charge de l'hôte) : c'est une traînée. Dans le cœur, son taux vaut ~ (ρ_hôte/ρ_sat)/τ_th ≈ 0,001–0,003/τ_th : sans effet sur 10 Gyr si le temps de relaxation du thermostat τ_th ≳ 0,1 Gyr.
- **Amas du Boulet.** Les mêmes flots croisés existent dans les fusions d'amas ; les lentilles y suivent les galaxies, pas le gaz (exigence déjà posée en 859). Il faut τ_th ≫ temps de traversée (~0,1–0,2 Gyr). Les galaxies demandent τ_th ≲ quelques Gyr pour s'équilibrer. Fenêtre ouverte en principe, à condition que la charge soit **sans collisions propres** entre deux actions du thermostat.

Verdict C4 provisoire : OUI (Ca), sous la condition τ_th ≳ 0,1–0,2 Gyr.

## Q5 — Construction [I, O]
- **Terme d'action.** Un thermostat est dissipatif : il ne sort pas d'une action seule. Il faut un échange d'énergie entre les degrés internes des rotors (le réservoir de 1191, 10²–10⁴ fois l'énergie cinétique de la charge à 300–500 kpc) et la dispersion de vitesses de la charge, à impulsion conservée, de cible Θ = p²/(2|∇p|). Forme minimale : un terme de relaxation de la distribution de la charge vers une maxwellienne (u local, Θ), alimenté par les rotors ; au niveau fluide, un terme source dans l'équation d'énergie seulement.
- **Dégénérescence : obstacle dans la fenêtre de masse.** Avec ρ_hôte = 8,7e4 M☉/kpc³ et σ = 123 km/s, nλ³ = 4e12–7e13 pour m = 1,2e-2–6e-3 eV ; dans le cœur du satellite, 3e18–4e19. Dans ce régime, les collisions recondensent toute agitation en moins de 1e-4 Gyr (1111, 1117) et la chaleur s'évade dans une fraction normale minuscule. Pour maintenir Θ, les rotors devraient réinjecter toute l'énergie cinétique de la charge toutes les ~1e-4 Gyr : avec le réservoir de 1191, il serait vidé en 118–9399 × 1e-4 Gyr ≈ **0,01–0,9 Gyr**, et le flux de chaleur sortant pousserait la charge (a_P/g ∝ m⁵, 1117). Dans la fenêtre 6e-3–1,2e-2 eV, la pression des rotors n'est **pas tenable**.
- **Hors de la fenêtre.** Une charge non dégénérée (m ≳ 30 eV, 1117) ou une charge à occupation élevée mais sans collisions, dont la dispersion serait celle d'une superposition d'ondes à phases aléatoires (pression de Jeans, pas thermique), échapperait à la recondensation. Dans les deux cas, on renonce aux raisons qui ont fixé la fenêtre (1111) ; c'est un changement de construction, à décider par l'auteur.

## Critères
- **C1 : OUI [D]** — résultante nulle sur tout morceau isolé ; thermostat à impulsion conservée ; question posée à l'auteur sur la lecture du pilier.
- **C2 : OUI [D]** — aucune P(ρ) universelle.
- **C3 : PARTIEL [D + N]** — plateau exact sans réglage (σ⁴ = GM_b a0/4) ; transition 7,8 % (Plummer) à 12,5 % (masse ponctuelle) au mieux, > 5 %.
- **C4 : OUI provisoire [Ca]** — température locale, cœur des naines retenu, Archimède négligeable ; condition τ_th ≳ 0,1–0,2 Gyr (Boulet).

## Verdict E
La force existe et respecte le principe d'équivalence des corps : c'est une pression, entretenue par les rotors comme une température locale Θ = p²/(2|∇p|). Elle donne Tully–Fisher sans réglage et empêche la contraction dans les bulbes. Mais (i) la transition reste à 8–12 % de la loi, (ii) dans la fenêtre de masse actuelle, la charge dégénérée et collisionnelle détruit l'agitation en ~1e-4 Gyr : la pression n'y est pas tenable. La voie exige une charge sans collisions propres (ou non dégénérée) et un terme d'échange rotors → dispersion, à impulsion conservée.

## Ce que ce dossier ne doit pas affirmer
- Que Θ = p²/(2|∇p|) est dérivé : c'est une forme posée [P].
- Que la transition est conforme aux données : elle ne l'est pas sous le seuil de 5 %.
- Que la fenêtre de masse 6e-3–1,2e-2 eV est compatible avec cette pression.
- Que le Boulet est vérifié : seule la condition sur τ_th est énoncée.
