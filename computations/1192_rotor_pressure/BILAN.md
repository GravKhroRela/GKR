# 1192 — BILAN : une pression interne de la charge, fournie par les rotors

17 décembre 2026. E : E/ANALYTIQUE.md, E/e1192.py. V : V/V_1192.md (code indépendant, n'a pas lu E). Question de l'auteur : « es-tu capable de trouver une force pour que la charge ne chute pas ? d'où vient-elle ? »

## Réponse
La force est la **pression de la charge**, entretenue par les rotors comme une température locale. Elle respecte le principe d'équivalence au sens des corps, donne le plateau de Tully–Fisher sans réglage, mais **n'est pas viable telle que posée** : transition hors loi et satellites chauffés (V, bloquant).

| Critère | E | V | Retenu |
|---|---|---|---|
| C1 principe d'équivalence | OUI [D] | OUI [D] | **OUI** : −∇·Π (Π symétrique, nul hors de la charge) a une résultante nulle sur tout morceau isolé ; M Ẍ = ∫ρ g_ext dV. Thermostat : ∫ m v C_th = 0 localement, dépendance en v − u seulement. Un frottement relatif au vide est exclu (satellite à 200 km/s, τ = 1 Gyr : 37 % de g_hôte). Seul le centre de masse est en chute libre, pas chaque élément : choix de l'auteur. |
| C2 pas d'équation d'état universelle | OUI [D] | OUI [D] | **OUI** : P′(ρ) = V_f²/2 sur toute la plage du plateau ; V = 50 et 300 km/s se recouvrent sur [1,9e4 ; 2,8e5] M☉/kpc³. |
| C3 plateau sans réglage et transition < 5 % | PARTIEL | PARTIEL (proche de NON) | **PARTIEL** : Θ → (V_f²/2)(1 + 0,102 r_b²/r²), plateau exact ; mais la loi n'est exacte qu'à l'ordre zéro (coefficient d'ordre √(g_b/a0) nul au lieu de 5/8) et un mode libre r^(−1/2) cos((√7/2) ln r) subsiste. Meilleurs écarts : masse ponctuelle 12,5 % (E) / 14,9 % (V) ; Plummer 7,8 % (E) / 7–9 % avec contact (V) ; naine 1e9 M☉ : 22–62 % (V). Normalisation libre, fenêtre d'un facteur ~10. |
| C4 satellites | OUI provisoire (E) | **NON, bloquant** (V) | **NON** : E n'avait traité qu'un sphéroïde massif et compact (1e7 M☉, 0,3 kpc), où le satellite domine son Θ. Sur les sphéroïdes réels (dsph_847.csv), Θ ≈ a0 b_tot^{3/2}/|∇b_s| : l'hôte chauffe la charge (σ² × 1,8 pour Leo II à × 142 pour Sextans). Sextans et Ursa Minor sont non liés dès leur distance actuelle ; au péricentre, la plupart des classiques s'évaporent en 1–5 τ_th ; les ultra-faibles sont non liés à 30–50 kpc. |

## Corrections apportées par V à E
1. **Satellites** : le cas favorable de E n'était pas représentatif ; le verdict passe de OUI provisoire à NON.
2. **Centres à cœur** : E disait le problème des bulbes réglé. C'est vrai pour les bulbes compacts (charge chaude et expulsée, V_c 1–3 % sous la loi), mais au centre d'une distribution à cœur Θ ∝ r^{3/2} → 0 : aucun équilibre régulier, la charge centrale s'effondre (puits froid), contraire des cœurs observés.
3. **Dégénérescence** : dans les fenêtres de masse, nλ³ ~ 1e11–1e16 (V) ; Θ n'y est pas une température thermodynamique ; rester maxwellien exigerait m ≲ 1e-7 eV (V). E concluait déjà que la pression n'est pas tenable dans la fenêtre 6e-3–1,2e-2 eV (recondensation en ~1e-4 Gyr, réservoir vidé en 0,01–0,9 Gyr).

## Ce qu'il faudrait ajouter pour sauver la voie
Un bain non hamiltonien à Θ(x) sans échange d'impulsion (un terme conservatif contenant Θ(x) créerait une force de volume, contraire à C1) ; une coupure du thermostat dans les satellites ; une pression de cœur au centre des distributions à cœur ; une condition de normalisation ; une charge non dégénérée ou sans collisions propres. Trop de pièces : la voie est **abandonnée au profit de la règle du complément (1193)**, proposée le 17 décembre.

## Ce que le dossier ne doit pas affirmer
1. Que la pression des rotors réalise la loi (seulement le plateau asymptotique).
2. Que le résultat est sans réglage sur 1–500 kpc (normalisation libre, fenêtre ×10).
3. Que Θ = p²/(2|∇p|) découle de l'action (posé).
4. Que le pilier « chaque élément en chute libre » est respecté (seulement le centre de masse).
5. Que la charge d'un satellite tombe exactement comme ses étoiles (Archimède et couplage de flots ~1e-3, chauffage).
6. Que la température vue par un satellite est la sienne seule.
7. Que Θ est une température thermodynamique.
8. Que le problème des bulbes est résolu sans dire qu'il se déplace vers les centres à cœur.
9. Que la transition est compatible avec SPARC.
10. Un temps d'arrachement chiffré sans τ_th.
