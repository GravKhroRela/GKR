# 1276 — PROTOCOLE : cohérence de deux condensats et critère de séparation des modes

Écrit le 20 décembre 2026, avant tout calcul. V lit ce fichier et V/CONTEXTE.md ; jamais E/.

## Question

La v28 ne sait pas dire ce qui sépare deux condensats dans un même domaine. La charge entre la Voie lactée et M31 est condensée, celle du groupe de la Grande Ourse aussi ; un seul condensat par domaine connexe éteindrait une galaxie sur deux, alors que toutes suivent la loi ; un critère purement local rendrait son soutien au Grand Nuage, qui doit rester non soutenu (réflexe de la Voie lactée). L'hélium 3 et les gaz de Bose donnent le langage : deux condensats sont un seul mode si leur phase relative est verrouillée (effet Josephson), deux modes si elle dérive (différence de potentiel chimique Δμ non compensée par le couplage E_J, ou vitesse relative au-delà d'une vitesse critique). Ce dossier chiffre ces quantités dans la GKR et teste des critères candidats sur les trois cas.

## Questions

1. **Ordres de grandeur [Ca]** : pour mc² = 3 eV (et 2,5 eV), κ = 0,1 kpc², contact g_c = 4πGκm² : longueur de cicatrisation ξ_h, vitesse du son c_s = √(4πGκρ) et vitesse critique de Landau du condensat soutenu, aux densités typiques (cœur galactique, 100 kpc, pont intergalactique entre Voie lactée et M31) ; temps de déphasage ħ/Δμ pour un écart de potentiel chimique Δμ ~ m ΔΦ (ΔΦ entre les deux galaxies) ; énergie de couplage Josephson E_J à travers un pont de densité ρ_pont, section A et longueur L (forme à justifier : par exemple E_J ~ (ħ²/m)(n_pont A/L)).
2. **Les trois cas [Ca, N]** : (a) Voie lactée–M31 (V_f ≈ 230 et 250 km/s, séparation 780 kpc, vitesse relative ≈ 110 km/s en approche, pont condensé ρλ_T³/m ≈ 5–36) ; (b) Grande Ourse (membres de V_f 50–250 km/s, dispersion ≈ 150 km/s, groupe de ~1 Mpc, ρλ_T³/m ≈ 6–13) ; (c) Grand Nuage dans la Voie lactée (distance 50 kpc, vitesse relative ≈ 320 km/s, V_f du Grand Nuage ≈ 90 km/s, masse ≈ 1,4×10¹¹ M☉ avec son halo). Pour chacun : Δμ/ħ, E_J, rapport v_rel/v_critique, et verdict « un mode » ou « deux modes » selon chaque critère.
3. **Critères candidats [I, Ca]** : (i) verrouillage Josephson (E_J > |Δμ| : un mode) ; (ii) vitesse relative (v_rel > v_c : deux modes) ; (iii) mode dominant local au sens de Penrose–Onsager (le mode de plus grande occupation locale) ; (iv) toute autre forme suggérée par l'hélium 3. Pour chaque critère, dire s'il donne le résultat requis : Voie lactée et M31 chacune soutenue par son propre condensat, membres de la Grande Ourse soutenus chacun, Grand Nuage non soutenu dans la Voie lactée.
4. **Asymétrie hôte/satellite [I, Ca]** : un critère de séparation donne deux modes dans les cas (a), (b) et (c). Qu'est-ce qui distingue alors le Grand Nuage (non soutenu) de M31 (soutenue) ? Examiner : quel mode domine localement à l'endroit du Grand Nuage (densité de la charge de la Voie lactée à 50 kpc contre celle du Grand Nuage dans son propre rayon), l'histoire (entrée dans un condensat existant contre naissance séparée), et la règle « le vide critique d'un lieu soutient le mode dominant de ce lieu ». Donner les rayons où chaque mode domine.
5. **Proposition de règle [I]** : formuler la règle de séparation la plus simple qui passe les trois cas, avec ses nombres (aucun paramètre libre si possible), et ses prédictions testables (par exemple : galaxies en interaction, satellites massifs de M31, paires de galaxies).

## Critères

- Un critère « passe » s'il donne les trois verdicts requis sans paramètre ajusté.
- Si aucun critère simple ne passe, le dire et identifier ce qui manque.

## Livrables

E : E/. V : V/V_1276.md, scripts V/v1276_*.py, sorties. Statuts [D], [C], [Ca], [N], [P], [I], [O].
