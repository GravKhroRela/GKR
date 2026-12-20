# 1276 — BILAN : cohérence de deux condensats et critère de séparation des modes

20 décembre 2026. E : E/e1276.py. V : V/v1276_ordres.py, v1276_grande_ourse.py ; E/ jamais lu par V. Accord E–V sur tous les ordres de grandeur ; V corrige une lecture de E (point 3).

## Verdict

**La moitié du problème est résolue, l'autre non, et une tension nouvelle apparaît.** Aucune phase ne peut se verrouiller entre condensats de galaxies distinctes : les vitesses relatives dépassent de 200 à 450 fois la vitesse du son du condensat, et le temps d'égalisation dépasse l'âge de l'Univers [Ca]. La Voie lactée, M31 et chaque membre de la Grande Ourse ont donc chacun leur propre mode, ce que demandent les observations. Mais le Grand Nuage aussi : **aucun critère local et instantané ne le distingue de M31**, car chaque galaxie domine la densité en son propre centre [Ca, N]. La seule règle sans paramètre qui passe les trois cas est historique (« l'occupant premier », V) [I]. Enfin, une charge non soutenue du Grand Nuage serait collisionnelle dans la Voie lactée et serait épluchée par la pression dynamique jusqu'à ~5,5 kpc, ne laissant ~10¹⁰ M☉ au lieu des 1,4×10¹¹ M☉ qu'exige le réflexe [Ca, V] : à trancher avant toute règle.

## Résultats

1. **Ordres de grandeur (3 eV) [Ca, E et V]** : c_s = √(4πGκρ_s) = √κ V_f/r en régime profond, indépendant de m : 73, 7,3, 1,45, 0,73 et 0,19–0,28 km/s à 1, 10, 50, 100 kpc et au pont Voie lactée–M31 (390 kpc). Vitesse critique de Landau v_c = c_s (le gap ħω₀ ne compte pas). Longueur de cicatrisation ξ_h = ħ/(√2 m c_s) : 0,2 mm au cœur, 2 mm à 10 kpc, 2 cm à 100 kpc, 5–7 cm au pont. 2,5 eV change ces valeurs de moins d'un facteur 2.
2. **Trois cas [Ca]** (VL–M31 ; paire de la Grande Ourse ; Grand Nuage) : Δμ/ħ ~ 3×10⁸–6×10⁹, 6×10⁸–4×10¹⁰, 1,6–5×10⁹ s⁻¹ (déphasage en quelques ns) ; v_rel/v_c ≈ 400, 450–540, 220.
3. **Couplage Josephson [Ca, V corrige E]** : E_J = (ħ²/m) n_pont A/L (pont condensé : lien hydrodynamique, non barrière tunnel), 0,3–20 J. Le rapport E_J/Δμ ~ 10²⁶ calculé par E compare une énergie totale à une énergie par particule et n'a pas de sens ; par particule, (E_J/N)/Δμ ~ 10⁻⁵³, et le temps d'égalisation vaut 36–320 (VL–M31), 600–10⁴ (Grande Ourse), 400–1 700 (Grand Nuage) fois l'âge de l'Univers : deux modes partout.
4. **Critères candidats [Ca, N]** :
   - (i) verrouillage Josephson bien posé, (ii) vitesse relative : deux modes partout ; ils séparent les galaxies mais ne distinguent pas le Grand Nuage de M31.
   - (iii) Penrose–Onsager global (un mode par domaine) : échoue pour VL–M31 et la Grande Ourse. Local (mode dominant du lieu) : échoue pour le Grand Nuage, qui domine sa densité jusqu'à 14 kpc (E) à 14–23 kpc (V), autant que son rayon de Jacobi (21 kpc).
   - (iv-a) « dans le r_f d'un voisin plus massif → satellite » : passe VL–M31 et le Grand Nuage, mais rend non soutenus 23 à 87 % des membres de la Grande Ourse (V). (iv-b) seuil de criticité et (iv-c) liaison gravitationnelle : ne départagent pas.
5. **Règle de l'occupant premier [I, V]** : le vide d'un lieu soutient le mode qui y dominait quand le lieu est devenu critique, dans le référentiel de ce mode ; un mode qui y entre ensuite (v ≫ c_s) n'est pas soutenu. Elle passe les trois cas, sans paramètre, mais par l'histoire et non par un nombre dérivé. Elle exige deux ingrédients absents de la v28 : un vide attaché au lieu (non transporté par la charge) et un temps de relaxation du vide ≳ 1–2 Gyr [O] — en tension avec le temps de réponse de 10⁻¹⁴ s des couches (dossier 1274), sauf si la mémoire est portée par autre chose que les couches.
6. **Prédictions de la règle [P]** : M33, si elle est entrée dans le lieu de M31, ne devrait pas suivre la loi (elle est réputée la suivre : test tranchant, défavorable à la règle) ; satellites accrétés sous la loi ; paires nées séparément sur la loi ; naines de marée, dont le soutien observé serait un contre-test.

## Points à signaler

- **Collisions du Grand Nuage (tension nouvelle) [Ca, V]** : avec σ/m ~ 10¹⁷ cm² g⁻¹ dans le domaine, la charge non soutenue du Grand Nuage, traversant le condensat de la Voie lactée à 320 km/s, a un libre parcours ~10³ km ; la pression dynamique l'éplucherait jusqu'à ~5,5 kpc (~10¹⁰ M☉). Le réflexe de 32 ± 4 km/s demande 1,4×10¹¹ M☉ attachées. À trancher : le contact agit-il entre deux modes distincts, ou seulement à l'intérieur du mode soutenu ?
- **Penrose–Onsager** : la v28 parle de « la » plus grande valeur propre ; un domaine contient en fait plusieurs modes macroscopiques. Formulation à corriger.
- Libre parcours à 10 kpc : 42 km (V) contre 77 km dans la v28 ; à vérifier.
- La même absence de verrouillage vaut pour l'assemblage hiérarchique des galaxies (fusions).

## Conséquences pour la théorie

1. Le critère de séparation des modes n'est pas un critère de cohérence de phase : la cohérence sépare toujours. La question devient : à quel mode le vide d'un lieu accorde-t-il son soutien ? Les réponses locales et instantanées échouent toutes sur le Grand Nuage.
2. Le cas du Grand Nuage doit être repris en entier : son soutien (règle) et sa survie (collisions) sont deux problèmes distincts, et le second peut rendre le premier sans objet.
3. La question ouverte « Séparation des modes » de la v28 se reformule ainsi : critère d'attribution du soutien, et interaction entre modes distincts dans un domaine.
