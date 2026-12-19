# 1222 — BILAN : Ginzburg–Landau de la GKR. La paire de rotors comme paire de Cooper

19 décembre 2026. Dossier à temps limité : V seul (V/V_1222.md, scripts et sorties dans V/), relu par E. Analytique d'abord, avec contrôles numériques.

## Verdict : NON pour la paroi (C1 OUI, C2 NON, C3 sans objet, C4 PARTIEL), avec trois pépites

## Résultat principal [D, N]
- **Les trois lectures sont de type I.** La tension de paroi est positive : à la coexistence, l'énergie locale est linéaire ou concave en λ (minimum numérique sur 2 000 états : +6e-4 Π₀).
- **La transition est du premier ordre en toutes conditions.** Le terme quartique est toujours négatif : β/2 = −(Π₀ + q²/8πG).
- **La raison : la GKR est de classe paramagnétique, pas orbitale.** Le coût du champ se paie sur place, par contre-polarisation des rotors, comme la limite de Pauli–Clogston d'un supraconducteur, et non comme l'effet Meissner. Seule la classe orbitale a deux longueurs, un κ et des tourbillons.
- **Le dictionnaire casse en trois endroits :**
  1. le champ de soutien q est longitudinal (loi de Gauss) : c'est l'analogue de E, pas de B, et il n'a pas de quantum de flux ;
  2. en lecture A, un potentiel vecteur proportionnel à q est une pure jauge ;
  3. il n'y a pas de réseau ionique, et la chaleur latente s'élimine du bilan de paroi (1216).
- **Longueurs (Voie lactée).** Le secteur longitudinal, celui qui porte le déficit, a κ ≤ 9e-7. Le secteur transverse serait de type II, mais il ne porte que ~1,6e-6 Π₀.
- **Même un type II aurait le mauvais signe** en deçà d'environ 315 kpc (Voie lactée), où une énergie de surface négative tirerait la paroi vers l'intérieur.

## Par lecture
- **A (vide polarisé) :** κ indéfini ou nul ; aucune source de phase dans les rotors.
- **B (charge) :** le condensat de charge est des deux côtés de la paroi, qui n'est donc pas une interface S/N. Les tourbillons de rotation ont un quantum h/m minuscule, sans effet sur la paroi.
- **C (unifiée) :** c'est la limite K_u → 0 de 1216, d'où F > 0 au-delà de r_ex. Elle est aussi contredite par les naines (1196).

## Autres résultats
- **Le terme de bord de 1219 ne sort pas de Ginzburg–Landau** : le couplage minimal n'a pas de terme linéaire en ∇|Φ|, et une tension de type I varie comme q, pas comme q².
- **Contrôles.** La forme 1 − T²/T_c² ne se retrouve pas ; c'est la pénalité, pas la dispersion, qui joue la température. Coupler u au potentiel violerait le principe d'équivalence, et un terme de London déplacerait ε_G.
- **Rotors (C4 PARTIEL).** Le U(1) des liens et la loi de Gauss viennent des rotors. Restent posés : la limite S → ∞, la charge U(1) de Ψ et le couplage 4πG. **e* = 1, pas 2**, car la charge est sur le seul trio A. La paire est une molécule serrée charge–flux, côté BEC, pas une paire de Cooper.

## Pépites
1. **Le champ d'état est le pseudo-spin d'Anderson [D, N ; physique I].** λ = sin²(πu/2) est exactement le facteur de cohérence v² de BCS pour un angle de Bloch πu, et K_u est la raideur de Fubini–Study à azimut figé. Le champ d'activité u de la GKR est donc, mathématiquement, l'angle du pseudo-spin d'une théorie de paires. Une phase ajoutée n'aurait de raideur que dans la paroi, et aucun tourbillon de volume n'est stable.
2. **Le triplet 1 : 2 : 4 [D, N].** Les seuils de la GKR (naissance, coexistence, retour) sont dans le rapport 1 : 2 : 4. C'est le triplet de Clogston–Sarma d'un supraconducteur BCS à T = 0 en champ de Zeeman (en h² : 0,25, 0,5 et 1, recalculés).
   - **Remarque d'E [D, élémentaire].** Pour toute pénalité homographique Π₀λ/(1+aλ), le seuil de coexistence est la moyenne géométrique des deux autres, comme dans le cas BCS. Le facteur 2 exact de part et d'autre vient de a = 1. La coïncidence se réduit donc à cette seule valeur.
   - **Leçon structurelle :** la sélection des phases GKR est de classe paramagnétique, comme la limite de Pauli d'un supraconducteur.
3. **Le postulat 4πG [D].** Il équivaut à une fréquence plasma linéaire nulle pour le mode longitudinal de la charge (ω_p² = 4πGρε_G). C'est ce qui permet à la phase de Higgs du modèle de jauge de garder la portée en 1/k².
4. **Rayon de bascule ≈ 315 kpc** (Voie lactée) [D, C] : en deçà, toute énergie de surface négative tire la paroi vers l'intérieur.

## Erreurs du protocole (et de la discussion d'E avec l'auteur)
1. q ↔ H est faux : q est l'analogue de E.
2. La cassure n'est pas « expulse ou porte », mais l'opposition local/orbital, plus l'absence de réseau.
3. Le G < 0 de 1219 est une énergie de paroi positive.
4. **« La dispersion joue la température » a le mauvais signe** : plus de dispersion favorise la polarisation. E l'avait dit à l'auteur et le corrige.
5. Le type n'est fixé par κ que s'il existe deux longueurs.
6. e* vaut 1, pas 2.

## Conséquences
- L'analogie avec la paire de Cooper ne fournit pas l'ingrédient de paroi. Elle classe la GKR : la sélection et la paroi relèvent de la limite paramagnétique (Pauli–Clogston), où les parois sont de type I et où l'état mixte orbital n'existe pas.
- **Piste suggérée par la classe paramagnétique [O] :** la seule issue connue de la limite de Pauli est l'état FFLO, un paramètre d'ordre modulé dans l'espace. Il exige une raideur de gradient négative à un ordre, alors que K_u > 0 au premier ordre. Un terme d'ordre supérieur des rotors le pourrait-il ? Non calculé.
- À porter dans la v27 (paragraphe « La paire de trios » ou annexe) : les pépites 1 à 3, avec leurs statuts. La paroi reste la question ouverte n° 1.

Limites : 1187 et 1188 ne sont pas sur disque (cités d'après la note de jauge et l'article) ; la physique GL et BCS est citée de mémoire ; le secteur transverse est chiffré sous hypothèse [C].
