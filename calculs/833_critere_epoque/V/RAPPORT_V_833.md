# Rapport de V, dossier 833 : un critère local remplace-t-il l'horloge de 832 ?

Rapport du 2 décembre 2026, vérification indépendante.

**Ce que j'ai lu.** `PROTOCOLE_833.md`, `PROTOCOLE_832.md`, et mon propre travail de V pour 832 (`832_cahier_condensat/V/`). **Je n'ai rien ouvert dans aucun dossier E/.**

**Ce que j'ai repris de 832.** Pour garder les mêmes zones et les mêmes points, j'ai copié mon code V de 832 dans `v833_base.py` et `v833_zones.py`. J'y ai fait un seul ajout : le stockage du rayon physique r de chaque point, nécessaire pour L7.
- Contrôle : `zones833.npz` reproduit `zones.npz` de 832 à l'identique, toutes les clés.

**Scripts et sorties, tous dans `V/`.** Exécution par `python3 -I -B`, avec numpy et scipy seulement.

| Script | Rôle | Sortie |
|---|---|---|
| `v833_inventaire.py` | Partie I | `inventaire.out` |
| `v833_tests.py [mode]` | Partie II : étendues, test d'une variable, test des paires | `tests_<mode>.out` |
| `v833_detail.py` | Meilleure paire locale, point par point, et époques des horloges | — |
| `v833_kids.py` | L'obstacle KiDS au-delà de R200 face à Lyman-α | — |

## Partie I — Inventaire

Cosmologie de Planck 2018, plate, matière + Λ ; le rayonnement est négligé (voir l'ambiguïté 4). H0 = 67,4 km/s/Mpc.

### 1–3. Expansion, Λ et croissance (valeurs calculées)

| z | âge [Gyr] | H [km/s/Mpc] | cH [m/s²] | cH/a0 | cH/(2π a0) | ρ_crit [kg/m³] | ρ̄_m [kg/m³] | ρ̄_m/ρ_Λ | Ω_m(z) | Ω_Λ(z) | q | f ≈ Ω_m^0,55 | f exact | D/D0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 1,17 | 558,7 | 5,43e-9 | 48,0 | 7,63 | 5,86e-25 | 5,81e-25 | 99,3 | 0,990 | 0,010 | +0,485 | 0,995 | 0,995 | 0,211 |
| 2 | 3,27 | 204,3 | 1,99e-9 | 17,5 | 2,79 | 7,84e-26 | 7,26e-26 | 12,4 | 0,925 | 0,075 | +0,388 | 0,958 | 0,959 | 0,417 |
| 1 | 5,85 | 120,7 | 1,17e-9 | 10,4 | 1,65 | 2,74e-26 | 2,15e-26 | 3,68 | 0,786 | 0,214 | +0,179 | 0,876 | 0,877 | 0,607 |
| 0,63 | 7,69 | 96,6 | 9,39e-10 | 8,29 | 1,32 | 1,75e-26 | 1,17e-26 | 2,00 | 0,667 | 0,333 | 0,000 | 0,800 | 0,801 | 0,720 |
| 0,3 | 10,26 | 79,1 | 7,68e-10 | 6,79 | 1,08 | 1,18e-26 | 5,91e-27 | 1,01 | 0,503 | 0,497 | −0,246 | 0,685 | 0,685 | 0,853 |
| 0,2 | 11,28 | 74,7 | 7,26e-10 | 6,41 | 1,02 | 1,05e-26 | 4,65e-27 | 0,795 | 0,443 | 0,557 | −0,336 | 0,639 | 0,638 | 0,899 |
| 0 | 13,80 | 67,4 | 6,55e-10 | 5,78 | 0,921 | 8,53e-27 | 2,69e-27 | 0,460 | 0,315 | 0,685 | −0,528 | 0,530 | 0,527 | 1,000 |

Colonnes : D/D0 est la croissance linéaire exacte, intégrale de Heath. « f exact » est d ln D/d ln a.

**a0 et l'expansion.**
- cH0 = 6,548e-10 m/s² et cH0/2π = 1,042e-10 m/s². On a donc **a0 = 1,086 · cH0/2π** : la relation a0 ≈ cH0/2π tient à 9 % près.
- Plus serré encore : **B = 6 a0 = 1,037 · cH0**.
- Par Λ : Λ = 1,091e-52 m⁻² et c²√(Λ/3) = cH0√Ω_Λ = 5,42e-10 m/s², d'où 2π a0/(c²√(Λ/3)) = 1,31.
- Époques où l'égalité serait exacte avec H(z) au lieu de H0 :

| Égalité | z | Âge |
|---|---|---|
| cH(z) = 2π a0 | 0,162 | — |
| cH(z) = B | 0,074 | — |

**Repères de Λ.**
- ρ_Λ = 5,85e-27 kg/m³ et ρ_crit,0 = 8,53e-27 kg/m³.
- Égalité matière–Λ (Ω_Λ(z) = ½) : z = 0,296, à l'âge de 10,30 Gyr.
- Passage de la décélération à l'accélération (q = 0) : z = 0,632, à l'âge de 7,69 Gyr.

**Freinage de la croissance.** D(1+z), normalisé à z = 100, vaut 0,986 à z = 2, 0,956 à z = 1, 0,926 à z = 0,63 et 0,788 à z = 0.
- f exact passe 0,9 à z = 1,17 ; 0,8 à z = 0,63 ; 0,7 à z = 0,34.
- L'approximation Ω_m^0,55 est exacte à 0,003 près.
- Il n'y a pas d'« arrêt » franc : le freinage est progressif, dominé par z ≲ 1. Il atteint 50 % de son effet total (21 %) vers z ≈ 0,5.

### 4. Événements baryoniques (ordres de grandeur DE MÉMOIRE, non calculés, non vérifiés ici)
- **Pic de formation stellaire** (Madau et Dickinson 2014) : z ≈ 1,9, avec ψ ≈ 0,1 à 0,2 M☉ an⁻¹ Mpc⁻³. ψ décroît ensuite d'un facteur ~10 jusqu'à z = 0. La moitié des étoiles actuelles s'est formée avant z ≈ 1,3.
- **Pic d'activité AGN et quasars** : z ≈ 2 à 2,5. La densité d'accrétion des trous noirs suit à peu près la formation stellaire.
- **Réionisation de H I** : z ≈ 7 à 8 (Planck : z_re ≈ 7,7), achevée vers z ≈ 5,5 à 6.
- **Réionisation de He II** : de z ≈ 4 à z ≈ 2,7–3.
- **Température de l'IGM à densité moyenne** :
  - T0 ≈ 1e4 K, avec un maximum d'environ 1,5 à 2e4 K vers z ≈ 3 (chauffage par He II) ;
  - décroissance adiabatique ensuite ;
  - indice γ ≈ 1,3 à 1,6.
- **Gaz chaud-tiède (WHIM, 1e5 à 1e7 K)** : il apparaît à z ≲ 2 par les chocs de structure. À z = 0, il porte ~30 à 50 % des baryons, alors que la forêt photo-ionisée passe d'environ 90 % des baryons à z ~ 3 à environ 30 % à z ~ 0.
- **Assemblage des amas** (M > 1e14 M☉) à z ≲ 1, et constitution de la séquence rouge (extinction de la formation stellaire) à z ≲ 2.

### Sensibilité d'un condensat sans collision

| Item | Sensible directement (gravitation, expansion) ? |
|---|---|
| H(z), ρ_crit(z), ρ̄_m(z) | **Oui** : expansion et gravitation. |
| Ω_Λ(z), q(z) | **Oui**, par l'expansion. Ω_Λ(z) = Λc²/3H². Localement, Λ n'agit que par ρ_Λ, constante, ce qui est la variable L1. |
| cH(z) comparé à a0 | Seulement si la loi y fait entrer H ; GKR a un a0 constant, donc **non** tel quel. |
| f(z), freinage de la croissance | **Oui** : gravitation et expansion. |
| Formation stellaire, AGN, réionisations, T_IGM, WHIM | **Non directement** : seulement par la gravitation des baryons redistribués, ou par un couplage non gravitationnel au gaz ou au rayonnement, ce qui serait une physique nouvelle. |

Les quatre événements baryoniques (pic de formation stellaire, pic AGN, He II, WHIM) tombent tous dans 2 ≲ z ≲ 4 ou ≲ 2. Ils sont « dans l'intervalle » de 832, mais ne sont pas testables ici, faute de variable locale qui les porte.

## Partie II — Variables et étendues par zone

Il s'agit des mêmes points que dans 832 :

| Zone | Points |
|---|---|
| A1 | 3391 |
| A2 | 60 |
| P1 | 244 |
| P2 | 3465 |
| P3 | 26 |
| P4 | 14 |

Chaque point garde son z.
- L7 = σ_c/(H(z) r), avec r le rayon physique.
- M_b/M_c est le rapport des masses enfermées (voir l'ambiguïté 3).

Étendues : percentiles 5–95 % pour A1, A2, P3 et P4 ; étendue complète pour P1 et P2. Mode principal.

| Variable | A1 SPARC | A2 KiDS | P1 linéaire | P2 Lyα | P3 X-COP | P4 groupes |
|---|---|---|---|---|---|---|
| L1 ρ_c/ρ_Λ | 7,0e3 – 1,1e6 | 0,385 – 4,8e3 | 522 – 5,4e8 | 10,4 – 832 | 40 – 1,5e4 | 67 – 733 |
| L2 ρ_c/ρ_crit(z) | 4,8e3 – 7,8e5 | 0,215 – 2,7e3 | 0,84 – 4,37 | 0,78 – 8,3 | 25 – 9,3e3 | 44 – 495 |
| L3 ρ_c/ρ̄_m(z) | 1,5e4 – 2,5e6 | 0,485 – 6,1e3 | 0,84 – 4,37 | 0,84 – 8,38 | 69 – 2,6e4 | 127 – 1,5e3 |
| L4 g_N/cH | 0,028 – 1,21 | 7,7e-5 – 0,058 | 8,8e-6 – 3,5e-4 | 0 – 2,8e-3 | 0,025 – 0,345 | 0,014 – 0,056 |
| L5 g_b/cH | 4,0e-3 – 1,06 | 5,8e-7 – 5,6e-3 | 1,4e-6 – 5,5e-5 | 0 – 4,3e-4 | 7,4e-3 – 0,069 | 3,6e-3 – 7,4e-3 |
| L6 g_c/cH | 0,022 – 0,18 | 7,7e-5 – 0,048 | 7,4e-6 – 2,9e-4 | 0 – 2,3e-3 | 0,018 – 0,262 | 9,8e-3 – 0,049 |
| L7 σ_c/(H r) | 56 – 1,2e3 | 0 – 38,7 | 0 | 0 – 2,94 | 6,5 – 105 | 9,8 – 22,7 |
| G1 Ω_Λ(z) | 0,673 – 0,685 | 0,557 | 1,6e-9 – 1,6e-3 | 0,010 – 0,0745 | 0,626 – 0,654 | 0,653 – 0,677 |
| G2 q(z) | −0,527 – −0,509 | −0,336 | 0,498 – 0,500 | 0,388 – 0,485 | −0,482 – −0,439 | −0,515 – −0,479 |
| M_b/M_c | 0,123 – 8,1 | 0,008 – 0,142 | 0,186 | 0,186 | 0,229 – 0,636 | 0,112 – 0,400 |

Les variables locales de 832 (ρ_c, σ_c, g_b, g_N, |Φ|/c², ρ_c/σ_c³, drapeau virialisé, z) sont identiques à celles du rapport V 832 ; voir `tests_principal.out`.

**L'obstacle de 832 en variables L.** Je compare les 35 points KiDS au-delà de R200 (σ = 0) à Lyman-α :

| Variable | KiDS au-delà de R200 | Lyman-α |
|---|---|---|
| L1 | 0,39 – 51 | 10 – 832 |
| L2 | 0,22 – 28 | 0,78 – 8,3 |
| L3 | 0,49 – 64 | 0,84 – 8,4 |
| L4 | 6e-5 – 7e-3 | 0 – 2,8e-3 |
| L5 | 9e-8 – 1,4e-4 | 0 – 4,3e-4 |
| L6 | 6e-5 – 7e-3 | 0 – 2,3e-3 |
| L7 | 0 | 0 – 2,9 |

**Toutes les variables L recouvrent les deux.** Normaliser par H(z) ou par ρ(z) ne casse pas la dégénérescence : les deux milieux sont froids et modérément surdenses, et ont la même structure g/(cH) ~ (Ω_m/2)(1+δ)(Hr/c).
- Seul M_b/M_c les distingue (0,001 à 0,04 contre 0,186). C'est un artefact de convention : à KiDS, M_b = 1,3 M_* ignore le gaz chaud.

## Tests

### Une variable (boîtes)
**Aucune variable ne sépare** : ni L1 à L7, ni G1 ou G2, ni aucune locale de 832.
- G1 et G2 échouent seules parce que P3 et P4 sont à bas z (z ≈ 0,01 à 0,09), donc dans le même intervalle d'Ω_Λ que SPARC.

### Paires
Le test porte sur les points rognés : pour A1, A2, P3 et P4, je retiens les points dans [5 % ; 95 %] des deux variables de la paire ; P1 et P2 sont pris complets. Règles ET et OU, sens libres. Je donne pour chaque paire :
- un test exact à zéro erreur ;
- le nombre minimal de points mal classés ;
- en complément, la fraction maximale mal classée par zone ;
- un test de boîtes en contrôle.

**Paires locales.** Il y en a 105, prises parmi L1 à L7 et les huit locales de 832.
- **Aucune ne sépare**, dans aucun mode et dans aucun des deux tests (points rognés, boîtes).
- Meilleures paires (mode principal) :

| Paire | Points mal classés | Dont | Règle | Fraction max par zone |
|---|---|---|---|---|
| (L2, M_b/M_c) | 10 | 10 sur 22 en P3 | P si L2 ≤ 596 ET M_b/M_c ≥ 0,12 | 0,084 |
| (L3, M_b/M_c) | 10 | 8 en P3, 2 en A2 | P si L3 ≤ 9,9e3 ET M_b/M_c ≥ 0,12 | 0,070 |
| (L7, M_b/M_c) | 11 | — | — | — |
| (L6, M_b/M_c) | 22 | — | — | — |
| (L3, ρ_c/σ_c³) | 25 | tous en A2 | P si L3 < 9,5 OU ρ/σ³ < 6,8e-40 | — |
| (L6, σ_c) | 26 | tous en A2 | — | — |

Avec ρ_b/ρ_c local à la place de M_b/M_c (variante `rhob`), la meilleure est (L3, ρ_b/ρ_c) : 8 points mal classés, et une fraction maximale par zone de 0,035.

**Ces quasi-séparations sont des effets du rognage.**
- Sur les points non rognés, la règle (L3, M_b/M_c) classe mal 75 à 388 points de SPARC selon le seuil.
- La partie « M_b/M_c ≥ 0,12 » repose sur l'artefact KiDS décrit plus haut.
- Le seuil de surdensité (~1e4) est un nombre nouveau, qui n'est pas d'ordre unité.

**Paires avec horloge.** Il y en a 31 : G1 ou G2 avec chaque locale, plus (G1, G2).
- **(G1, ρ_c/σ_c³) et (G2, ρ_c/σ_c³) séparent** exactement, avec 0 point mal classé, et aussi en boîtes, dans les 5 modes.
  - Règle : condensat présent si **Ω_Λ(z) < Ω_Λ* OU ρ_c/σ_c³ < x***, avec Ω_Λ* ∈ ]0,0745 ; 0,557[ (de façon équivalente q* ∈ ]−0,336 ; 0,388[) et x* ∈ ]1,5e-40 ; 6,8e-40[ SI.
- **(G1, σ_c) et (G2, σ_c) séparent** dans 4 modes sur 5 (σ* ≈ 270–282 km/s). Elles tombent en mode `sigtot`, comme dans 832.
- Aucune autre paire avec horloge ne sépare. Les meilleures suivantes sont (G, M_b/M_c), avec 6 points mal classés (P4), et (G, |Φ|/c²), avec 15.
- Contrôle avec z brut : (z, ρ/σ³) et (z, σ) séparent exactement comme dans 832. Les paires G et z sont équivalentes, car G1 et G2 sont monotones en z.

**Modes testés** (`tests_<mode>.out`) :
- `principal` ;
- `rhoA2z02` (fond KiDS × 1,2³) ;
- `sigtot` (σ de SPARC dans le potentiel total) ;
- `rhob` (ρ_b/ρ_c au lieu de M_b/M_c) ;
- `rhoder` (ρ_c de P3 et P4 par dérivée).

Les conclusions ne changent dans aucun mode, sauf la chute de (G, σ_c) en `sigtot`.

## Verdict : **T3 — HORLOGE PHYSIQUE**

Seules des paires contenant G1 ou G2 séparent. Leur membre local est ρ_c/σ_c³, robuste, ou σ_c, fragile.
- **L'horloge peut être Λ ou l'accélération ; les données ne les distinguent pas.** G1, G2 et z sont monotones l'un de l'autre : en cosmologie plate matière + Λ, q = ½ − (3/2)Ω_Λ.
- **La bascule imposée** se situe à Ω_Λ* ∈ ]0,075 ; 0,557[, ce qui équivaut à q* ∈ ]−0,34 ; +0,39[ et à **z* ∈ ]0,2 ; 2[**. C'est exactement l'intervalle de 832 : la conversion ne le resserre pas.
- **Repères naturels à l'intérieur de l'intervalle** :
  - égalité matière–Λ, Ω_Λ = ½ : z = 0,296 ;
  - q = 0 : z = 0,632.
- **Repères à l'extérieur, de peu** : une horloge liée à a0 comme cH(z) = 2π a0 (z = 0,162) ou cH(z) = 6 a0 (z = 0,074). Elle classerait KiDS (z = 0,2) du côté « présent ». Elle est donc exclue, mais seulement par la convention z = 0,2 de KiDS.
- Les repères baryoniques (pic de formation stellaire et AGN à z ≈ 2, He II à z ≈ 3) sont au bord ou hors de l'intervalle. De toute façon, aucune variable locale ne les porte.

**Le séparateur s'écrit-il avec g_b, g_c, g_D, a0, H, Λ, c sans constante nouvelle ? Non.**
- La moitié horloge, oui : Ω_Λ(z) = Λc²/3H², avec Ω_Λ* = ½ ou q* = 0 comme nombres d'ordre unité admissibles.
- La moitié locale, non : elle exige σ_c, une propriété cinétique du condensat qui n'est pas un champ de GKR, et un seuil dimensionné nouveau (ρ/σ³ ~ 3e-40 SI, soit une masse de dégénérescence ~2 eV, ou σ ~ 275 km/s).
- Aucune combinaison de g_b, g_c, g_D, rapportés à cH ou non, ne sépare, même avec une horloge : les meilleures paires (G, L4/L5/L6) classent mal 30 à 35 points (tout P3 et P4).
- Ni T1 ni T2 : aucune séparation locale n'existe, même avec une constante nouvelle.

## Ambiguïtés et lectures
1. **« Points rognés 5–95 % ».** Je les lis comme un rognage joint, zone par zone, sur les deux variables de la paire, sans rognage pour P1 et P2. Le test de boîtes de 832 est donné en contrôle. Les deux lectures concordent sur les séparations.
2. **« Nombre de points mal classés ».** Je minimise le total. P2 compte 3465 points de grille contre 10 à 26 pour P3 et P4, si bien que l'optimum sacrifie les petites zones. J'ajoute donc la fraction maximale par zone.
3. **M_b/M_c (833) contre ρ_b/ρ_c (832).** Principal : rapport des masses enfermées. Variante `rhob` : rapport local de 832. Le verdict est le même.
4. **H(z) en matière + Λ seulement.** À z = 1100, le rayonnement augmenterait H d'environ 15 %, ce qui reste sans effet ici. q = Ω_m(z)/2 − Ω_Λ(z).
5. **z par point.**
   - SPARC : z = H0 D/c.
   - KiDS : z = 0,2 fixe. C'est le point qui borne Ω_Λ* ; un z effectif différent pour les lentilles déplacerait la borne basse.
   - Groupes : z de mémoire (comme dans 832).
6. **L7.** r est le rayon physique : λ/(1+z) pour P1 et P2, r_D pour P4. L7 = 0 là où σ = 0.
7. **Fond KiDS.** Il est pris à ρ_crit(0), comme dans 817. La variante ×1,2³ est sans effet.
8. **Drapeau « virialisé ».** Il est inclus dans les paires locales, conformément à la liste de 832.
9. **Différence de lecture entre L1 et L2–L3.** L1 utilise une ρ_Λ constante : elle est locale au sens strict. L2 et L3 font entrer H(z) et (1+z)³ : ce sont des variables locales normalisées par une horloge. Je les ai comptées comme locales, comme le fait le protocole.

## Résumé en 10 lignes
1. J'ai repris mes zones V de 832 (mêmes 7200 points environ, reproduits à l'identique) en ajoutant r pour L7, sans lire aucun E/.
2. Inventaire : a0 = 1,086 · cH0/2π et B = 6a0 = 1,037 · cH0 ; Ω_Λ = ½ à z = 0,296 ; q = 0 à z = 0,632 ; f ≈ Ω_m^0,55 vaut 0,96 à z = 2 et 0,64 à z = 0,2.
3. Les événements baryoniques (de mémoire) : pic de formation stellaire et AGN à z ≈ 2, He II à z ≈ 3–4, T_IGM ≈ 1–2e4 K, WHIM à z ≲ 2. Ils n'agissent sur un condensat sans collision que par les baryons.
4. Aucune variable seule ne sépare : ni L1–L7, ni G1, ni G2.
5. L'obstacle KiDS au-delà de R200 face à Lyman-α persiste dans toutes les L : ρ/ρ̄, ρ/ρ_crit, g/cH et σ/Hr se recouvrent.
6. Aucune des 105 paires locales ne sépare. La meilleure, (L3 ou L2, M_b/M_c), classe mal 8 à 10 points rognés, mais des centaines sans rognage.
7. Séparent exactement, dans tous les modes : (G1, ρ_c/σ_c³) et (G2, ρ_c/σ_c³). (G, σ_c) sépare aussi, mais tombe en mode `sigtot`.
8. **Verdict T3 (horloge physique)** : Λ ou accélération, indiscernables. La bascule est Ω_Λ* ∈ ]0,075 ; 0,557[, soit z* ∈ ]0,2 ; 2[, qui contient Ω_Λ = ½ (z = 0,30) et q = 0 (z = 0,63).
9. Une horloge liée à a0 (cH(z) = 2π a0, z = 0,16) tombe juste hors de l'intervalle et classerait mal KiDS à z = 0,2.
10. Le séparateur ne s'écrit pas avec g_b, g_c, g_D, a0, H, Λ, c seuls : l'horloge oui, mais la moitié locale exige σ_c et un seuil nouveau (ρ/σ³ ~ 3e-40 SI).
