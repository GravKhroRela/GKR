# 1206 — BILAN : RAR SPARC avec la fonction des rotors (hybride) — aussi bonne que les meilleures fonctions empiriques

18 décembre 2026. E : E/ANALYTIQUE.md, e1206.py. V : V/V_1206.md et ses scripts (code propre, n'a pas lu E). Chiffres identiques entre E et V ; V corrige la lecture des écarts de vraisemblance.

## Résultats (E = V)
Échantillon : 153 galaxies passent Q ≤ 2 et Inc ≥ 30° ; 6 perdent tous leurs points avec errV/V < 10 % → 147 galaxies, 2696 points (publié : 2693). Contrôle de la fonction : a = 1,671462 a0 pour g_N = a_rot = a0 (valeur de l'auteur).

| mode | modèle | max ln L | échelle (1e-10 m/s²) | η | σ_int (dex) |
|---|---|---|---|---|---|
| A (Υ fixés 0,5/0,7) | H1 | 1668,9 | a_rot = 1,064 ± 0,017 (robuste ± 0,070) | 1 | 0,123 |
| A | H2 | 1670,2 | 1,120 ± 0,134 | 1,031 ± 0,070 | 0,123 |
| A | M | 1664,4 | a0 = 1,170 ± 0,018 (± 0,076) | — | 0,123 |
| A | S | 1665,6 | a0 = 1,141 | — | 0,123 |
| B (Υ libres, a priori 0,1 dex) | H1 | 2961,9 | 0,873 ± 0,014 (± 0,069) | 1 | 0,056 |
| B | H2 | 2978,2 | 1,050 ± 0,130 | 1,18 ± 0,035 (robuste ± 0,10) | 0,054 |
| B | M | 2962,2 | 0,916 | — | 0,055 |
| B | S | 2947,1 | 0,924 | — | 0,056 |

a0(M) = 1,17 ± 0,02 (± 0,08 robuste) : accord avec McGaugh, Lelli & Schombert 2016 (1,20 ± 0,02 ± 0,24). Multiplier tous les Υ par 0,8 ou 1,2 donne a0(M) = 1,53 ou 0,93.

## Correction de V sur la lecture (importante)
**Les écarts de ln L sont surestimés d'un facteur ~17 à 24**, parce que les points d'une même galaxie sont corrélés (erreurs de distance, d'inclinaison, de Υ). L'avantage de +4,5 de H1 sur M en mode A n'est donc pas significatif. La conclusion correcte est : **H1 est équivalent aux meilleures fonctions empiriques (M), et au moins aussi bon que S.** E avait écrit « meilleur que McGaugh » : retiré.

## Critères
- **C1 : OUI** (équivalent à M ; au moins aussi bon que S), en A et en B.
- **C2 : OUI en A** (1,06e-10). En B, a_rot = 0,87e-10, mais M descend de même (0,92e-10) : relativement à M dans le même mode, a_rot = 0,91 a0(M) (A) et 0,95 a0(M) (B).
- **C3 : OUI en A** (η = 1,03 ± 0,07) ; **non tranché en B** : η = 1,18, à 1,8σ de 1 avec l'erreur robuste. Témoin de V : M et S veulent aussi η > 1 (1,10 et 1,16) sous la même substitution g_N → g_N/η. C'est une renormalisation globale des baryons (gaz compris), interdite aux Υ individuels par leur a priori, et non une propriété de l'hybride.
- **C4 : OUI** (|résidu médian| ≤ 0,025 dex dans les tranches d'au moins 20 points). En A, un léger creux de −0,023 dex vers log g_bar ≈ −9,5 vient du terme +a_rot en régime newtonien ; M n'a pas ce creux.

## Faiblesses du protocole (V)
σ_obs ne contient que errV : σ_int (0,12 dex en A) absorbe distances, inclinaisons et Υ ; vraisemblance profilée biaisant σ_int vers le bas en B (Neyman–Scott) ; il faudrait une vraisemblance par galaxie ou un étalonnage par bootstrap ; ajouter le témoin M2/S2 ; la limite newtonienne g → g_N + a_rot (fonction simple) est exclue par la dynamique planétaire sans bascule (dossier 1208).

## Ce que le dossier ne doit pas affirmer
1. Que l'hybride ajuste SPARC mieux que la fonction de McGaugh.
2. Que SPARC mesure η indépendamment des populations stellaires.
3. Que SPARC teste le terme +a_rot à fort champ (effet ~0,02 dex).
