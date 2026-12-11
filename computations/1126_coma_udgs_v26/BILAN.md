# BILAN 1126 — Galaxies ultra-diffuses de Coma, membres d'un amas non polarisable (v26)

11 déc. 2026. Le protocole a été écrit avant calcul. E (E/e1126.py, out_e1126.txt) et V (V/RAPPORT_V.md, avec une reprise après correction des données) ont travaillé indépendamment. **Leurs chiffres concordent (χ² de référence : 28,7 chez E et V).**

**Verdict : PARTIEL** (C2, χ² = 28,7 pour 11 UDG ; seuils OUI ≤ 20,4, PARTIEL ≤ 40).

## Données
Freundlich et al. 2022 (A&A 658, A26), table 1, soit 11 UDG. Extraction ar5iv contrôlée sur la table A&A. **Correction en cours de dossier :** pour J130026.26 et J130038.63, la marque porte sur n (n = 1 supposé), et non sur σ. Seul DFX1 a une σ centrale. J130005.40 (37 ± 6 km/s) et les faibles M/L des deux galaxies à n = 1 sont confirmés.

## Résultats
- **C1 (état).** Avec la distance 3D moyenne (d_mean), les 11 UDG sont polarisables pour M200 de Coma entre 1 et 2e15. Avec la distance projetée, 7/11 le sont ; J125848.94, J125937.23, J130005.40 et J130028.34 ne le sont pas, à un facteur 1,07–2 sous le seuil en masse. Seuls la distance et l'énergie de gradient sur r_J (6–11 R_e) décident ; la pénalité et la charge de l'amas n'y changent rien (V).
- **C2–C3 (dispersions), référence 1,3e15, d_mean :**

| Modèle | χ² (β = 0) | dans 1σ / 2σ | χ² (β = 0,5) | dans 1σ / 2σ |
|---|---|---|---|---|
| Loi isolée (état prédit) | **28,7** | 5 / 8 | 20,6 | 7 / 10 |
| Sans J130005.40 | 16,2–16,3 | | 9,7 | |
| Distance projetée, poussière effondrée (b) pour les 4 non polarisables | 19,0 | 6 / 8 | 12,6 | 7 / 11 |
| Newton, baryons seuls | 173,5 | | 166,8 | |
| **Loi + champ extérieur de Coma (contrôle C4)** | **137–158** | 1 / 2–3 | 134–150 | |

- La loi isolée prédit trop bas en moyenne : facteur d'échelle optimal sur σ de 1,36 (β = 0), 1,23 (β = 0,5). J130005.40 est à 3,5σ au-dessus de la prédiction et pèse 12,5 dans le χ².
- **C4.** Un effet du champ extérieur, c'est-à-dire la lecture « soutien commun » rejetée par la v26, est exclu par les données (χ² × 5). Cela confirme observationnellement le résultat analytique de 1124 : la loi d'un membre ne lit pas le champ de l'amas.
- Variante (a), charge gelée en place et tronquée à r_J : même σ que la loi (à 0,05 km/s près). Seule l'issue de l'effondrement d'une charge privée de soutien, la variante (b), encore à calculer (ouvert depuis 1107), distingue les deux états.

## Lecture
- Les UDG de Coma suivent la loi isolée à un facteur ~1,2–1,4 près sur σ, sans effet du champ de l'amas, comme le prédit la v26. L'accord est meilleur avec une anisotropie radiale.
- L'écart restant tient surtout à une galaxie (J130005.40, la plus proche du centre), qui pourrait être non polarisable (distance projetée) avec une charge effondrée.
- Pas de paramètre libre (M/L de la table, a0 fixé).

## Réserves
- Extraction des données par outil web. Les valeurs clés ont été contrôlées, pas la table entière contre le PDF.
- Profils de Coma (NFW, c = 4), géométrie sphérique, anisotropie constante.
- Effondrement de la charge sans soutien : modèle de borne (M_c(r) → M_c(2r)).
