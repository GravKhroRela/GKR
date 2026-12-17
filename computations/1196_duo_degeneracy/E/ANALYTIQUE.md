# 1196 — E : la dégénérescence du duo sépare-t-elle galaxies et amas ?

17 décembre 2026. Code : e1196.py ; cellules du noyau (sorties ci-dessous) ; e1196_sparc_D1.csv, e1196_sparc_D2.csv. nλ³ ∝ m⁻⁴ : un système de dégénérescence d à 2 eV atteint le seuil 2,612 pour m_seuil = 2 eV × (d/2,612)^(1/4).

## Q1 — nλ³ à m = 2 eV [N]
| Systèmes | Rayon | nλ³ (2 eV) | Masse au seuil m_seuil |
|---|---|---|---|
| SPARC (153), densité sombre des données | tous les points | min 7,4 (UGC 12506), médiane 1,1e4 | 2,60 eV (la moins dégénérée) |
| SPARC, charge NFW plafonnée | tous les points | min 106 (UGC 9133), médiane 1,9e4 | 5,05 eV |
| Groupes X de Gastaldello (16) | r_D (Δ = 500–2500) | 0,79 à 23,5 | 1,48 à 3,47 eV ; 5/16 au-dessus de 2,6 eV (NGC 1550, NGC 2563, NGC 533, NGC 5129, NGC 4325) |
| Groupes de Milgrom (10, densité moyenne) | R_proj ≈ 360–700 kpc | 24 à 240 | 3,5 à 6,2 eV |
| Amas X-COP (12) | 0,1 R500 / R500 / R200 | 24–110 / 0,09–0,36 / 0,03–0,10 | ≤ 5,10 / ≤ 1,22 / ≤ 0,9 eV |
| Sphéroïdes satellites (8) | r_1/2 | 1,2e8 à 4,4e9 | ≥ 166 eV |
| Naines isolées (13) | r_1/2 | 1,1e7 à 5,0e9 | ≥ 91 eV |

## Q2 — Fenêtre de masse [N]
- **Galaxies dégénérées partout** (SPARC, densité des données) : m < 2,60 eV.
- **Amas X-COP non dégénérés à R500** : m > 1,22 eV (à R200 : m > 0,9 eV).
- **Groupes** : tous non dégénérés à r_D seulement si m > 3,46 eV (Gastaldello) ; pour les groupes de Milgrom, m > 6,2 eV.

La dégénérescence **seule** ne sépare pas les galaxies des groupes : fenêtre vide (m_min = 3,5–6,2 eV > m_max = 2,6 eV). **C1 : NON au sens du critère** (dégénérescence comme seul critère de phase).

Elle sépare en revanche les galaxies des **amas** (au-delà de R500) pour **1,2 < m < 2,6 eV**, soit **0,6 à 1,3 eV par trio** — l'ordre de grandeur proposé par l'auteur (~1 eV par trio).

## Q3 — Sensibilités [N]
- Charge diluée d'un facteur 2 dans les galaxies : m_max = 2,18 eV ; la fenêtre galaxies/amas [1,22 ; 2,18] eV subsiste. **C2 : OUI pour la fenêtre galaxies–amas.**
- Avec la charge NFW plafonnée au lieu de la densité des données, les galaxies restent dégénérées jusqu'à 5 eV : la borne haute vient des galaxies où la densité sombre observée est faible (UGC 12506).
- Rayon des groupes : à r_D (Δ = 1250–2500), les petits groupes sont denses et dégénérés ; plus loin, nλ³ baisse (ρ/σ³). La conclusion dépend du rayon où l'excès de masse est mesuré, que les tables ne donnent pas finement.

## Q4 — Ce qui manque [I, O]
- **Combiner avec le critère de l'annexe I (h < p).** Dans l'architecture actuelle, un domaine ne peut s'ouvrir que si la charge est sous la loi (h < p). Ce critère ferme déjà les cœurs d'amas et, avec une charge de type ΛCDM, les groupes au-dessus de ~3e12 M☉ (1193). La dégénérescence ajoute ce que ce critère ne donne pas : **elle garde fermées les périphéries d'amas**, où la loi reprend le dessus sur la charge (h < p, 1193) mais où la charge n'est pas dégénérée (nλ³ ≈ 0,03–0,36 entre R500 et R200 à 2 eV). Les données X-COP exigent bien de la masse en plus de la loi à R200 (1,2 ± 0,2, v26). Critère combiné proposé : **polarisé ⇔ h < p et nλ³ > 2,612**.
- **Groupes** : dégénérés dans la fenêtre ; ils doivent être fermés par h > p. À vérifier avec leur charge réelle (masse sombre de Gastaldello) au rayon de mesure.
- **Satellites et naines** : extrêmement dégénérés (nλ³ ≥ 1e7) ; la dégénérescence ne les ferme pas. Les satellites restent non polarisés par la règle « une seule polarisation par milieu » (v26).
- **Lien dégénérescence ↔ polarisation** : interprétation (une onde cohérente a une phase que l'horloge verrouille, L_TΨ ; un gaz non dégénéré n'en a pas), non dérivée.

## Verdict E
- La dégénérescence d'un duo de **1,2 à 2,6 eV (0,6–1,3 eV par trio)** est compatible avec toutes les galaxies (dégénérées) et toutes les périphéries d'amas X-COP (non dégénérées). C'est l'ordre de grandeur de l'auteur.
- Elle ne sépare pas à elle seule les galaxies des groupes ; ce rôle revient au critère h < p de l'annexe I. Le critère combiné (h < p et dégénérée) est à tester sur les groupes avec leur charge réelle.
- Elle ne touche pas au problème de l'excès de charge dans les galaxies (1195).

## Ce que ce dossier ne doit pas affirmer
1. Que la dégénérescence explique seule la séparation galaxies / groupes (fausse pour 5 groupes de Gastaldello et les 10 groupes de Milgrom dans la fenêtre).
2. Que le lien dégénérescence ↔ polarisation est dérivé.
3. Que la masse du duo est mesurée : c'est une fenêtre de compatibilité.
4. Que les groupes sont fermés par h > p (non calculé ici avec leur charge réelle).
