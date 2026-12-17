# 1196 — BILAN : la dégénérescence du duo sépare-t-elle galaxies et amas ?

17 décembre 2026. E : E/ANALYTIQUE.md, e1196.py, e1196_runs.py, e1196_sparc_D{1,2}.csv. V : V/V_1196.md, v1196_*.py, out/ (code indépendant, n'a pas lu E). Idée de l'auteur : la charge est un duo indissociable de six rotors (deux trios d'~1 eV), boson de masse m ; hypothèse testée [I] : polarisable ⇔ charge dégénérée (nλ³ > 2,612).

## Correction principale (V) : la borne haute de E reposait sur du bruit
E avait trouvé, pour SPARC (densité sombre déduite des données), un minimum nλ³ = 7,4 à 2 eV, d'où m_max = 2,6 eV et une fenêtre galaxies/amas [1,2 ; 2,6] eV « soit 0,6–1,3 eV par trio ». V montre que le point minimal de 87 % des galaxies a une significativité S < 2 (densité sombre nulle aux erreurs près). Le minimum brut vaut 0,41 (NGC 0289, S = 0,001 ; m_max = 1,26 eV) ; il dépend du lissage (1,26 / 1,80 / 2,67 eV). **En ne gardant que les points significatifs (S ≥ 2), le minimum vaut 140 (UGC 9133) : les galaxies restent dégénérées jusqu'à m ≈ 5,05–5,41 eV.** La coïncidence « ~1 eV par trio » annoncée par E n'est pas établie.

## Résultats (m = 2 eV ; E = V sur les systèmes autres que SPARC)
| Systèmes | nλ³ à 2 eV | Masse au seuil |
|---|---|---|
| SPARC, points significatifs | min 140 (UGC 9133), médiane ~1,4e4 | ≈ 5,1–5,4 eV |
| Groupes X de Gastaldello, à r_D | 0,79–23,5 | jusqu'à 3,46 eV (NGC 2563) ; à 2 eV, 11 des 14 groupes non polarisés sont dégénérés (V) |
| Groupes de Milgrom | SIS locale 1,8–7,5 ; densité moyenne 24–123 | 2,60 (SIS) / 5,23–6,2 eV (moyenne, estimateur douteux : M_dyn = 8–15 σ²R/G, fichier « à documenter ») |
| X-COP : 0,1 R500 / R500 / R200 | 24–111 / 0,09–0,36 / 0,03–0,10 | ≤ 5,10 / 1,22 / 0,89 eV |
| Naines (satellites et isolées) | 1e7–5e9 | ≥ 91 eV |

## Fenêtre de masse du duo (critère : galaxies dégénérées, groupes et amas non dégénérés)
- À la lettre du protocole : **vide** (V).
- En lecture robuste (S ≥ 2, ajout de V hors protocole) : **[3,46 ; 5,41] eV**, soit **1,7 à 2,7 eV par trio** ; si l'on exige aussi des cœurs d'amas X-COP non dégénérés : [5,10 ; 5,41] eV, très étroit.
- **2–3 eV est exclu par les groupes à r_D dans toutes les lectures.**
- Sensibilités (V) : dilution ×2 → [3,46 ; 4,55] ; σ = V_obs → [3,46 ; 4,17] ; les deux → [3,46 ; 3,51], presque fermée ; groupes à r500 → [2,25 ; 5,41] ; groupes à 0,1 r500 → vide.
- Tension supplémentaire (E, d'après la v26) : la charge des galaxies doit rester dégénérée aux rayons des lentilles (~300 kpc) si les domaines s'y étendent ; la v26 en tirait mc² ≲ 3,4–4,5 eV. Une masse de ~5 eV fermerait les domaines plus tôt.

## Critères
- **C1 : NON à la lettre ; PARTIEL en lecture robuste** (fenêtre hors de 2–3 eV).
- **C2 : fragile** (la fenêtre robuste se ferme presque en combinant dilution et choix de σ ; ne résiste pas à l'estimateur de densité moyenne des groupes de Milgrom).
- **C3** : systèmes mal classés et facteurs dans V_1196.md §5.

## Ce qui reste utile
- **Le porteur doit être un boson** (V) : nλ³ est le nombre d'occupation central ; une charge fermionique de 1–2 eV est exclue dans les galaxies (type Tremaine–Gunn). Un duo indissociable de deux trios fermioniques l'est : cela va dans le sens de l'auteur, sans le démontrer.
- **Rôle possible dans un critère combiné** (E) : polarisé ⇔ h < p et nλ³ > 2,612. La dégénérescence fermerait les périphéries d'amas (h < p, non dégénérées pour m ≳ 0,9–1,2 eV), où X-COP exige de la masse en plus de la loi ; h > p fermerait cœurs et groupes. Non testé sur la charge réelle des groupes.

## Réserves
- Le seuil 2,612 vaut pour un gaz de Bose idéal à l'équilibre ; une charge en chute libre est sans collisions (V).
- Table de Gastaldello marquée « UNRELIABLE… to be checked » dans son en-tête, mais déclarée identique à l'article dans SOURCES.md ; r_D recalculé concorde à 3 % (V).
- NGC 3992 (groupe de Milgrom) sans excès MOND : écarté du calcul de m_min (V).
- Les satellites (1e8–4e9) et les naines isolées (toutes dégénérées) ne sont pas classés par la dégénérescence : le « 6 sur 8 » de la v26 ne s'en déduit pas.

## Ce que le dossier ne doit pas affirmer
1. Que la dégénérescence sépare seule galaxies et groupes à 2–3 eV.
2. Que la masse « ~1 eV par trio » est trouvée par les données (la borne de E venait de points bruités).
3. Que le lien dégénérescence ↔ polarisation est dérivé.
4. Que la fenêtre robuste est solide (filtre de significativité ajouté, sensibilités fortes).
5. Que les groupes sont fermés par h > p (non calculé avec leur charge réelle).
6. Que la table de Gastaldello est vérifiée sans réserve.
