# Sources des données

Copies des données publiques utilisées par les calculs. Citer les publications d'origine.

Les tables qui ne sont pas des fichiers originaux ont été recontrôlées le 3 décembre 2026 contre leur source. La colonne « Contrôle » donne le résultat.

| Fichier | Source | Contrôle |
|---|---|---|
| `sparc/SPARC_Lelli2016c.mrt`, `sparc/rotmod/*` | SPARC — Lelli, McGaugh & Schombert 2016, AJ 152, 157 | fichiers originaux de la base SPARC |
| `donnees_astro/contenu/06_lentilles_brouwer_mistele/brouwer/` | KiDS-1000, RAR de lentille — Brouwer et al. 2021, A&A 650, A113 | fichiers publiés avec l'article |
| `donnees_web/mistele24_table1_mrt.txt` | Mistele, McGaugh, Lelli, Schombert & Li 2024, ApJL, table 1 | fichier MRT original de l'éditeur |
| `donnees_astro/contenu/07_amas_groupes_xcop/xcop_eckert19.csv` | X-COP — Eckert et al. 2019, A&A 621, A40, table 2 ; z, c₂₀₀, R₅₀₀, R₂₀₀ : Ettori et al. 2019, table 1 | colonnes de la table 2 d'Eckert et al. identiques à l'article (12 amas) ; les limites supérieures de α sont notées comme valeurs |
| `donnees_web/gastaldello07_table4.csv` | Gastaldello et al. 2007, ApJ 669, 158 (arXiv:astro-ph/0610134v4), tables 4 et 2 | 16 groupes identiques à l'article ; L_K de RGH 80 = somme des deux galaxies centrales (2,93 + 2,39) |
| `donnees_web/diteodoro23_tables.csv` | Di Teodoro et al. 2023, MNRAS 518, 6340 (arXiv:2207.02906), tables 1 et 3 | 15 galaxies identiques à l'article |
| `donnees_astro/dsph_847.csv` | Local Volume Database (Pace), `dwarf_mw.csv` ; Pace, Erkal & Li 2022, ApJ 940, 136, table 3 | identique à la base, sauf le rayon de Draco : 193 pc dans notre table, 220 pc dans la version actuelle de la base, qui l'a révisé depuis |
| `donnees_astro/isolees_855.csv` | Local Volume Database (Pace), `dwarf_local_field.csv` | 13 galaxies identiques à la base |
| `donnees_astro/dsph_822.csv` | Hayashi et al. 2020, ApJ 904, 45, tables 1–2 ; σ : Local Volume Database | σ remplacée le 3 déc. 2026 par les valeurs de la base (la saisie antérieure s'écartait de 0,4 à 0,9 km/s pour Draco, Ursa Minor, Leo II et Fornax) ; utilisée seulement par l'étude 841, sans résultat dans l'article |
| `donnees_astro/contenu/07_amas_groupes_xcop/auteur_*.csv` | Tables préparées par l'auteur à partir des publications citées | à documenter |

Local Volume Database : https://github.com/apace7/local_volume_database (commit 8f4f4b4, 1er décembre 2026).

## Planck 2018 (PR3) — dossier 931
Non copiés dans le dépôt (redistribution réservée à l'ESA/IRSA) ; à télécharger sur https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/ :
`COM_PowerSpect_CMB-TT-binned_R3.01.txt`, `COM_PowerSpect_CMB-TE-binned_R3.02.txt`, `COM_PowerSpect_CMB-EE-binned_R3.02.txt`,
`COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt`. Le script E attend ces noms sans le préfixe `COM_`.
