# Data sources

Copies of the public data used by the computations. Please cite the original publications.

The tables that are not original files were checked again against their source on 3 December 2026. The “Check” column gives the result.

| File | Source | Check |
|---|---|---|
| `sparc/SPARC_Lelli2016c.mrt`, `sparc/rotmod/*` | SPARC — Lelli, McGaugh & Schombert 2016, AJ 152, 157 | original files of the SPARC database |
| `astro/content/06_lensing_brouwer_mistele/brouwer/` | KiDS-1000 lensing RAR — Brouwer et al. 2021, A&A 650, A113 | files released with the paper |
| `web/mistele24_table1_mrt.txt` | Mistele, McGaugh, Lelli, Schombert & Li 2024, ApJL, table 1 | original MRT file from the publisher |
| `astro/content/07_clusters_groups_xcop/xcop_eckert19.csv` | X-COP — Eckert et al. 2019, A&A 621, A40, table 2; z, c₂₀₀, R₅₀₀, R₂₀₀: Ettori et al. 2019, table 1 | columns of table 2 of Eckert et al. identical to the paper (12 clusters); upper limits on α are entered as values |
| `web/gastaldello07_table4.csv` | Gastaldello et al. 2007, ApJ 669, 158 (arXiv:astro-ph/0610134v4), tables 4 and 2 | 16 groups identical to the paper; L_K of RGH 80 = sum of the two central galaxies (2.93 + 2.39) |
| `web/diteodoro23_tables.csv` | Di Teodoro et al. 2023, MNRAS 518, 6340 (arXiv:2207.02906), tables 1 and 3 | 15 galaxies identical to the paper |
| `astro/dsph_847.csv` | Local Volume Database (Pace), `dwarf_mw.csv`; Pace, Erkal & Li 2022, ApJ 940, 136, table 3 | identical to the database, except for the radius of Draco: 193 pc in our table, 220 pc in the current version of the database, which has revised it since |
| `astro/isolated_855.csv` | Local Volume Database (Pace), `dwarf_local_field.csv` | 13 galaxies identical to the database |
| `astro/dsph_822.csv` | Hayashi et al. 2020, ApJ 904, 45, tables 1–2; σ: Local Volume Database | σ replaced on 3 Dec. 2026 by the database values (the earlier entry differed by 0.4 to 0.9 km/s for Draco, Ursa Minor, Leo II and Fornax); used only by study 841, which has no result in the paper |
| `astro/content/07_clusters_groups_xcop/author_*.csv` | Tables prepared by the author from the cited publications | to be documented |

Local Volume Database: https://github.com/apace7/local_volume_database (commit 8f4f4b4, 1 December 2026).

## Planck 2018 (PR3) — study 931
Not copied into the repository (redistribution reserved to ESA/IRSA); download them from https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/ :
`COM_PowerSpect_CMB-TT-binned_R3.01.txt`, `COM_PowerSpect_CMB-TE-binned_R3.02.txt`, `COM_PowerSpect_CMB-EE-binned_R3.02.txt`,
`COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt`. Script E expects these names without the `COM_` prefix.
