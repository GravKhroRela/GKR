# 931 — Cosmologie linéaire dans CLASS

1. Récupérer CLASS v3.4.4 (`git clone https://github.com/lesgourg/class_public`, commit 3ad9caf), le copier, puis `python E/patch_lvdm.py <copie>` et `make class` dans la copie.
2. Étape A (validation ΛCDM) : lancer la copie non modifiée sur `base_2018_plikHM_TTTEEE_lowl_lowE_lensing.ini` et comparer au spectre théorique de Planck 2018 (fichiers PR3 sur le miroir IRSA, voir `donnees/SOURCES.md`).
3. Étape B : `python E/e_931_runs.py <binaire modifié> <ini de l'étape A> <répertoire des fichiers Planck> <répertoire de travail>`.
4. Contrôle : `python V/v_931b.py` (indépendant de CLASS).
