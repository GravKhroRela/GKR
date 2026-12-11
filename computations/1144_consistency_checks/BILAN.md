# Bilan 1144 — Vérifications courtes de cohérence (v26.2)

11 déc. 2026. E : E/ANALYTIQUE.md, e1144_sparc.py. V : V/RAPPORT_V.md (c_*, de_numbers, g_*). V n'a pas lu E.

| Point | Verdict | Correction pour l'article |
|---|---|---|
| C. SPARC | COHÉRENT | L'inventaire couvre la masse fantôme au dernier point pour les 175 galaxies (marge ≥ 2). Le chiffre « 169/175 » correspond au dernier point situé aussi avant la couche de K_u (V). RAR : biais −0,0116 et dispersion 0,1325 dex, inchangés. |
| D. Champ faible | À CORRIGER (mineur) | α1 = −(1,2–2,4)e-5, dans l'intervalle [−3,5 ; +3,3]e-5 de Shao & Wex 2012 (69 % de la borne à α = 6e-6) : écrire les chiffres plutôt que « très sous les bornes ». Charge locale de 0,04–0,07 M☉/pc³, plus de 2000 fois sous les bornes planétaires. Binaires larges : la prédiction est newtonienne, compatible avec Banik+24 et Cookson+26, contraire à Chae et Hernandez. |
| E. Fenêtre de α | COHÉRENT | La borne de non-percolation reste conservatrice. Elle est fragile vers z ≈ 1,5–3 avec un seuil de 5 ρ̄ (α ≳ 3,3–3,7e-6). |
| F. Fenêtre de m | À CORRIGER | Fenêtre 6e-3–1,2e-2 eV, sous tension avec 1117 vers le bas. Borne haute observationnelle : 3,4–4,5 eV (1136). Le 1,8 eV ne vient que de la construction. Corriger le résumé, le paragraphe « Condensat », le paragraphe « Galaxies » et la ligne 402. |
| G. Affleck–Dine | À CORRIGER (de fond) | n/s ne dépend pas de m pour l'opérateur d = 6, d'où M_UV ≈ 40–130 M_Pr dans la fenêtre : M_UV ≲ M_Pr est impossible. L'ordre suivant (|Ψ|¹²/M⁸, terme A en Ψ⁷) donne M_UV ≈ 0,5–1,2 M_Pr. Écrire n/s ; ρ_Ψ/ρ_rad ≈ 3,5–5e-13 à l'oscillation ; supposer absents |Ψ|⁶ et |Ψ|⁸ ; borne d'isocourbure à recalculer. |
