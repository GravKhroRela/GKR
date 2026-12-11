# Dossier 1129 — Cœur des amas : la charge figée secouée par la rétroaction des trous noirs centraux

Écrit le 11 déc. 2026, avant tout calcul. E = Claude (E/), V = vérificateur indépendant (V/, ne lit jamais E/). Seul juge : les observations.

## Pourquoi
1127 a calculé le cœur figé (poussière froide sans collisions + BCG) avec la seule contraction adiabatique, sans rétroaction des trous noirs centraux. Les galaxies centrales d'amas portent les trous noirs les plus massifs connus (1e9–4e10 M☉), et l'on observe des cavités X creusées par leurs jets (Persée, 40 amas à z < 0,3, NGC 4889 dans Coma). Les cycles d'expulsion et de retombée du gaz font trembler le potentiel. C'est un mécanisme purement gravitationnel, qui agit sur toute matière sans collisions, donc sur la charge figée (λ = 0) sans terme nouveau ni atteinte au principe d'équivalence.

## Analyse d'abord (E et V, chacun de son côté)
1. **Bilan d'énergie.** Énergie nécessaire pour transformer la cuspide de la charge en un cœur de r_c ≈ 10–20 kpc (différence d'énergie de liaison à masse égale), comparée à l'énergie mécanique des trous noirs centraux (puissance de cavité 1e44–1e46 erg/s sur quelques Gyr).
2. **Efficacité du couplage.** Le transfert à la charge passe par les fluctuations du potentiel. Il dépend du rapport ΔM_gaz/M_tot(<r) déplacé au centre et de la soudaineté des cycles (impulsif ou adiabatique). Estimation analytique du gain d'énergie par cycle et du nombre de cycles nécessaires.
3. Si l'analyse laisse la question ouverte (efficacité), un calcul de coquilles sphériques autogravitantes est justifié (charge + BCG statique + gaz central variable).

## Modèle numérique (si nécessaire)
- Amas M200 = 1e15 M☉ (référence ; 0,4e15 en variante), NFW de Dutton & Macciò à z = 0,25, charge = 0,844 NFW, échantillonnée à l'équilibre isotrope.
- BCG statique Hernquist M_* = 1e12, R_e = 30 kpc. Gaz central variable (Hernquist, a_g = 5 kpc) de masse M_g ∈ {1e10 ; 5e10 ; 1e11} M☉.
- Cycle : expulsion soudaine (M_g → 0 en 1 Myr), retour en t_ret ∈ {0,1 ; 0,3} Gyr, période 0,3 Gyr, 20 à 30 cycles (6–9 Gyr).
- Témoin : même calcul sans cycles. Les grandeurs sont mesurées relativement au témoin.
- Plages de paramètres fixées ici : masses de gaz froid et en refroidissement au centre des amas à cœur froid (1e10–1e11 M☉), durées des cycles des cavités X (1e7–1e8 ans pour la remontée, 1e8 ans entre épisodes).

## Observations (Newman+13a,b)
γ_tot = 1,16 ± 0,05 +0,05/−0,07 (0,003–0,03 r200) ; composante sombre β = 0,50 ± 0,10 +0,14/−0,13 ; log r_core = 1,14 ± 0,13 +0,14/−0,22.

## Critères (fixés)
- C1 (énergie) : l'énergie mécanique disponible dépasse-t-elle d'un facteur ≥ 10 l'énergie nécessaire ? (OUI / NON).
- C2 (β) : |β − 0,50| ≤ 0,17 OUI ; ≤ 0,34 PARTIEL ; sinon NON, pour au moins un jeu de paramètres dans les plages observées.
- C3 (r_core) : |log r_core − 1,14| ≤ 0,22 OUI ; ≤ 0,44 PARTIEL ; sinon NON.
- C4 (γ_tot) : |γ_tot − 1,16| ≤ 0,09 OUI ; ≤ 0,18 PARTIEL ; sinon NON.
- Verdict : le plus défavorable de C2–C4 au meilleur jeu de paramètres, en indiquant la fraction des jeux qui passent. Le calcul témoin doit garder sa cuspide (sinon, artefact numérique : le verdict est suspendu).
