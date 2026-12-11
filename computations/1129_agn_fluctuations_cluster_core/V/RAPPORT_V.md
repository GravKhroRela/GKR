# RAPPORT V — Dossier 1129 : la charge figée secouée par la rétroaction des trous noirs centraux

Vérificateur indépendant V, 11 déc. 2026. Je n'ai rien lu dans E/. J'ai suivi PROTOCOLE.md. Comme contexte, j'ai lu 1127/BILAN.md et la structure de 1127/V/model.py. Tout le code de V/ a été réécrit (python3 -I, numpy/scipy).

## Verdict

| Critère | Résultat | Verdict |
|---|---|---|
| C1 (énergie ≥ 10× le besoin) | E_AGN / ΔE(r_c = 14 kpc) = 7 à 4 400 (1e15) et 10 à 6 100 (4e14) | **OUI** sur le budget brut (NON seulement dans le coin 1e44 erg/s × 1 Gyr). Le couplage est cependant inefficace (voir §1.3). |
| C2 (β) | β = 1,01–1,02 dans les 12 jeux de la grille ; Δβ vs témoin entre −0,008 et +0,001 | **NON** (|β − 0,50| ≈ 0,52 ; 0/12 jeux passent) |
| C3 (r_core) | l'ajustement cNFW tombe sur la borne inférieure (r_core < 0,3 kpc, soit log r_core < −0,5) dans 12/12 jeux | **NON** (0/12) |
| C4 (γ_tot) | 1,31–1,33 (1e15) ; 1,39–1,42 (4e14) ; le témoin donne la même chose à ≤ 0,03 près | PARTIEL pour 1e15 (6/12, |Δ| = 0,15–0,17), NON pour 4e14 ; aucun jeu à OUI. Ce PARTIEL vient de la BCG, pas de la rétroaction. |
| **Verdict (le pire de C2–C4 au meilleur jeu)** | | **NON**. Les témoins gardent leur cuspide (β_témoin = 1,016–1,021 ; NFW exact = 1,000), le verdict n'est donc pas suspendu. |

Aux masses de gaz du protocole (1e10–1e11 M☉) et en 30 cycles, les fluctuations de potentiel n'entament la cuspide que sous ~3 kpc : M(<2 kpc) baisse de 10–25 %, M(<5 kpc) de 3–11 %, et presque rien n'arrive au-delà de 10 kpc. Il faut sortir de la plage, à M_g = 1e12 M☉, soit environ 10 fois la masse maximale de gaz froid, pour obtenir r_core ≈ 6 kpc et β ≈ 0,83. Même là, le cœur de 14 kpc n'est pas atteint.

---

## 0. Modèle (commun à l'analyse et aux calculs)
- Cosmologie h = 0,7, Ωm = 0,3, z = 0,25 ; c200 selon Dutton & Macciò 2014.
  - M200 = 1e15 : c = 3,93, r200 = 1897 kpc, r_s = 483 kpc, plage 0,003–0,03 r200 = 5,7–56,9 kpc.
  - M200 = 4e14 : c = 4,28, r200 = 1398 kpc, r_s = 326 kpc, plage 4,2–41,9 kpc.
- Charge = 0,844 NFW. BCG Hernquist statique, M_* = 1e12, R_e = 30 kpc (a = R_e/1,8153). Gaz Hernquist, a_g = 5 kpc.
- Masses enclos à r = 5 / 14 kpc (1e15) :
  - charge 5,6e10 / 4,3e11 ; BCG 5,4e10 / 2,1e11 ; gaz 1e11 : 2,5e10 / 5,4e10.
  - Le gaz déplacé vaut donc au plus 23 % de la masse enclose à 5 kpc et 8,5 % à 14 kpc. Dans les naines de Pontzen & Governato, ce rapport est de l'ordre de 1.
- Le reste des baryons (ICM hors du gaz central) est omis de la dynamique, comme dans 1127 où il ne changeait aucun verdict.

## 1. Analyse (a1129.py → out_analytic.txt ; a2_1129.py → out_analytic2.txt)

### 1.1 Énergie nécessaire
Je compare deux états de la charge en équilibre de Jeans isotrope, BCG statique :
- la cuspide NFW ;
- un cœur de forme Read+16 n = 1, M(r) = M_NFW(r) tanh(r/r_c), de même masse à l'extérieur.

L'énergie comptée est E = K + W_self + W_BCG.

| r_c | ΔE (1e15) | ΔE (4e14) |
|---|---|---|
| 10 kpc | 1,9e59 erg | 1,4e59 erg |
| 14 kpc | 4,3e59 erg | 3,1e59 erg |
| 20 kpc | 1,0e60 erg | 7,0e59 erg |

Sans la BCG (r_c = 14 kpc, 1e15), on trouve 2,2e59 erg : la BCG double le coût.

### 1.2 Énergie mécanique des trous noirs
P_cav × t = 3,2e60 erg (1e44 erg/s, 1 Gyr) à 1,9e63 erg (1e46 erg/s, 6 Gyr). Le rapport à ΔE(14) va de 7 à 4 400 pour 1e15 et de 10 à 6 100 pour 4e14. Pour ΔE(20), il va de 3 à 1 900. **C1 = OUI** sur le budget brut, sauf pour une puissance de 1e44 erg/s maintenue moins de ~2 Gyr.

### 1.3 Gain par cycle (raisonnement de Pontzen & Governato 2012, de mémoire)
Principe :
- Une expulsion soudaine élève l'énergie de chaque particule de δΦ(r), à l'endroit où elle se trouve.
- Le retour se fait soit (a) brusquement après mélange de phase, soit (b) adiabatiquement (J_r conservé).
- Le premier ordre s'annule en moyenne sur les phases. Le gain net est du second ordre, ∝ M_g².

J'ai calculé ce gain par moyennes orbitales exactes dans les potentiels figés, sur 24 phases pondérées en temps par orbite. Une première version, qui tirait les particules par leur position, avait un biais au premier ordre ; je l'ai corrigée en échantillonnant un ensemble fermé en énergie.

La loi M_g² est vérifiée : le gain est multiplié par 97 de 1e10 à 1e11.

| M_g | gain/cycle, toute la charge liée dans 500 kpc, (a) / (b) [erg], 1e15 | gain par orbite à r_E = 5 kpc, (a) / (b) [(km/s)²] |
|---|---|---|
| 1e10 | 1,9e56 / 9,5e55 | 21 / 10 |
| 5e10 | 4,2e57 / 2,1e57 | 505 / 259 |
| 1e11 | 1,7e58 / 8,6e57 | 1982 / 1037 |

Nombre de cycles nécessaires, selon deux estimations naïves (1e15, r_c = 14 kpc) :
- **bilan global** : N(b) ≈ 50 (M_g = 1e11), 200 (5e10), 4 500 (1e10) ;
- **par orbite** : il faut amener l'apocentre de 5 à 7,3 kpc pour reproduire le profil tanh, soit Δε ≈ 4,9e4 (km/s)². Cela donne N(a) / N(b) ≈ 25 / 47 (1e11), 88 / 173 (5e10), 2 000 / 4 000 (1e10).
- Les valeurs pour 4e14 sont à ~15 % près les mêmes.

Ces estimations sont optimistes, pour trois raisons :
- l'essentiel de l'énergie gagnée va aux orbites extérieures, plus massives ;
- chaque cycle produit surtout une marche aléatoire. Un contrôle en particules-test (t1129.py, runs/t_*.txt) donne une dispersion de ~7e3 (km/s)² par cycle autour d'une dérive moyenne de ~0,5–1e3, cohérente avec (a)/(b) ;
- l'autogravité de la charge n'est pas prise en compte.

Puisque l'efficacité se situe à la frontière (~30–50 cycles pour 1e11, au mieux), **la question reste ouverte et le calcul est nécessaire.**

### 1.4 Coût et plausibilité du cycle imposé
Le modèle fait disparaître le gaz instantanément, sans payer cette énergie. En réalité :
- Soulever 1e11 M☉ du centre jusqu'à 100 kpc coûte 1,2e60 erg par cycle, soit 3,6e61 erg sur 30 cycles : c'est dans le budget de 1e45 erg/s.
- Mais le vider en 1 Myr au-delà de quelques dizaines de kpc exige des vitesses de 2e4 à 1e5 km/s, soit une énergie cinétique de 1e62 à 2,5e63 erg par cycle. Cela dépasse le budget des trous noirs.
- De mémoire, sans vérification : les masses de gaz moléculaire des BCG à cœur froid sont de 1e9 à quelques 1e10 M☉ (Persée, A1835, A1795), et les masses soulevées par les cavités sont de 1e9–1e10 M☉, à quelques centaines de km/s.

La configuration du protocole est donc la plus favorable possible au mécanisme : impulsive, sphérique et cohérente.

## 2. Calculs (s1129.py ; mesures f1129.py → out_fits.txt)

### 2.1 Schéma numérique
- Code de coquilles sphériques autogravitantes, choisi par V. Chaque coquille se déplace dans son plan orbital en coordonnées cartésiennes 2D, ce qui évite la singularité L²/r³ des orbites radiales.
- Intégration leapfrog KDK, pas global dt = 0,25 Myr (test à 0,125 Myr).
- La gravité vaut g = G[M_coquilles(<r) + M_charge statique(r) + M_BCG(r) + M_gaz(r,t)]/r², avec une demi-masse propre.
- Échantillonnage : 2e4 coquilles tirées de la FD d'Eddington isotrope de la charge, dans le potentiel charge + BCG + gaz à M_g. J'ai vérifié que f > 0 et que ρ est reconstruite à 0,04 % près.
- Coquilles vivantes : les particules liées dans 150 kpc, soit 1,08e13 M☉ pour 1e15. La charge moins liée est un profil statique.
- Raffinement en masse m ∝ (r + 3 kpc) (3e7–1,7e9 M☉), ce qui donne ~50 coquilles effectives par instantané dans le bin à 3,2 kpc.
- Cycle : M_g → 0 en 1 Myr, retour linéaire en t_ret, période 0,3 Gyr, 30 cycles (9 Gyr), puis 0,3 Gyr de relaxation à M_g constant.
- La densité finale est empilée sur 12 instantanés de cette fenêtre.
- Ajustements sur 3–100 kpc, r_s fixé, résidus en log pondérés par le bruit de Poisson :
  - gNFW (β libre) ;
  - cNFW ρ ∝ 1/[(r_c/r_s + r/r_s)(1 + r/r_s)²].
- γ_tot = pente ajustée de ρ_charge + ρ_BCG + ρ_gaz(masse moyenne dans le temps) sur 0,003–0,03 r200.
- Le témoin est le même calcul, mêmes conditions initiales et même graine, avec un gaz constant.
- Coût : ~75 s par calcul.

### 2.2 Grille du protocole (30 cycles)

**M200 = 1e15**

| M_g | t_ret | β | Δβ vs témoin | log r_core | γ_tot | Δγ vs témoin | M(<2) / M(<3) / M(<5) / M(<10), rapportés au témoin |
|---|---|---|---|---|---|---|---|
| 1e10 | témoin | 1,019 | — | borne (r_core → 0) | 1,304 | — | — |
| 1e10 | 0,1 | 1,020 | +0,000 | borne | 1,307 | +0,002 | 0,99 / 0,98 / 0,99 / 1,01 |
| 1e10 | 0,3 | 1,020 | +0,001 | borne | 1,308 | +0,004 | 0,97 / 0,97 / 0,98 / 1,01 |
| 5e10 | témoin | 1,017 | — | borne | 1,317 | — | — |
| 5e10 | 0,1 | 1,017 | −0,001 | borne | 1,316 | −0,000 | 0,91 / 0,92 / 0,95 / 1,01 |
| 5e10 | 0,3 | 1,019 | +0,001 | borne | 1,311 | −0,006 | 0,93 / 1,00 / 0,99 / 1,00 |
| 1e11 | témoin | 1,018 | — | borne | 1,332 | — | — |
| 1e11 | 0,1 | 1,016 | −0,001 | borne | 1,327 | −0,005 | 0,81 / 0,88 / 0,95 / 0,98 |
| 1e11 | 0,3 | 1,018 | +0,001 | borne | 1,316 | −0,016 | 0,86 / 0,89 / 0,97 / 0,99 |

**M200 = 4e14**

| M_g | t_ret | β | Δβ | γ_tot | Δγ | M(<2)/M(<3)/M(<5)/M(<10), rapportés au témoin |
|---|---|---|---|---|---|---|
| 1e10 | 0,1 / 0,3 | 1,020 / 1,020 | −0,001 / −0,001 | 1,390 / 1,392 | −0,001 / −0,000 | 0,90/0,96/0,97/1,00 ; 0,99/1,00/1,00/1,00 |
| 5e10 | 0,1 / 0,3 | 1,016 / 1,016 | −0,005 / −0,004 | 1,403 / 1,393 | −0,008 / −0,018 | 0,98/0,95/0,96/0,98 ; 0,93/0,91/0,93/0,97 |
| 1e11 | 0,1 / 0,3 | 1,014 / 1,019 | −0,005 / +0,000 | 1,422 / 1,411 | −0,014 / −0,025 | 0,82/0,91/0,94/0,97 ; 0,76/0,81/0,89/0,97 |
| témoins | | 1,019–1,021 | | 1,392–1,436 | | |

- r_core : dans les 18 calculs, l'ajustement cNFW tombe sur la borne inférieure (r_core → 0). Avec la graine 12, le bruit donne 0,2–0,3 kpc. La pente locale 5–20 kpc reste entre 0,99 et 1,04.
- Références analytiques pour une charge NFW exacte : β = 1,000 ; γ_tot = 1,304 / 1,319 / 1,337 (1e15, M_g = 1e10 / 5e10 / 1e11) et 1,395 / 1,420 / 1,451 (4e14). Les témoins les reproduisent à ≤ 0,015 près.

### 2.3 Contrôles numériques et variantes hors grille

| Calcul | β | Δβ | log r_core | γ_tot | M(<2)/M(<5)/M(<10), rapportés au témoin |
|---|---|---|---|---|---|
| 1e15, 1e11, t_ret 0,1, dt = 0,125 Myr | 1,016 | −0,002 | borne | 1,327 | 0,86 / 0,95 / 0,98 (avec dt = 0,25 : 0,81 / 0,95 / 0,98) |
| idem, graine 12 (avec son propre témoin) | 0,990 (témoin 0,995) | −0,005 | −0,54 (témoin −0,70) | 1,300 | 0,85 / 0,99 / 0,97 |
| 1e15, 1e11, retour brusque après 0,15 Gyr sans gaz (cas PG12 (a), le plus favorable) | 1,012 | −0,006 | borne | 1,313 | 0,76 / 0,91 / 0,97 |
| 4e14, idem | 1,011 | −0,008 | borne | 1,404 | 0,74 / 0,89 / 0,96 |
| 1e15, **M_g = 3e11** (hors plage), t_ret 0,1 | 0,985 | −0,034 | −0,13 | 1,348 | 0,55 / 0,67 / 0,83 |
| 1e15, **M_g = 1e12** (hors plage), t_ret 0,1 | 0,828 | −0,187 | 0,79 (r_core = 6,1 kpc) | 1,406 | 0,29 / 0,41 / 0,52 |

- Le bruit entre graines vaut ~±0,02 sur β et ~±5 % sur M(<5) pour un instantané. Sur la masse empilée et rapportée au témoin, il descend à ~±3 %.
- La convergence en pas de temps est bonne : Δβ change de 0,001.
- L'effet croît bien comme M_g². Le déficit à 5 kpc vaut ~0,05 → 0,33 → 0,59 pour 1e11 → 3e11 → 1e12, ce qui confirme que le code répond aux fluctuations.
- Même à M_g = 1e12 (10 fois la borne observée) : β = 0,83 (|Δ| = 0,33, à la limite du PARTIEL), log r_core = 0,79 (|Δ| = 0,35, PARTIEL), γ_tot = 1,41 (NON).
- En extrapolant en M_g² × N, un cœur de ~6 kpc avec M_g = 1e11 demanderait ~3 000 cycles (~900 Gyr).

## 3. Lecture et réserves
1. **Mécanisme.** Il est bien purement gravitationnel et compatible avec λ = 0, mais il est inefficace dans les amas.
   - Le gaz central déplaçable (≤ 1e11 M☉ dans 5 kpc) ne pèse que 5–20 % de la masse enclose (charge + BCG) aux rayons qui comptent.
   - Le chauffage étant du second ordre, chaque cycle ne transfère que ~1e3 (km/s)² par unité de masse aux orbites internes, contre ~5e4 nécessaires.
   - La BCG statique, aussi massive que la charge à 5 kpc, creuse encore le puits.
2. **Les estimations analytiques sont optimistes** (≈ 25–50 cycles pour 1e11). Le calcul autogravitant donne un effet bien plus faible. Ce que je retiens est le calcul : le déficit reste confiné sous ~3–5 kpc.
3. **Non-autocohérence, qui joue en faveur du mécanisme sauf mention contraire :**
   - le gaz disparaît et réapparaît sans coût énergétique ni dynamique propre ;
   - la BCG est statique : si ses étoiles étaient secouées aussi, γ_tot baisserait un peu, mais pas β de la charge ;
   - la symétrie sphérique rend les fluctuations parfaitement cohérentes, alors que les cavités réelles sont bipolaires et non sphériques ;
   - l'ICM est omis ;
   - il n'y a pas de contraction adiabatique préalable. Dans 1127, elle raidissait la cuspide jusqu'à β ≈ 1,3, ce qui rendrait la tâche plus dure ;
   - la charge peu liée (ε < Ψ(150 kpc)) est statique. Elle est rapide et faiblement perturbée, donc l'effet est négligeable.
4. **Résolution.**
   - 2e4 coquilles, ~50 par instantané à 3 kpc. La masse au-dessous de 2 kpc est bruitée, mais les ajustements partent de 3 kpc.
   - Les témoins gardent leur cuspide sur 9 Gyr. Le biais de β est de +0,02 dû au raffinement et au bruit ; je le neutralise en comptant relativement au témoin.
5. **Plausibilité.** L'expulsion en 1 Myr de 1e10–1e11 M☉ hors des 5 kpc centraux exige 1e62–1e63 erg par cycle en énergie cinétique, plus que la production des trous noirs. Les sorties moléculaires observées (de mémoire) sont de ≲ 1e10 M☉ à quelques centaines de km/s. Le protocole est donc déjà très généreux.
6. **C4.** γ_tot ≈ 1,31 pour 1e15 avec la BCG générique (1e12, 30 kpc), à 0,15 de l'observation, avec ou sans rétroaction. Ce PARTIEL ne doit rien au mécanisme étudié.

## Fichiers
Tous dans /home/claude/gkr/dossier_1129/V/ :
- m1129.py : modèle, FD d'Eddington, orbites, ajustements ;
- a1129.py → out_analytic.txt ;
- a2_1129.py → out_analytic2.txt ;
- t1129.py → runs/t_adiab.txt, runs/t_imp.txt ;
- s1129.py : code de coquilles ;
- grid.sh, extra.sh (sa ligne « _imp » a été retirée de l'analyse : un retour en 1 Myr sans temps hors gaz n'est pas le cas PG12, et le calcul away0.15 le remplace) ;
- f1129.py → out_fits.txt (tous les calculs) et out_fits_grid.txt ;
- runs/*.npz.
