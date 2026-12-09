# 1103 — Fixer K_u avec des profils de charge mesurés

Écrit avant tout calcul, le 9 décembre 2026. Demande de l'auteur : « tu fixes K_u proprement, tu rédiges ce qu'il faut dans l'article, puis tu t'occupes des lentilles faibles et du Grand Nuage. En toute autonomie. »

## Pourquoi
En 1102, E et V trouvaient des K_u différents d'un facteur 3,7 (9,5e12 contre 2,6e12 M⊙(km/s)²/kpc), et 90 % contre 99 % des galaxies SPARC polarisées. L'écart venait de la normalisation des profils de charge des naines, tirés de σ seul. On le lève ici avec des profils mesurés.

## Données
Read, Walker & Steger 2019, table 1 (`data/astro/read2019_table1.csv`), qui donne pour 8 sphéroïdes et 8 irrégulières :
- ρ(150 pc) et la pente logarithmique γ(150 pc) ;
- M200 avant la chute ;
- R_1/2.
La charge est identifiée à la masse sombre qu'ils infèrent. C'est vrai dans les deux phases, puisque la charge porte la masse fantôme.
SPARC Q1–2 : charge tirée de V_obs² − V_bar², comme en 1102 (E/e1102_lib.py).

## Modèle
- Profil ρ = ρ_s x^(−g) (1+x)^(g−3), avec x = r/r_s et g = −γ(150 pc). On ajuste (ρ_s, r_s) pour reproduire ρ(150 pc) et M200 (r200 à 200 ρ_crit, h = 0,674).
- **Sphéroïdes** : bord au rayon de Jacobi à leur péricentre (Pace et al. 2022, `dsph_847.csv`), dans un hôte isotherme à V_h = 200 km/s : R_J³ = G M(R_J) r_p²/(2V_h²). Variantes V_h = 180 et 220 km/s.
- **Irrégulières** : isolées, bord là où ρ = 12,55 ρ̄_c.
- Énergie (1102), avec la pénalité relaxée de l'article : e(λ) = λ(𝒰1 + B_q − ρσ*²) − B_qλ² + Dλ/(1+λ), et u = 0 au bord.
- K_sp = seuil d'instabilité de u = 0. D'après V (1102), le seuil global est confondu avec lui.

## Questions
- Q1. K_sp de chaque objet. Fenêtre ]max K_sp(sphéroïdes tronqués) ; quantile 5 % de K_sp(irrégulières + SPARC)[.
- Q2. K_u retenu = centre géométrique de la fenêtre, si elle existe. Il est donné aussi en J/m et en V_∞ = √(K_u/K1), K1 = πσ*²/2G. On vérifie à cette valeur :
  - λ des sphéroïdes : il doit rester nul ;
  - les irrégulières : λ ≥ 0,9 à R_1/2 ;
  - SPARC : λ ≥ 0,9 sur au moins 90 % des rayons, pour au moins 95 % des galaxies.
- Q3. Robustesse :
  - erreurs sur ρ150 et M200 (Monte Carlo, 2000 tirages) : probabilité que la fenêtre existe ;
  - variantes V_h ;
  - pente libre ou NFW (g = 1).
- Q4. Avant la chute, sans troncature et avec M200 : un sphéroïde aurait-il été polarisé ? (Information sur l'histoire, sans critère.)

## Critères
- OUI : la fenêtre existe avec P > 0,9 au Monte Carlo, et les trois vérifications de Q2 passent.
- PARTIEL : la fenêtre existe sur les valeurs centrales mais avec P entre 0,5 et 0,9, ou bien SPARC est entre 90 et 95 %.
- NON : pas de fenêtre sur les valeurs centrales.
