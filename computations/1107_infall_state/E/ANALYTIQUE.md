# 1107 — E : analyse

Cellule de calcul, sortie e1107_infall.csv. Planck 2018 (h = 0,674, Ωm = 0,315). Concentration de Dutton–Macciò 2014 avec dépendance en z. Seuils : coexistence = 12,55 E(z)²/(1+z)³ ρ̄_c(z), ce qui redonne 4,99 à z = 1 et 3,95 à grand z ; pénalité D(z) = D0 E(z)². K_u = 6,1e12.

## Q1 — État à la chute (M200 d'avant la chute de Read et al. ; z_chute tiré de t_trunc)
| | z_chute | V_max | K_sp (1e12) | polarisé ? |
|---|---|---|---|---|
| UMi | 4,3 | 35,8 | 12,8 | oui |
| Draco | 3,1 | 27,8 | 8,1 | oui |
| Sculptor | 3,2 | 41,2 | 17,4 | oui |
| Sextans | 2,0 | 26,2 | 7,5 | oui |
| Leo I | 0,26 | 32,2 | 12,2 | oui |
| Leo II | 0,67 | 21,9 | 5,6 | non |
| Carina | 0,23 | 17,7 | 3,7 | non |
| Fornax | 0,13 | 49,2 | 28,0 | oui |
| Grand Nuage | ~0,1–0,3 | 87 | 82 | oui |
**6 survivants sur 8 étaient polarisés à leur chute** avec le K_u de la v26. Si « polarisé ⇒ avalé » était vrai, ils auraient disparu. Le critère (i) échoue, sauf si K_u est ~3 fois plus grand, ce qui est exclu par les lentilles (1104).

## Q2 — Coupure prédite
V_max* = 23,0 / 23,1 / 25,6 / 27,5 km/s à z = 0 / 1 / 3 / 6, soit M200* ≈ 0,9–1,8e9 M⊙. **Elle tombe dans la zone de « trop gros pour échouer »** (sous-halos à V_max ≳ 25–30 km/s). Le critère (iii) passe.

## Q3 — Sort d'une naine polarisée qui entre (D, sous la lecture littérale)
- **Coût conjoint** : les rotors partagés ont une énergie qui dépend de |X| = |λ_s P_s + λ_h P_h|. Elle est convexe dans la répartition des rotors à Λ fixé (V, 1106).
- Pour une fonction convexe f sur [0, 1] avec f(1) > f(0), la dérivée intérieure en 1 est ≥ f(1) − f(0) > 0. **Le sommet le plus haut (satellite polarisé) n'est donc jamais un minimum local** le long de l'échange des rotors.
- Les termes de gradient (creux de u_h, bosse de u_s) sont quadratiques en l'amplitude de l'échange : ils décroissent aussi quand on va vers l'état poussière. **Pas de barrière : l'état « satellite polarisé dans l'hôte » est instable.**
- **Échelle de temps** : u a un terme cinétique relativiste dans ℒ_u. Sa relaxation est très rapide (bien moins d'un Myr à l'échelle du kpc). Elle est bien plus rapide que la fusion des fluides par collisions (3–100 Myr après interpénétration, 1101), qui exige en plus que la charge de l'hôte pénètre le satellite.
- **Issue** : la naine polarisée se dépolarise dès que la paroi de l'hôte l'atteint. Sa charge, froide et privée de soutien, s'effondre en un temps de chute libre (~0,1–1 Gyr), puis survit comme une poussière liée.
- **Elle n'est pas avalée.** Avec le coût séparable (non littéral), les deux sommets peuvent être localement stables, et un piège existerait. C'est la seule voie vers l'hypothèse de l'auteur.

## Q4 — Grand Nuage
Polarisé à son entrée (K_sp = 8,2e13 ≫ K_u). Par Q3, il devient poussière en entrant dans le domaine de la Voie lactée, après l'effondrement de sa charge froide. Il n'est pas avalé, ce qui est favorable au réflexe s'il garde son halo hérité.

## Verdict E
**NON pour l'hypothèse « polarisé ⇒ avalé » telle quelle** (critères i et ii échouent ; iii passe).
- La coupure de polarisation tombe bien à 23–28 km/s.
- Mais une naine polarisée qui entre se dépolarise au lieu d'être avalée, et la plupart des survivants étaient polarisés à leur chute.
- L'explication de « trop gros pour échouer » demanderait un piège (coût séparable) et un K_u plus grand.
- Pistes restantes : l'effondrement de la charge froide à l'entrée (Q3c), qui rend la naine plus compacte et peut changer son V_max observé ; ou un avalement par frottement dynamique, qui reste à chiffrer.
