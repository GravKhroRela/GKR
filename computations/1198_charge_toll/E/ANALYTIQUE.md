# 1198 — E : un péage de la charge à la paroi peut-il diluer l'excès ?

17 décembre 2026. Code : e1198.py ; sorties des cellules ci-dessous. Unités kpc, km/s, M☉ ; champs en a0.

## Q1 — Le moteur de phase [D]
Énergie de phase par unité de volume : Δ = −G_ouv a0²/4πG + ρ_c δμ − ε_v + Π (ouverture si Δ < 0). Péage : δμ > 0.
- **(a) Constante par masse de charge.** Avec la chute libre stricte, c'est le seul terme propre à la charge (1195). Un seul δμ net par phase : il ne peut pas être à la fois un gain (moteur, chaleur latente v26) et un péage. Un péage supprime le moteur de la v26.
- **(b) Gain des rotors G_ouv.** Nul là où h ≥ p (1197) : il n'ouvre jamais une région en excès. Le péage n'y agit donc pas.
- **(c) Gain par unité de volume ε_v (porte nouvelle).** Fond fermé : ε_v < Π_naissance + ρ̄_c δμ. Région en excès ouverte (au mieux, seuil de retour) : ε_v > ρ_c δμ + Π_retour. D'où δμ < (25,1 − 6,3) ρ̄_c σ*²/(ρ_c − ρ̄_c) : un péage d'autant plus petit que la région est dense.
- **(d, Q1bis) Moteur dépendant du champ total g = b + h.** Permis par la chute libre stricte (énergie fonction de ρ_b + ρ_c, à une constante par masse près). Une fonction f(g) nulle en g = 0 garde le fond fermé et peut ouvrir les régions de fort champ avec un péage sensible (échelle naturelle a0²/4πG ≈ 1e5 ρ̄_c σ*²). **Le moteur n'est donc pas l'obstacle décisif** : voir Q2bis.

## Q2 — Ce que vaut le péage avec le moteur (c) [Ca]
Le péage est une seule constante ; il est borné par la région la plus dense qu'il faut garder ouverte. À 0,1 R500 : √δμ_max ≈ 3,6–4,4 km/s pour M200 = 1e10–6e12. Dilution d'une charge thermalisée, exp(−δμ/σ²) :

| M200 | h/p à 0,1 R500 / R500 | dilution à 0,1 R500 | demandée (p/h) |
|---|---|---|---|
| 1e10 | 5,52 / 3,79 | 0,978 | 0,18 |
| 3e10 | 2,87 / 2,13 | 0,988 | 0,35 |
| 1e11 | 1,47 / 1,17 | 0,994 | 0,68 |
| 1e12 | 1,05 / 0,93 | 0,999 | 0,96 |
| 3,2e12 | 1,50 / 1,48 | 0,999 | 0,67 |
| 6e12 | 1,78 / 0,93 | 0,999 | 0,56 |

Même à R500, avec le péage local maximal (√δμ ≈ 54–61 km/s), la dilution ne suffit que dans les naines. **Avec le moteur (c), le péage est sans effet.** Condensat avec contact (κ = 0,1 kpc²) : Δρ/ρ ≈ 0,8–1,7 à 0,1 R500 : le condensat serait vidé presque entièrement, au tout ou rien ; mais le contact est un terme propre à la charge, non linéaire, que la chute libre stricte exclut (1195).

## Q2bis — Charge sans collisions [D, Ca]
- **[D]** Une constante ajoutée au potentiel dans tout le domaine n'exerce aucune force à l'intérieur. Une orbite qui reste dans le domaine n'est pas touchée. Seules les orbites qui atteignent la paroi changent : en sortant, elles gagnent δμ d'énergie cinétique ; en rentrant, elles la perdent. Avec une paroi immobile, le mouvement reste conservatif : le péage ne retire de la charge qu'à travers ces orbites, quel que soit son montant.
- **[Ca]** Borne haute : fraction de la charge à r < R dont l'énergie permet d'atteindre la paroi (E ≥ Φ(R_w), distribution d'Eddington isotrope de la charge NFW dans le potentiel total ; normalisation contrôlée à 0,95) :

| M200 | paroi | fraction atteignable < 0,1 R500 | demandée | < R500 | demandée |
|---|---|---|---|---|---|
| 1e11 | R500 / R200 / 2,4 R200 | 0,008 / 0,003 / 0,000 | 0,32 | 0,33 / 0,16 / 0,02 | 0,14 |
| 1e12 | idem | 0,011 / 0,004 / 0,000 | 0,04 | 0,36 / 0,17 / 0,02 | 0,00 |
| 3,2e12 | idem | 0,012 / 0,005 / 0,001 | 0,33 | 0,37 / 0,17 / 0,02 | 0,33 |

- **Aucune paroi ne peut retirer plus de ~1 % de la charge des cœurs**, contre 4 à 33 % demandés. Avec la paroi de 1197 (~2,4 R200), même sous R500 c'est ≤ 2 %. Une paroi à R500 atteindrait à peine la fraction demandée sous R500, mais laisserait fermé tout l'extérieur (pas de loi au-delà de R500, contre les lentilles).

## Q3 — Entrée et paroi [D]
- La charge qui entre monte la marche : v_n² → v_n² − 2δμ ; elle est réfléchie si v_n² < 2δμ. **Le péage refroidit la charge entrante et renvoie la lente**, à l'inverse de la marche v26 qui la chauffe (1071).
- La force −δμ ∇λ dans la couche pointe de la phase polarisée vers l'extérieur : elle pousse la charge hors du domaine. La contribution du péage à la pression de bord est de signe opposé à celle de la chaleur latente (1114) : elle ne comprime plus le domaine. L'équilibre de la paroi n'est pas calculé [O].

## Q4 — Où va la charge chassée (moteur b) [D]
Avec le moteur (b), seules les coquilles en déficit (h < p) sont ouvertes. Le cœur en excès est fermé, donc plus bas de δμ. Une orbite qui passe de la coquille au cœur y gagne δμ d'énergie cinétique. À distribution donnée, la densité est plus forte là où le potentiel effectif est plus bas : **le péage déplace la charge mobile vers le cœur fermé, c'est-à-dire qu'il aggrave l'excès central** (charge thermalisée : saut exp(+δμ/σ²) vers le cœur).

## Verdict E
- **C1 : NON [D, Ca].** Avec la chute libre stricte, la charge est sans collisions. Un péage constant n'agit que sur les orbites qui atteignent la paroi, soit ≤ 1 % de la charge des cœurs et ≤ 2 % sous R500 pour une paroi à 2,4 R200, quel que soit le moteur ou le montant du péage. Il ne peut pas diluer l'excès des galaxies et des elliptiques. La seule voie où il agirait est une charge thermalisée ou un condensat avec contact, ce que la chute libre stricte exclut.
- **C2** : l'entrée refroidit (inverse du v26), la force de bord pousse vers l'extérieur ; l'équilibre de paroi n'est pas calculé.
- **C3 : OUI, aggrave** (moteur b) : la charge chassée des coquilles ouvertes descend dans le cœur fermé.
- Pas de test observationnel (C1 NON).

## Ce que le dossier ne doit pas affirmer
1. Que le péage est exclu pour une charge collisionnelle (il viderait alors un condensat presque entièrement) : le résultat vaut pour une charge sans collisions.
2. Que le moteur est l'obstacle : un moteur fonction du champ total est permis ; l'obstacle est l'absence de force à l'intérieur.
3. Que la borne d'Eddington est exacte : elle ignore le moment cinétique (borne haute) et suppose l'isotropie.
4. Que l'équilibre de la paroi avec péage est établi.
