# 1137 — E : analyse et résultats

## Analytique (après coup ; la méthode l'imposait avant)
- Amas de 10¹⁵ M☉ : un corps de masse M qui descend de 100 à 5 kpc libère M × 9,8e5 (km/s)², soit 9,8e16 M☉ (km/s)² pour 1e11 M☉.
- Énergie de liaison de la charge : 3,3e16 sous 10 kpc, 8,5e16 sous 15 kpc, 1,7e17 sous 20 kpc. L'énergie est suffisante.
- Arrêt automatique : le frottement cesse quand le cœur est plat et que la masse de charge enfermée vaut celle du corps arrivé au centre.
  - Charge enfermée : 2,2e11 M☉ sous 10 kpc, 4,9e11 M☉ sous 15 kpc.
  - Avec 2 à 5e11 M☉ d'étoiles déposées au centre, on attend r_core ≈ 10–15 kpc.
- Différence avec 1129 : le corps qui chauffe descend lui-même jusqu'à 5–20 kpc et y dépose son énergie.
- Inconnue analytique : la masse qui survit à la marée jusqu'au centre.

## Méthode numérique (E/run1137.c, ic1137.py, ana1137.py, centre1137.py)
- **Charge vivante** : N = 1e5 particules tirées d'Eddington dans le potentiel charge NFW + graine. Seules les particules liées sous Φ(800 kpc) sont vivantes ; le reste est statique (fraction vivante 0,995 à 10 kpc). Les particules sont suréchantillonnées vers le centre.
- **Gravité** : monopôle de la charge vivante (3000 couches) plus composantes statiques centrées sur l'origine.
- **Satellites** : rigides (Hernquist stellaire + charge tabulée), tronqués au rayon de Jacobi de façon monotone. Forces deux à deux entre satellites et particules, ce qui donne le frottement par la charge vivante.
- **Matière arrachée** : déposée en couche statique (ρ ∝ r⁻² entre 0,8 R et 2 R). Un satellite dont le centre passe sous 1,5 kpc fusionne (dépôt Hernquist à son échelle).
- **Intégration** : saute-mouton, dt = 0,5 Myr, 5 Gyr. Centre fixe par défaut.
- **Corrections en cours de dossier, avant tout verdict :**
  - erreur de grille d'Eddington près du minimum du potentiel ;
  - formule de la charge des satellites (protocole corrigé : M_ch = r² q/G) ;
  - dépôt de la troncature initiale supprimé ;
  - dépôt orbital plutôt que central.

## Résultats (M200 = 1e15, M* = 1,5e12, R_e = 30 kpc sauf mention)
| Modèle | β (gNFW 3–100) | pente 5–20 | log r_core | γ_tot (BCG obs.) | fusions |
|---|---|---|---|---|---|
| Contrôle 5 Gyr | 0,98 | 1,00 | — | 1,40 | — |
| Référence (loi), tirage 7 | 0,70 | 0,53 | 0,80 | 1,14 | 1/13 |
| Référence, tirage 11 | 0,74 | 0,59 | 0,72 | 1,16 | 2/13 |
| Référence, tirage 23 | 0,75 | 0,57 | 0,69 | 1,16 | 1/13 |
| Référence, centre suivi (marche aléatoire de 22 kpc) | 0,84 | 0,72 | 0,38 | 1,26 | 2/13 |
| (a) satellites sans charge | 0,84 | 0,84 | 0,43 | 1,31 | 1/13 |
| (b) charge en pointe (NFW ×30) | 0,59 | 0,37 | 1,07 | 1,04 | 3/13 |
| f_ex = 0,9 | 0,90 | 0,77 | −0,05 | 1,21 | 1/13 |
| M200 = 0,4e15 (M* 0,7e12, R_e 20) | 0,87 | 0,96 | 0,34 | 1,36 | 1/13 |
| **Observé (Newman+13)** | **0,50 ± 0,10** | | **1,14** | **1,16 ± 0,05** | |

- **Contrôle de décentrage** (profil de la charge vivante autour du vrai centre de densité, à centre fixe) : décalage de 2,5 à 3,2 kpc ; les pentes à 5–20 kpc valent 0,24 / −0,01 / 0,25, aussi plates qu'autour de l'origine. Pas d'artefact.
- **Centre suivi** : l'algorithme de recentrage dérive à lui seul d'environ 10 kpc/Gyr dans le contrôle, d'où une marche de 22 kpc ici. Le résultat (β 0,84) est donc moins fiable, mais garde le même sens.

## Verdicts E (cas de référence, trois tirages)
- **C1 : PARTIEL.** β = 0,73 ± 0,03, soit un écart de 0,23 (≤ 0,34). La pente locale à 5–20 kpc vaut 0,56 ± 0,03, compatible avec 0,50 ± 0,10. Avec le centre suivi, β = 0,84 (NON au bord).
- **C2 : OUI.** γ_tot = 1,15 ± 0,01 contre 1,16 ± 0,05. Avec le centre suivi : 1,26 (PARTIEL).
- **C3 : OUI.** La masse accrétée est f_ex M*. 1 à 3 satellites fusionnent ; les autres sont arrachés et déposés. Contrôle stable (Δβ = 0,02).
- **C4.** La loi aide par rapport aux satellites sans charge : β 0,73 contre 0,84. Une charge en pointe ferait plus (0,59), mais ce n'est pas ce que prédit la GKR pour un membre polarisable.
- **Dépendances** :
  - amas plus léger : effet plus faible (0,87) ;
  - f_ex = 0,9 : effet plus faible (0,90). La graine in situ y est plus petite et plus compacte, et les satellites ont d'autres orbites ; une seule fusion.
  - L'effet dépend des quelques corps qui arrivent au centre : c'est un processus de petits nombres.

## Sensibilité au dépôt de la matière arrachée (test fait après le rapport de V)
Même référence (tirage 7), avec la matière arrachée déposée en ρ ∝ r⁻² de 0 à 2R au lieu de 0,8R–2R :
- β = 1,34 ; pente 5–20 kpc = 1,45 ; γ_tot = 1,54 ;
- charge vivante sous 10 kpc : 2,4e11 M☉, contre 7e10 avec la couche extérieure.

Le résultat de E dépend donc entièrement de cette prescription (β de 0,73 à 1,34). Les deux prescriptions statiques sont arbitraires. Celle de V (matière réémise en particules qui suivent leurs orbites) est la seule physique, et son β = 0,87 se situe entre les deux. **Le 0,73 de E vient d'une prescription favorable : je le retire au profit de V.**
