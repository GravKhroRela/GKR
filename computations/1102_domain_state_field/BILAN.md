# 1102 — BILAN : satellites non polarisés par u propre au domaine et raideur K_u

**Verdict : PARTIEL, prometteur.** E : PARTIEL. V : OUI au sens strict des critères, PARTIEL en lecture physique. Proposition non intégrée à l'article : elle demande trois postulats, à décider par l'auteur.

## Ce qui est démontré (D, E et V d'accord)
- Avec u = 0 au bord du domaine, l'instabilité de la phase non polarisée dans un halo isotherme est **indépendante de l'échelle** (inégalité de Hardy) : V > V_th = (2GK_u/πσ*²)^{1/2}.
- Avec un cœur r_c et un bord R, le seuil monte comme V_th² ≈ V_∞²[1 + 4π²/(ln(R/r_c) + 1,4)²] (V).
- La sélection lit donc la vitesse V et ln(R/r_c). Un satellite tronqué par les marées (R/r_c ≈ 7–18) demande ~1,5 fois plus de V qu'une naine isolée bornée par sa paroi : **c'est l'ingrédient d'environnement**.
- La bifurcation est surcritique (V) : seuils global et spontané confondus à < 1 %, et pas d'hystérésis à la troncature. Un Draco polarisé avant sa chute retombe à u ≈ 0 une fois tronqué. La réserve « métastabilité » d'E venait d'un minimum local numérique ; elle est levée par V.

## Tri (Ca)
| | E | V |
|---|---|---|
| K_u retenu | 9,5e12 M⊙(km/s)²/kpc | 2,6e12 |
| Sphéroïdes non polarisés | 8/8 | 8/8 |
| Isolées dans leur classe (855) | 12/13 (Phoenix) | 12/13 (Phoenix) ; ≥ 10/13 sur une fenêtre ; 9/13 en lecture stricte |
| SPARC λ ≥ 0,9 sur ≥ 90 % des rayons | 90,2 % | 98,8 % (98,3 % en Q1–3) |

L'écart sur K_u et sur SPARC vient de la normalisation du profil de charge des naines :
- E ajuste la masse de Wolf dans r_1/2 avec un cœur r_c = r_h, d'où un V asymptotique ≈ 1,8 √3 σ ;
- V prend V_∞² = 3σ².
Le tri des naines entre elles n'en dépend pas (même convention des deux côtés), mais la place des galaxies SPARC, elle, en dépend : **la fraction SPARC est entre 90 et 99 %**, à préciser avec des profils de charge de naines mieux contraints.

## Ce que cela coûte (E et V)
1. **Trois postulats (P), non dérivés de l'action v25 :**
   - un u par domaine ;
   - u = 0 au bord du domaine, avec un bord de satellite au rayon de Jacobi (la charge arrachée change de domaine) ;
   - un terme croisé de cohésion ∝ λ_s λ_h, sans quoi le contact satellite–hôte subsiste. Il faut aussi scinder P_c dans le potentiel commun.
   La condition u = 0 au bord porte tout le mécanisme : avec un bord libre, K_u ne joue plus.
2. **K_u passe de « régulateur P, non lu » à « constante calibrée A ».** Les couches de transition atteignent 0,2–0,4 R (V) : λ médian = 0,54 à 300 kpc pour V_f = 60–120 km/s. Le déficit des lentilles au-delà de 300 kpc s'aggrave pour les galaxies de faible masse, et la phrase de l'article « aucun observable chiffré ne lit K_u » deviendrait fausse.
3. **Grand Nuage : non résolu.** Son seuil est de 28–51 km/s ≫ V_th : il reste polarisé, et les problèmes de 1100–1101 restent entiers pour lui. Le rendre non polarisé ferait tomber SPARC à 83 %.

## Ce que cela règle (Q4)
- Un satellite non polarisé est une poussière à autogravité ordinaire : il tombe avec ses étoiles et se comporte comme un sous-halo tronqué par les marées. Plus de flottaison (1100), plus de rappel par les seuls baryons (1101).
- Sans contact croisé, il n'y a pas de décapage par collisions (1099). La réponse de la charge de l'hôte à son passage est négligeable : (ωr_h/V)² ~ 1e-6–4e-3.
- Les sphéroïdes se décrivent alors comme en ΛCDM, c'est-à-dire comme on les observe.

## Suite
- Profils de charge des naines mieux contraints, pour fixer K_u et la fraction SPARC.
- Lentilles de faible masse au-delà de 200 kpc avec les couches épaisses.
- Grand Nuage : rien dans ce mécanisme ne le règle.
- Formulation dans l'action des trois postulats : décision de l'auteur.
