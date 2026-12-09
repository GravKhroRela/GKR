# 1102 — Rapport du vérificateur V

Code indépendant dans `V/` (python3 + numpy/scipy) : `core.py` (fonctionnelle F[u], éléments finis P1 radiaux, grille géométrique, u(R) = 0), `q1_scaling.py`, `q2_dwarfs.py`, `sparc.py` / `q3_sparc.py`, `q4_lmc.py`, `q4_history*.py`, `q5_layers.py`, `check_bifurcation.py`, `mc_sigma.py`. Sorties `out_*.txt`. Je n'ai rien lu dans `E/`.

Constantes : G = 4,30091e-6 kpc (km/s)²/M⊙ ; a0 = 1,132e-10 m s⁻² = 3493 (km/s)²/kpc ; σ* = 248 km/s ; ρ̄_c = 0,12 × 277,5 = 33,3 M⊙/kpc³ ; D = 25,1 ρ̄_c σ*².
Unité naturelle de K_u : **K1 = πσ*²/(2G) = 2,246e10 M⊙ (km/s)²/kpc**. J'écris K_u = K1 V_∞², où V_∞ (km/s) est le seuil de Q1 pour un halo sans cœur ni bord.

**Verdict : OUI au sens strict des critères du protocole, mais la marge est étroite. En lecture physique (λ ≥ 0,9 au rayon de demi-lumière), c'est PARTIEL. Le Grand Nuage reste polarisé, et les parois ne sont plus minces (Q5).**

## Q1 (D) — Seuil indépendant de l'échelle

- Près de u = 0, λ ≈ π²u²/4. La variation seconde vaut ∫4πr²[K u'² + (π²/2) A u²] dr.
- Pour un halo isotherme sans coûts, A = −ρσ*² = −V²σ*²/(4πG r²). L'opérateur est donc −K∇² − (π²V²σ*²/8πG)/r².
- L'inégalité de Hardy (∫|∇u|² ≥ ¼∫u²/r² en 3D) donne l'instabilité (chute vers le centre) si et seulement si πV²σ*²/(8GK) > ¼, c'est-à-dire
  **V > V_th(K_u) = (2G K_u / πσ*²)^{1/2}**.
  Ce seuil ne dépend d'aucune longueur, et F reste invariant sous r → s r (F → sF). Le critère global est donc lui aussi indépendant de l'échelle.
- Avec les coûts en champ faible (𝒰1/4πG + B_q ≈ q²/4πG), σ*² devient σ*² − V², une correction de V²/σ*² ≲ 1 % pour les naines.
- **Effet d'un cœur r_c et d'un bord R.** Le spectre de chute n'existe plus. Il faut une demi-oscillation de r^{-1/2}cos(β ln r) entre r_c et R, d'où V_th²(x) ≈ V_∞²[1 + 4π²/(ln x + δ)²], avec x = R/r_c et δ ≈ 1,3–1,5 (ajusté numériquement).
- Valeurs numériques de V_th²/V_∞² (`out_q1_scaling.txt`) : 4,61 / 2,15 / 1,57 / 1,23 pour x = 10 / 100 / 1e3 / 1e5. Le résultat est indépendant de r_c et V à x fixé (vérifié pour V = 10 et 20, r_c = 0,1 et 1).
- La sélection lit donc **V et ln(R/r_c)** : un satellite tronqué (x ≈ 7–18) demande un V environ 1,5 fois plus grand qu'une naine isolée bornée par sa paroi (x ≈ 90–450).

## Q2 (Ca) — K_crit par objet (`out_q2_base.txt`)

**Les deux critères du protocole coïncident.**
- La bifurcation est surcritique : le terme quartique de −Aλ domine Bλ² dès que B/|A| ≈ V²/2σ*² < 1/3.
- Sur 4 tests (Draco, Leo A, NGC 3198, NGC 2841, `out_check_bifurcation.txt`), F_min/échelle vaut ≈ −1e-5 à 0,99 K_s et exactement 0 à 1,01 K_s, quel que soit le point de départ.
- Donc **K_glob = K_spont à < 1 %**, sans fenêtre d'hystérésis en u.
- Il n'y a pas non plus d'hystérésis à la troncature. Un Draco polarisé dans le champ (λ_max = 0,84 à V_∞ = 10,7), une fois tronqué à R_J, retombe à u_max = 5e-5. Même chose pour Sculptor et Fornax (`out_q4_history.txt`).

**Tableau des seuils (V_∞ équivalent en km/s).** K_s est le seuil d'instabilité (= global). K90 est le plus grand K qui donne λ(r_h) ≥ 0,9. R_J est pris au péricentre, dans un hôte isotherme à 200 km/s, avec G M(R_J)/R_J³ = 2V_h²/D².

| Objet | x = R/r_c | V_∞(K_s) | V_∞(K90) |
|---|---|---|---|
| Sats : Draco, UMi, Carina, Sextans, LeoII, Sculptor | 7–18 | 8,71 ; 7,37 ; 5,56 ; 5,82 ; 7,00 ; 7,52 | 3,8–6,1 |
| Fornax, Leo I (libres) | 7, 11 | 8,90 ; 7,68 | 6,0 ; 5,3 |
| Isolées « N » : AntliaB, Aquarius, Cetus, LeoT, Phoenix, Tucana | 170–450 | 10,40 ; 9,91 ; 10,11 ; 7,94 ; **12,18** ; 8,01 | |
| Isolées « P » : IC1613, LeoA, NGC6822, PegDIG, SagDIG, UGC4879, WLM | 86–420 | 12,31 ; **11,35** ; 27,96 ; 15,31 ; 12,27 ; 12,42 ; 21,98 | 9,10 ; **8,76** ; 21,2 ; 11,7 ; 9,61 ; 9,69 ; 17,0 |
| SPARC Q1–2 (163) : minimum | — | 11,40 (UGC07577), 12,50 (CamB), puis ≥ 18 | |
| SPARC Q1–2 : ordre de grandeur | — | NGC 3198 : 94,8 | |

## Q3 (Ca) — Un seul K_u ?

**Lecture du protocole** (polarisé si K < K_s, non polarisé si K > K_s) :
- Les sphéroïdes demandent V_∞ > 8,71.
- Les isolées : 12/13 pour V_∞ ∈ [10,41 ; 12,26], et ≥ 10/13 pour V_∞ ∈ [9,92 ; 12,41]. Phoenix (σ = 9,3, r_h = 0,24) est toujours du mauvais côté face à Leo A et SagDIG (`out_mc_sigma.txt`).
- **Valeur retenue : V_∞ = 10,7, soit K_u = 2,6e12 M⊙ (km/s)²/kpc.** À cette valeur :
  - 8/8 sphéroïdes sont non polarisés (K/K_s(Draco) = 1,51) ;
  - 12/13 isolées sont dans leur classe ;
  - **161/163 = 98,8 %** des SPARC ont λ ≥ 0,9 sur ≥ 90 % des rayons observés. Les deux exceptions sont CamB et UGC07577 (V_f ≈ 16 km/s).
- Ce résultat SPARC est le même :
  - à V_∞ = 9,0 et 11,3 (98,8 %) ;
  - avec la charge lissée prédite par la loi (98,8 %, `out_q3_law_q2`) ;
  - avec la pénalité relaxée Π = Dλ/(1+λ) (98,8 %) ;
  - avec la qualité 1–3 incluse (172/175 = 98,3 %).
- La séparation sphéroïdes/SPARC est nette : facteur 1,31 en V_∞ (1,7 en K) entre Draco (8,71) et le SPARC le plus bas (11,40).

**Critiques et variantes testées :**
1. **Fragilité des isolées.** En tirant σ dans ses erreurs (4000 tirages), P(≥ 10/13) = 0,98 mais P(12/13) = 0,39. Le tri des isolées est en pratique un tri par σ, et les deux classes de 855 se recouvrent (Leo A σ = 9,0 « P » contre Phoenix 9,3 « N »).
2. **Lecture stricte (λ(r_h) ≥ 0,9 pour « polarisé »).** La transition étant continue, une naine juste sous K_s n'est polarisée qu'à λ ≪ 1. Il faut K < K90 ≈ 0,4–0,6 K_s. Le meilleur compte tombe alors à **9/13** (V_∞ ∈ [8,72 ; 8,75], fenêtre quasi nulle ; P(≥ 10/13) = 0,18 en Monte Carlo) → **PARTIEL**.
3. **Bord au rayon de Jacobi : indispensable.** Si les satellites gardent leur bord à la paroi (« satwall »), Draco demande V_∞ > 12,70. On n'a plus alors que 9/13 isolées (8/13 en lecture stricte).
   - Le bord u = 0 en R_J suppose que la charge arrachée change de domaine (d'étiquette). L'action ne le dit pas, comme en 1101.
4. **Condition de Dirichlet : c'est tout le mécanisme.** Avec u'(R) = 0, l'état u = 1 uniforme ne coûte aucun gradient : K_u ne joue plus, et tout objet où A < 0 est polarisé, satellites compris (retour à 1098–1100).
5. **Autres variantes, sans effet qualitatif :**
   - Jacobi avec facteur 3 (masse ponctuelle) : V_∞(K_s) des sphéroïdes −3 à −20 %, mêmes fenêtres.
   - V² = 2σ² au lieu de 3σ² : tous les seuils baissent de √(2/3). La fenêtre devient V_∞ ∈ [8,39 ; 9,13] pour 12/13, et le verdict ne change pas.
   - Pénalité relaxée : sans effet sur les naines (< 1 %) ni sur SPARC.
6. **Incohérence interne du protocole.** Avec D linéaire, A > 0 dès ρ < 25,1 ρ̄_c. Le domaine se dépolarise donc à partir de R/√2 = 0,71 R, et non à la paroi (12,55 ρ̄_c) que le protocole prend comme bord. Il faut Π = Dλ/(1+λ) pour que la coexistence soit à 12,55. Le résultat de Q3 n'en dépend pas, mais celui de Q5 si.
7. **Données SPARC.** La densité tirée de V_obs² − V_bar² est bruitée. J'ai imposé M_c ≥ 0 et croissante, puis comparé à la charge prédite par la loi : identique à 0,6 % près en fraction.

## Q4 (D) — Satellite non polarisé dans un hôte polarisé

- **Soutien nul et autogravité ordinaire.** Pour u_s = 0, la charge du satellite est une poussière qui tombe avec ses étoiles (même masse inerte et grave). Elle est retenue comme un sous-halo, tronquée par les marées. Cela lève les échecs de 1100 (flottaison) et de 1101 (rappel ≲ g_b/4).
- **Pas de collisions avec la charge de l'hôte.** Il n'y en a que si le terme croisé de cohésion s'écrit ∝ λ_s λ_h (ou une puissance des deux).
  - Si on garde λ³ au point, avec le λ de l'hôte (= 1), le contact subsiste. L'action à u par domaine doit donc fixer la forme du terme croisé : **c'est un postulat (P), non une conséquence**.
  - Même remarque pour le potentiel commun |P_v + λP_c| : il faut désormais séparer P_c,h et P_c,s.
- **Réponse de la charge de l'hôte au passage du satellite.** Elle est négligeable, en fraction (ω r_h/V)² ~ 1e-6–4e-3, d'après la période de 0,1–5 Gyr de l'article.
- **Grand Nuage : non résolu.**
  - V = 90 km/s, cœur 1–3 kpc, R_J = 10–31 kpc (D = 50–100 kpc) : V_∞(K_s) = **28–51 km/s** (`out_q4_lmc.txt`), bien au-dessus de 10,7. Le Grand Nuage est donc polarisé, et les problèmes de 1100–1101 (charge non entraînée, contact avec l'hôte) restent entiers pour lui.
  - Pour le rendre non polarisé, il faudrait V_∞ ≳ 30. SPARC tomberait alors à 82,8 % (< 95 %).

## Q5 — Largeur des couches pour ce K_u (`out_q5_base.txt`, référence V_∞ = 2 dans `out_q5_vinf2.txt`)

- **Le régulateur n'est plus mince.** La longueur de raccord locale vaut ℓ(r) = (K/|A|)^{1/2} ≈ π√2 (V_∞/V) r ≈ 4,4 (V_∞/V) r. Elle est proportionnelle au rayon : 0,3 r pour V = 150 km/s, 0,8 r pour V = 60 km/s.
- **Rayon où λ passe sous 0,9 (médianes) :**

  | V_f (km/s) | V_∞ = 10,7 | V_∞ = 2 |
  |---|---|---|
  | < 60 | 62 kpc (0,21 R) | 170 kpc (0,58 R) |
  | 60–120 | 218 kpc (0,39 R) | 343 kpc (0,61 R) |
  | > 120 | 577 kpc (0,46 R) | 709 kpc (0,58 R) |

- **Couche 0,9 → 0,1 :** 0,2 à 0,4 R, soit des centaines de kpc.
- **λ médian :**

  | V_f (km/s) | λ à 300 kpc | λ à 500 kpc |
  |---|---|---|
  | 60–120 | **0,54** (contre 1,00 à petit K) | |
  | > 120 | 1,00 | 0,98 |

- **Conséquence pour les lentilles au-delà de 300 kpc.** Pour les galaxies de V_f ≲ 120 km/s, la loi s'affaiblit dès ~200 kpc. Le déficit de 300 kpc à 1 Mpc (4,6σ dans l'article) ne peut qu'augmenter dans les tranches de faible masse, déjà limitées par l'épuisement de la charge.
- Le statut de K_u passe de « régulateur P, non lu » à « constante A, lue par les lentilles et les profils externes ». L'article devrait retirer la phrase « aucun observable chiffré ne lit K_u ».

## En bref

Un seul K_u = 2,6e12 M⊙ (km/s)²/kpc (V_∞ ≈ 10,7 km/s) donne bien :
- les 8 sphéroïdes non polarisés ;
- 12/13 isolées (≥ 10/13 sur V_∞ ∈ [9,9 ; 12,4]) ;
- 98,8 % des SPARC polarisés.

Le mécanisme repose entièrement sur deux choix non dérivés de l'action :
- le bord u = 0 au rayon de Jacobi ;
- la forme du terme croisé de cohésion.

En lecture stricte (λ ≥ 0,9 au cœur), les isolées tombent à 9/13. Le Grand Nuage reste polarisé. Les couches de transition atteignent 0,2–0,4 R et touchent les lentilles au-delà de ~200–300 kpc pour V_f < 120 km/s.
