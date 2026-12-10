# 1106 — Rapport du vérificateur V

Travail indépendant : je n'ai rien lu dans `E/`. Code : `V/v1106.py` (sortie : `V/sortie_v1106.txt`) et `V/check_hardy.py`. Unités : km/s, kpc, M⊙. Hôte isotherme à 200 km/s, satellites isothermes avec V_s² = 3σ², Grand Nuage à 92 km/s, V_∞ = 16,5 km/s, σ* = 248 km/s, a0 = 1,132e-10 m/s².

## Verdict

**OUI sous P1 complété par la raideur K_u du champ d'état, déjà présente dans la v26. La lecture ponctuelle du protocole donne PARTIEL pour les sphéroïdes et NON pour le Grand Nuage.**

- Sous P1 avec le terme de gradient K_u (aucune constante nouvelle), « charge du satellite = poussière » est le **minimum global d'énergie** jusqu'au rayon de Jacobi. C'est vrai pour les 8 sphéroïdes et pour le Grand Nuage. Il n'y a pas de règle d'histoire, et P2 est inutile.
- Sans K_u (sélection point par point, comme dans Q2–Q3 du protocole), la poussière n'existe que dans r_× ≈ 0,08–0,15 r_J pour les sphéroïdes, et le réflexe vaut 2–3 km/s.
- Une réserve porte sur le réflexe (voir Q3). Les 21–25 km/s ne s'obtiennent que si le Grand Nuage, devenu poussière, se comporte comme un sous-halo de ΛCDM et garde son halo hérité pendant sa première chute. Si on le tronque à son r_J actuel, on obtient 4–5 km/s.

## (i) Le coût séparable du protocole est-il la bonne lecture ?

L'article écrit un seul terme U_u(|X|). L'identité 𝒰_λ(λq) = λ𝒰1(q) + λ(1−λ)q²/2, que j'ai vérifiée contre la formule de l'annexe à 4e-15 près, définit 𝒰_Λ(p) = Λ𝒰1(p/Λ) + (1−Λ)p²/2Λ pour tout p. Avec deux charges sur les mêmes rotors, on a X = λ_s**P**_s + λ_h**P**_h et Λ = λ_s + λ_h. Le coût **conjoint** vaut alors

  e = Λ𝒰1(q̄) + Λ(1−Λ)q̄²/2, avec q̄ = |λ_s**q**_s + λ_h**q**_h|/Λ.

- À Λ fixé, il est **convexe** dans la répartition, et non concave comme dans le protocole. Par Jensen, il est ≤ au coût séparable. La répartition optimale minimise |X|.
- Si les champs sont alignés (côté du satellite opposé à l'hôte), le point optimal est un sommet : la charge au plus faible champ prend les rotors. C'est la même règle que celle du protocole.
- S'ils sont opposés (côté tourné vers l'hôte), l'optimum est un mélange w* = q_h/(q_s+q_h) avec |X| = 0. Le coût est nul et plus faible que celui des deux sommets (vérifié).
- Ponctuellement, la poussière pure ne subsiste donc que dans une sphère de diamètre r_×, décalée du côté opposé à l'hôte (q_s cosθ ≥ q_h). Partout ailleurs, l'état est mixte.

Le coût séparable n'est donc correct que si chaque domaine a son propre potentiel de rotors. C'est ce que suggère la phrase « le soutien d'un domaine ne lit que sa propre charge », mais ce n'est pas ce que dit le terme écrit U_u(|X|). Les deux lectures ne diffèrent que si l'on raisonne point par point. **Avec K_u, elles mènent à la même conclusion** (Q2/Q4).

Remarque : le condensat est **un seul** champ Ψ. Toute lecture « par domaine » (P0, soutien par domaine, coût séparable) suppose un étiquetage de |Ψ|² par domaine que l'action ne contient pas. Le terme écrit λ(u)ρ_𝒲σ*² multiplie la densité lissée **totale** : P1 en est la lecture la plus littérale.

## Q1 — P0

Point par point, la chaleur latente de chaque domaine domine les coûts d'un facteur ≥ 50 (1098). Le satellite prend les rotors partout où ρ_s ≳ ρ_h, c'est-à-dire jusqu'à r ≈ D·V_s/V_h = √2 r_J. **Le satellite prend tout, comme en 1098.**

Point nouveau (Ca) : sous P0 avec Σλ_k ≤ 1 et la raideur K_u, céder les rotors au satellite impose aussi un creux de u_h (u_h = 1 − u_s). Le coût de gradient double, et le gain est réduit à (ρ_s − ρ_h)σ*².
- La stabilité de « satellite en poussière » (facteur s_crit sur le gain, > 1 = stable) vaut 2,1–10 pour les 8 sphéroïdes. **Fornax compris** (2,1–3,2 selon le cœur), contrairement à l'article, qui ne compte pas le partage avec l'hôte.
- Elle vaut 0,14–0,25 pour le Grand Nuage, qui reste polarisé sous P0.
- Le contrôle de normalisation (domaine isolé, raideur simple) redonne le seuil de Hardy à V_∞ ≃ 18,6 km/s pour R/r_c = 1e5. On trouve 28–20 km/s pour R/r_c = 10–1000, contre 32–21 pour la formule approchée de l'article.

## Q2 — P1

- **Sommets (lecture du protocole).** Σ e_k est concave en chaque λ_k : à Λ fixé, le minimum est un sommet, au plus faible 𝒰1(q_k). Ponctuellement, la charge du satellite est poussière si et seulement si 𝒰1(q_s) > 𝒰1(q_h), c'est-à-dire q_s > q_h (𝒰1 croissante), donc r < r_×. Au-delà de r_×, c'est le **satellite** qui prend les rotors : la règle ponctuelle donne l'inverse de l'énoncé dans l'enveloppe.
- **Barrière.** Dans la lecture séparable, le terme (B_s+B_h)λ_s(1−λ_s) rend les deux sommets localement stables presque partout. Ponctuellement, l'état dépend donc de l'histoire.
- **Galaxie isolée.** Avec un seul domaine, Σλ_k = λ_h et e = 𝒰_λ(λq) : c'est exactement la sélection de la v26. L'hôte se polarise, et même plus facilement, puisque ρ_tot ≥ ρ_h. Dans un satellite en poussière, X = λ_h**P**_h : le soutien et la loi de l'hôte sont inchangés. La charge du satellite, poussière, ne sent que la gravitation, n'a pas de contact (λ_s = 0) et tombe avec ses étoiles.
- **Avec K_u (le point décisif).** Sous P1, la chaleur latente est libérée une fois pour toutes. Faire passer les rotors au satellite ne rapporte que la différence de coût, d'ordre q_h²/8πG, alors que dans la v26 le gain était ρσ*². Le prix est un gradient doublé, K_u|∇u_s|².
  - Pour u_s = 0 au bord r_J, la borne λ = sin²(πu/2) ≤ (π/2)²u², jointe à e(λ) ≥ e(0) + e'(0)λ (vraie dans les deux lectures), montre que u_s = 0 est le **minimum global** dès que la forme quadratique −2σ*²V_∞²∇² + e'(0)/4 est positive.
  - Borne analytique : le gain uniforme vaut 𝒰1(q_h) sur une boule de rayon r_J, avec q_h·r_J = V_hV_s/√2. Il faut V_s > 4√2πσ*V_∞/V_h ≈ **360 km/s** pour déstabiliser, soit un satellite plus massif que l'hôte.
  - Numérique (axisymétrique, Legendre en cosθ, convergé à 1e-3) :

| | P1 séparable | P1 conjoint vectoriel | idem, domaine 2r_J |
|---|---|---|---|
| 8 sphéroïdes | 330–980 | 135–450 | 34–113 |
| Grand Nuage (D = 50–100, r_c = 1–3) | 60–150 | 4,8–5,4 | 1,4–1,6 |

Toutes les valeurs sont > 1 : la charge des satellites est poussière jusqu'à r_J, par minimisation d'énergie.

## Q3 — r_×, masse restée poussière, réflexe

Le rayon r_× = V_s²D/V_h² (champ de la charge du satellite = champ de la charge de l'hôte) se compare au rayon de Jacobi r_J = D·V_s/(√2 V_h). Analytiquement, r_×/r_J = √2 V_s/V_h.

| | D | V_s | r_× (kpc) | r_J | r_×/r_J | M(<r_×) | M(<r_J) |
|---|---|---|---|---|---|---|---|
| Draco | 81,5 | 16,5 | 0,56–0,61 | 4,8 | 0,12 | 3,6e7 | 3,0e8 |
| Ursa Minor | 72,1 | 15,3 | 0,42–0,47 | 3,9 | 0,11 | 2,3e7 | 2,1e8 |
| Carina | 107 | 11,4 | 0,35–0,37 | 4,3 | 0,08 | 1,1e7 | 1,3e8 |
| Sextans | 88,9 | 13,7 | 0,42–0,45 | 4,3 | 0,10 | 1,8e7 | 1,9e8 |
| Leo I | 262 | 16,1 | 1,70–1,74 | 14,9 | 0,11 | 1,0e8 | 9,0e8 |
| Leo II | 212 | 13,0 | 0,90–0,93 | 9,8 | 0,09 | 3,6e7 | 3,9e8 |
| Sculptor | 84,0 | 15,9 | 0,53–0,58 | 4,7 | 0,11 | 3,2e7 | 2,8e8 |
| Fornax | 145 | 21,0 | 1,59–1,66 | 10,7 | 0,15 | 1,6e8 | 1,1e9 |

- La fourchette de r_× va de q_h = V_h²/D à q_h diminué des baryons de la Voie lactée (6e10).
- r_× vaut 0,9–7 r_h, et 0,25–0,84 kpc au péricentre.
- Sous P1 ponctuel, 8–15 % de la masse de Jacobi reste poussière.

**Grand Nuage** (D = 50 kpc) : r_× = 10,6–12,2 kpc (9,2–10,7 kpc pour la charge seule, après retrait de ses 3,3e9 de baryons), r_J = 16,3 kpc.

| Lecture | Masse de charge | Réflexe |
|---|---|---|
| P1 ponctuel, aujourd'hui | 1,6–1,9e10 dans r_× | 2,3–3,3 km/s |
| P1 ponctuel, r_× à D = 100–150 (histoire) | 3,6–5,9e10 | 5–11 km/s |
| P1 + K_u, tronqué au r_J actuel (isotherme ou NFW de 1,4e11) | 2,9e10 | 4–5 km/s |
| P1 + K_u, sous-halo poussière gardant son halo hérité en première chute | ~1,4e11 | 21–25 km/s (échelle de l'article) |

Le réflexe est mis à l'échelle de l'article, soit 21–25 km/s pour 1,4e11 M⊙ attachés, proportionnellement à la masse. Sous P1 + K_u, la charge du Grand Nuage est poussière à tout rayon dans le domaine de l'hôte. Son décapage n'est alors que gravitationnel, comme pour un sous-halo de ΛCDM. Le ≥ 20 km/s dépend donc de la masse héritée et de l'histoire de marée, comme dans ΛCDM, et non plus de la sélection.

## Q4 — Le postulat minimal

L'énoncé de l'auteur s'obtient avec trois ingrédients :
- **P1** : la chaleur latente est −σ*²ρ_𝒲Λ, avec Λ = Σλ_k et ρ_𝒲 la densité lissée totale. C'est la lecture littérale du terme λ(u)ρ_𝒲σ*² pour un seul champ Ψ.
- **Σλ_k ≤ 1** : les rotors sont partagés, donc u_h = 1 − u_s.
- **la raideur K_u par domaine, avec u_s = 0 en r_J**, qui est déjà dans la v26.

C'est une **minimisation d'énergie**, et non une règle d'histoire. L'état poussière est le minimum global, avec une marge de ×5 à ×1000. P2 n'est **pas** nécessaire.

P1 seul, point par point, ne suffit pas : il donne la poussière dans r_× seulement et l'inverse au-delà. Il faudrait alors P2 (une règle d'histoire, sans énergie) pour couvrir r_× < r < r_J.

**Ce que cela change dans la v26.** Le tri par la masse de la v26 (Fornax et le Grand Nuage polarisés) disparaît pour tout satellite entré dans le domaine de l'hôte. C'est exactement l'« ingrédient qui lit l'environnement » demandé en 1100 et 1105.

## Réserves

1. Le réflexe ≥ 20 km/s est conditionnel (voir Q3).
2. En entrant dans le domaine de l'hôte, la charge froide, jusque-là soutenue, d'un satellite autrefois polarisé (Grand Nuage, Fornax) perd son soutien. Elle s'effondre alors sur un temps dynamique (relaxation violente) : la conséquence sur les profils et les dispersions est à calculer (O).
3. L'étiquetage de la charge par domaine et le bord u_s = 0 en r_J sont des postulats de la v26 (P), pas des résultats de l'action.
4. L'hôte est traité comme un champ uniforme sur le satellite. Je n'ai pas résolu de dynamique, seulement le problème statique de sélection (Ca).
