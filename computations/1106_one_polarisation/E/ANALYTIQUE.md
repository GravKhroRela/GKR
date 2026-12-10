# 1106 — E : analyse

## Q1 (D) — Postulat P0 (chaleur latente propre à chaque domaine)
En un point où deux charges se trouvent et où Σλ_k ≤ 1, donner les rotors au satellite plutôt qu'à l'hôte change l'énergie de
ΔE = −(ρ_s − ρ_h)σ*² + [e_s(1) − e_h(1)], avec e(1) = 𝒰1(q).
Au cœur d'un sphéroïde, ρ_s/ρ_h vaut 1e2 à 1e4, et le premier terme domine (ρσ*² ≫ 𝒰1(q) pour q ≲ 0,3 a0, voir 1098). **Le satellite prend les rotors : il se polarise.** On retrouve 1098. P0 ne donne pas l'énoncé.

## Q2 (D) — Postulat P1 (chaleur latente du milieu)
La chaleur latente −ρ_totσ*²λ ne dépend que de la fraction totale λ = Σλ_k. Avec λ fixé, la répartition minimise Σ_k e_k(λ_k), où
e_k(λ_k) = λ_k𝒰1(q_k) + B_k λ_k(1−λ_k) (lecture séparable, à vérifier par V).
- e_k est concave en λ_k (−B_kλ_k²) : sur le simplexe Σλ_k = λ, le minimum est à un sommet. **En un point, un seul domaine prend les rotors** : celui dont le coût e_k(λ) est le plus faible, soit, pour λ = 1, celui qui a le plus petit 𝒰1(q_k), donc le plus petit champ de charge.
- **Condition pour que le satellite reste poussière : q_s > q_h** (son propre champ de charge dépasse celui de l'hôte au même point).
- **Galaxie isolée** : il n'y a qu'un domaine. λ est fixé par −ρσ*²λ + e(λ) + Π(λ), exactement comme dans la v26 : rien ne change.

## Q3 (Ca) — Rayon de croisement r_× = V_s²/q_h (charge du satellite isotherme, hôte isotherme 200 km/s, M_b,MW = 6e10)
| | r_1/2 | r_× | rayon de marée r_t |
|---|---|---|---|
| Sphéroïdes | 0,20–0,93 kpc | 0,37–1,74 kpc | 3,9–14,9 kpc |
| Grand Nuage (d = 50 / 100 / 150) | — | 12 / 23 / 33 kpc | 16 / 33 / 49 kpc |

- **Sphéroïdes** : la charge reste poussière jusqu'à r_× ≈ 1,1–2,6 r_1/2. Cela couvre les cinématiques mesurées, mais seulement 9–16 % du rayon de marée. Au-delà, la charge prend les rotors, devient polarisée et flotte (1100).
- **Grand Nuage** : charge poussière dans 12 kpc aujourd'hui, soit 2,4e10 M⊙ ; 4,5–6,5e10 M⊙ plus tôt dans sa chute. Réflexe : 4–12 km/s, sous les 20 km/s requis.

## Q4 — Ce qu'il faut
- P1 donne l'énoncé **dans le cœur** des satellites, là où leur propre champ domine celui de la charge de l'hôte. C'est démontré, sous P1 et la lecture séparable.
- Pour l'énoncé complet (toute la charge liée jusqu'au rayon de marée, et le réflexe du Grand Nuage), il faut P2 : **les rotors activés par un domaine restent attachés à ce domaine**, et un satellite ne peut pas les recruter. C'est une règle d'histoire, pas un minimum d'énergie.
  Justification physique possible : les rotors d'un domaine sont accordés à son temps collectif. Un satellite en mouvement relatif à ~300 km/s ne peut pas les accorder au sien. C'est à démontrer.

## Verdict E
**PARTIEL** : démontré dans le cœur des satellites sous P1 ; l'énoncé complet demande P2, qui n'est pas dérivé.
