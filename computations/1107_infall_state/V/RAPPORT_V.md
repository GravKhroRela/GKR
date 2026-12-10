# 1107 — Rapport du vérificateur V

Travail indépendant : je n'ai rien lu dans `E/`. Code dans `V/` (python3 -I, numpy/scipy), qui réutilise mes `core.py` (1102) et `prof.py` (1103).

| Question | Scripts | Sortie |
|---|---|---|
| Q1 | `cosmo.py`, `q1.py` | `out_q1.txt` |
| Q2 | `q2.py` | `out_q2.txt` |
| Q3 | `q3.py`, `q3b.py`, `q3c.py` | `out_q3*.txt` |
| Q4 | `q4.py` | `out_q4.txt` |

**Conventions.**
- Cosmologie Planck 2018 : H0 = 67,36, Ω_m = 0,3153, âge 13,80 Gyr ; ρ̄_c = 33,3 (1+z)³ M⊙/kpc³.
- Seuil de coexistence : 3,89 + 8,66/(1+z)³, ce qui donne 12,55 / 4,97 / 3,89 à z = 0 / 1 / ∞. C'est la forme E²/(1+z)³ de l'article, recalée sur les bornes du protocole ; à z = 1, l'écart au protocole (4,99) est de 0,4 %.
- Pénalité : D(z) = 2 × coexistence(z) × ρ̄_c(z) σ*², relaxée en Π = Dλ/(1+λ). K_sp ne lit que Π'(0) = D.
- Relation concentration–masse–décalage : Dutton & Macciò 2014 (NFW, 200c) :
  - log c = a + b log(M h/10¹² M⊙) ;
  - a = 0,520 + 0,385 exp(−0,617 z^1,21) ;
  - b = −0,101 + 0,026 z.
- K_u = 6,1e12 M⊙(km/s)²/kpc, soit V_∞ = 16,48.

## Verdict : **NON** (un critère sur trois)

| Critère | Résultat |
|---|---|
| (i) survivants non polarisés à leur chute | **échoue** : 1/8 (Carina seule) |
| (ii) l'état polarisé d'une naine entrée est un piège | **échoue** : il n'y a ni piège ni barrière |
| (iii) V_max* dans 20–35 km/s | **passe** : 22,6–24,5 km/s |

Une naine polarisée qui entre dans le domaine de son hôte se dépolarise en un temps de traversée de la lumière, ~10⁴–10⁶ ans. Elle devient une poussière et survit. Le mécanisme ne trie donc pas les satellites, et le problème « trop gros pour échouer » n'est pas résolu par cette voie.

## Q1 — État à la chute (NFW de M200 de Read à z_chute, bord à la coexistence(z))

| | t_trunc (Gyr) | z_chute | c | V_max (km/s) | R_bord (kpc) | V_∞(K_sp) | État | λ(R_1/2) à K_u |
|---|---|---|---|---|---|---|---|---|
| UMi | 12,4 | 4,32 | 3,2 | 38,8 | 24 | 25,9 | polarisé | 0,98 |
| Draco | 11,7 | 3,05 | 4,2 | 30,1 | 25 | 20,5 | polarisé | 0,82 |
| Sculptor | 11,8 | 3,19 | 3,9 | 44,6 | 37 | 30,1 | polarisé | 1,00 |
| Sextans | 10,6 | 2,05 | 5,6 | 28,2 | 32 | 19,7 | polarisé | 0,64 |
| Leo I | 3,1 | 0,26 | 12,3 | 33,5 | 77 | 24,2 | polarisé | 0,96 |
| Leo II | 6,3 | 0,66 | 10,8 | 23,2 | 44 | K_sp = 1,03 K_u | polarisé (de justesse) | 0,10 |
| Carina | 2,8 | 0,23 | 15,1 | 18,3 | 40 | 13,4 | **non polarisé** | 0 |
| Fornax | 1,75 | 0,13 | 11,6 | 50,8 | 128 | 36,3 | polarisé | 1,00 |

- **7/8 sont polarisés à leur chute.** Ce sont les « avalés prévus » : UMi, Draco, Sculptor, Sextans, Leo I, Leo II, Fornax. Pourtant, tous sont observés.
- Un grand z_chute **aide** la polarisation : densités plus fortes, pénalité qui baisse en unités de ρ̄_c(z), et ce malgré la concentration plus faible. À z = 0, même halo, on trouve UMi 19,5, Draco 17,1, Sextans 17,6 et Leo II 16,5.
- **Sensibilité** : M200 à ±1σ donne −15/+25 % en V_∞, c à ±0,11 dex donne ±4 %.
  - À −1σ en masse, seuls Leo II (14,0) et Carina (11,6) passent non polarisés. Draco (17,5) et Sextans (K_sp = 1,03 K_u) restent au-dessus de K_u.
  - Le critère (i) échoue donc robustement.
- **Réserve (comme en 1103)** : ces M200 sont des a priori d'appariement en abondance.

## Q2 — Coupure V_max* (NFW isolé, K_sp = K_u)

| z | M200* (M⊙) | c | V_max* (km/s) | c à ±0,11 dex |
|---|---|---|---|---|
| 0 | 1,60e9 | 16,0 | 22,6 | 22,4–22,8 |
| 1 | 1,45e9 | 9,0 | 23,1 | |
| 2 | 1,17e9 | 5,8 | 23,6 | |
| 3 | 9,3e8 | 4,3 | 24,1 | 23,7–24,5 |
| 4 | 7,6e8 | 3,3 | 24,5 | |

- V_max* ≈ 1,4 V_∞, presque indépendant de z : K_sp lit V_max. On obtient 16,4–17,8 km/s pour V_∞ = 12 et 27,5–29,8 km/s pour V_∞ = 20.
- **Le critère (iii) passe.** Mais c'est un V_max **à la chute**, alors que la frontière de Boylan-Kolchin et al. 2011 (V_max ≳ 25–30 km/s) est un V_max actuel, après décapage, qui correspond à des V_max à la chute plus grands.
- La coupure tombe **sous** les V_max à la chute des sphéroïdes brillants observés (28–51 km/s). C'est le même fait que l'échec de (i).

## Q3 — Sort d'une naine polarisée qui entre (point décisif)

### (a) Instable : ni minimum local ni barrière

**Réduction exacte.** Dans le satellite, ρ_tot σ*² dépasse de loin la pénalité et les coûts, donc Λ = λ_s + λ_h = 1. Comme sin²(πu_h/2) = cos²(πu_s/2), cela équivaut à u_h = 1 − u_s.
- La chaleur latente (P1) et la pénalité sont alors identiques pour toute répartition des rotors, et elles **disparaissent** du problème.
- Il reste :
  E[u] = ∫ [ K_u|∇u|² + 𝒰1(|X(w)|)/4πG ] dV, avec w = sin²(πu/2), u(r_J) = 0,
  |X|² = w²q_s² + (1−w)²q_h² + 2w(1−w)q_s q_h μ (coût conjoint vectoriel).
- Le terme K_u|∇u|² est K_u/2 (|∇u_s|² + |∇u_h|²) : le gradient est doublé.
- Le chemin d'échange à Λ = 1 est admissible dans le problème complet. Une descente dans le problème réduit en est donc une aussi dans le problème complet.

**Pourquoi c'est instable.** Avant la chute, le plateau u_s ≈ 1 était tenu contre K_u par la chaleur latente ρσ*², c'est l'inégalité de Hardy. Sous P1, cette force disparaît. Seules restent les différences de coût de rotors, d'ordre q²/4πG ~ ρV_s², soit (V_s/σ*)² ~ 10⁻² fois plus faibles. De plus, dans le cœur (q_s > q_h), elles poussent vers la poussière. L'état polarisé n'est pas stationnaire : le bord u_s = 0 en r_J le vide.

**Calcul numérique** : axisymétrique (r, cosθ), 90×18 et 140×28 mailles, L-BFGS-B depuis u = 1 et depuis u = 1 − (r/R)⁴.
- Pour les 8 sphéroïdes (à D actuel et au péricentre) et pour le Grand Nuage (r_c = 1–3, D = 50–300), la descente aboutit toujours à w ≈ 0 (⟨w⟩ < 1e-14) : poussière.
- Le chemin droit u_t = (1−t)u_pol est **strictement décroissant** dans tous les cas. Par exemple, pour Draco : E/(K_u R) = 22,3 → 14,3 → 8,0 → 3,6 → 0,9 → 0. Il n'y a pas de barrière.
- **Marge** : un piège demanderait de multiplier le coût des rotors par s_trap, ce qui revient à diviser K_u par s_trap :

| | s_trap |
|---|---|
| Sphéroïdes | 1400–4600 |
| Grand Nuage | 280–1460 |
| Domaine du satellite étendu à 2 r_J | 385–530 (sphéroïdes), 26 (Grand Nuage) |
| Lecture séparable (barrière ponctuelle concave) | 1100–3200 (sphéroïdes), 105–120 (Grand Nuage) |

  Résultat convergé en résolution. **Aucune lecture ne donne de piège.**

### (b) Dynamique de u

L_u = −(K_u/2)Σ(∂u_k)² est covariant. Avec u_h = 1 − u_s, on a (2K_u/c²) ü = 2K_u∇²u − ∂_u𝒞 : une équation d'onde à la vitesse c, sans frottement. Le terme ∂_u𝒞 est ~10⁻³ du terme de gradient.

**Temps de dépolarisation** : le plateau se défait en ~R/c.

| | R/c |
|---|---|
| Carina, Draco (r_J) | 14–16 kyr |
| Fornax (r_J) | 35 kyr |
| Grand Nuage (r_J) | 53 kyr |
| Bord d'avant la chute (300 kpc) | ~1 Myr |

L'énergie libérée, ≈ 22 K_u R, passe en ondes de u. u_s est réfléchi en r_J, mais u_h s'étend dans le domaine de l'hôte et rayonne. Même en comptant 10–100 traversées, cela fait ≲ 10 Myr.

**Temps de fusion (1101)** :
- arrêt ℓ/V = 3–310 Myr, pour ℓ = 0,95–95 kpc à 300 km/s ;
- emballement : 0,08–0,8 Gyr ;
- érosion : 1–10 Gyr.

**La dépolarisation gagne d'un facteur ≥ 10²–10⁵.** De plus, l'entrée se fait au bord du domaine de l'hôte, à faible densité, où ℓ est énorme.

### (c) Issue

- λ_s → 0 avant tout contact. La charge du satellite ne subit plus aucune collision (« fil sans courant »).
- Ayant perdu son soutien, elle s'effondre en un temps dynamique. Elle devient une **poussière liée qui survit**, décapée seulement par les marées : c'est un sous-halo de ΛCDM.
- Il n'y a **pas d'avalement**, que la naine soit polarisée ou non à sa chute. L'hypothèse de l'auteur ne se réalise pas sous P1 + K_u.
- **Non calculé (O)** : l'effondrement d'une charge froide privée de soutien la rend plus dense. Si c'est le cas, l'écart « trop gros pour échouer » est plutôt aggravé.

## Q4 — Grand Nuage

- **Halo d'avant la chute** : NFW de M200 = 1,0 / 1,4 / 2,5e11, entré il y a 1–3 Gyr (z = 0,07–0,25). V_max vaut 81–110 km/s et V_∞(K_sp) = 56–73, très au-dessus de K_u. Il est **polarisé à son entrée**, avec λ = 1 dans les 5 premiers kpc.
- D'après Q3, il se dépolarise en ~50 kyr (r_J) à ~1 Myr (bord d'avant la chute), contre 1–2 Gyr passés dans le domaine. Il n'est **ni piégé ni avalé**. Il est poussière, comme le concluait déjà 1106.
- Son réflexe dépend alors de la masse héritée qu'il garde, comme en 1106 : 21–25 km/s s'il garde son halo, 4–5 km/s s'il est tronqué à r_J.

## Réserves

1. Le M200 des sphéroïdes est un a priori d'appariement en abondance. t_trunc pris comme époque de chute est l'hypothèse du protocole.
2. Le satellite est isotherme à cœur (V_s = √3σ, r_c = r_h), et le champ de l'hôte est uniforme sur le satellite. Le résultat de Q3 ne dépend pas de ces détails : la marge est ≥ 26 dans toutes les variantes.
3. La dynamique de u est hamiltonienne. Le devenir de l'énergie libérée (ondes de u dans le domaine de l'hôte) n'est pas calculé, seulement son temps caractéristique.
4. L'étiquetage par domaine et u_s = 0 en r_J restent des postulats de la v26.
