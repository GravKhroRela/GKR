# 1106 — BILAN : une seule polarisation par milieu

**Verdict : OUI sous P1 et la raideur K_u déjà présente dans la v26 (V). PARTIEL avec une sélection point par point (E et V).** E et V sont d'accord sur tous les chiffres communs. V va plus loin et trouve la démonstration complète.

## L'énoncé de l'auteur, démontré
« À l'intérieur du domaine polarisé d'une galaxie, la charge d'un satellite ne peut pas former son propre domaine polarisé ; elle reste une poussière ordinaire, liée par sa propre gravité, qui tombe avec ses étoiles. »

**Hypothèses**
- **P1** : la chaleur latente est −σ*²ρ_𝒲Λ, avec Λ = Σλ_k et ρ_𝒲 la densité lissée **totale**. C'est la lecture littérale du terme λ(u)ρ_𝒲σ*² de l'action, puisque le condensat est un seul champ Ψ.
- Les rotors sont partagés entre les domaines : Σλ_k ≤ 1.
- La raideur K_u est propre à chaque domaine, avec u_s = 0 au rayon de Jacobi (v26).

**Démonstration (D, V)**
- La chaleur latente est libérée une fois pour toutes par le milieu. Faire passer les rotors de l'hôte au satellite ne rapporte que la différence des coûts de polarisation, d'ordre q_h²/8πG. Cela coûte un gradient doublé, 2K_u|∇u_s|² : le champ d'état de l'hôte doit se creuser pendant que celui du satellite monte.
- Une borne de Poincaré (λ ≤ (π/2)²u², et e(λ) ≥ e(0) + e'(0)λ) montre que u_s = 0 est le **minimum global** dès que V_s < 4√2 πσ* V_∞/V_h ≈ 360 km/s (V_∞ = 16,5). Seul un satellite plus massif que son hôte pourrait se polariser.
- Calcul numérique axisymétrique (V) : la marge vaut 135–980 pour les 8 sphéroïdes et 4,8–5,4 pour le Grand Nuage (coût conjoint vectoriel). Avec un domaine de satellite étendu à 2 r_J, elle vaut 34–113 et 1,4–1,6.
- C'est une minimisation d'énergie, pas une règle d'histoire : P2 n'est pas nécessaire.
- Une galaxie isolée (un seul domaine) garde exactement la sélection de la v26.

## Ce que donne la sélection point par point (sans K_u)
- La poussière n'existe que là où le champ propre du satellite dépasse celui de la charge de l'hôte, en deçà de r_× = V_s²D/V_h² = 0,35–1,7 kpc pour les sphéroïdes, soit 1–2,6 r_1/2 et 8–15 % du rayon de Jacobi. Au-delà, c'est le satellite qui prendrait les rotors.
- Pour le Grand Nuage, le réflexe tombe alors à 2–11 km/s (E et V).
- Le coût séparable (E) n'est pas la lecture littérale. Le coût conjoint |X| est convexe dans la répartition (V) : si les deux champs sont alignés, un seul domaine prend les rotors ; s'ils sont opposés, l'état est mélangé.

## Conséquences
- **Tous les satellites dans le domaine de leur hôte sont non polarisés** : les sphéroïdes, Fornax et le Grand Nuage. Leur charge est une poussière à autogravité ordinaire, sans soutien et sans collisions avec l'hôte (λ_s = 0). Ce sont des sous-halos de type ΛCDM.
- C'est l'« ingrédient qui lit l'environnement » demandé en 1100 et 1105, obtenu sans constante nouvelle.
- Le tri par la masse de la v26 ne vaut plus que pour les systèmes isolés.
- **Réflexe du Grand Nuage** : 21–25 km/s si, comme un sous-halo de ΛCDM en première chute, il garde son halo hérité ; 4–5 km/s s'il est tronqué à son r_J actuel. Le résultat dépend désormais de la masse héritée et de l'histoire de marée, comme dans ΛCDM, et non plus de la sélection.
- **K_u** n'a plus besoin de geler les naines isolées. Le seul garde-fou est le Grand Nuage, dont la marge de 4,8–5,4 permet de diviser K_u par ~5 (V_∞ ≈ 7–8 km/s). Les couches de transition s'amincissent d'autant, ce qui atténue l'échec des lentilles de 1104. C'est à recalculer.

## Réserves (V)
1. Le réflexe ≥ 20 km/s est conditionnel au halo hérité.
2. Un satellite autrefois polarisé perd son soutien en entrant dans l'hôte : sa charge s'effondre en un temps dynamique. L'effet sur les profils et les dispersions est à calculer (O).
3. L'étiquetage de la charge par domaine et le bord u_s = 0 en r_J restent des postulats de la v26.
4. Problème statique seulement, avec un champ de l'hôte uniforme sur le satellite.
