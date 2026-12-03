# Protocole 845 — Budget baryonique des halos toléré par la croissance (étude ; l'action n'est pas modifiée)

Écrit le 2 déc. 2026, avant tout calcul. Les critères ne changent pas après.

## Question
Avec la règle de 841 (halos de rang 3 et dégénérés souples jusqu'à R_sp ; amas non dégénérés figés), la croissance dépend de la masse baryonique M_b qui source la loi dans chaque halo (842). Quelle fraction retenue f_ret = M_b/(f_b M200) la croissance tolère-t-elle, et les recensements observés des baryons des halos (étoiles, gaz froid, milieu circumgalactique chaud) la respectent-ils ?

## Partie A — Tolérance (calcul)
Modèle : M_b = max(1,3 M_*, f_ret f_b M200) pour M200 ≥ M_c(z) (masse de filtrage de 842), et M_b = 1,3 M_* en dessous. f_ret constant, de 0,05 à 1. Conventions de 841 et 842 (Γ = 1,5, ε̄ pondéré par Sheth–Tormen de 1e8 M☉ à M_deg(z), croissance intégrée).
- Fenêtre admissible : f_ret tel que C1 (|σ8 − 1| ≤ 0,10) et C2 (|fσ8 − 1| ≤ 0,10 à z = 0,3 et 0,5) tiennent.
- Variante : f_ret dépendant de la masse, f_ret(M) = f_ret,12 (M200/1e12 M☉)^0,3, plafonné à 1.

## Partie B — Recensements observés (littérature, recherche web)
Fraction de baryons retenue dans les halos de galaxies, par masse (~1e11, ~1e12, ~1e13 M☉), en distinguant étoiles + gaz froid, et milieu circumgalactique chaud (rayons X, effet SZ, absorption UV). Citer les sources ; marquer « non fiable » toute valeur non recoupée.

## Verdicts
- **BUDGET-OUI** : les fractions observées (valeurs centrales) tombent dans la fenêtre admissible pour 1e11–1e12 M☉.
- **BUDGET-LIMITE** : seules les bornes basses des observations y tombent.
- **BUDGET-NON** : même les bornes basses en sortent.

## Méthode
E calcule A et fait la recherche B. V refait A indépendamment à partir de ce protocole et des protocoles 841–842, en réutilisant son propre code V, sans lire aucun E/. Python 3 -I -B, numpy/scipy seulement.
