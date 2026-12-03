# Protocole 841 — Détecter le croisement des couches : règle « rang 3 + dégénérescence » (étude ; l'action n'est pas modifiée)

Écrit le 2 déc. 2026, avant tout calcul. Les critères ne changent pas après.

## Règle candidate
Le condensat est en phase souple si et seulement si :
- (R) son écoulement a croisé ses couches selon les trois axes : tenseur de dispersion des vitesses σ_ij de rang 3. Le rang vaut 0 en flux unique, 1 dans un mur, 2 dans un filament et 3 dans un halo (classification ORIGAMI de Falck, Neyrinck & Szalay 2012). Le bord extérieur de la région de rang 3 autour d'un halo est la dernière caustique, c'est-à-dire le rayon de splashback ;
- (B) il est dégénéré : n λ_th³ ≥ ζ(3/2), avec m = 3,4 eV (840).

Les deux seuils sont des nombres purs (rang 3 ; 2,612) ; la seule constante est m.

## Partie A — Énoncés (démonstration ou référence)
A1 : rang de σ_ij et nombre d'axes croisés. A2 : bord de la région de rang 3 = rayon de splashback. A3 : un écoulement à flux unique a σ_ij = 0, donc rang 0 et phase figée, quel que soit ρ/σ³. Chaque énoncé reçoit un statut (D, I, O).

## Partie B — Zones de 832 (points et conventions inchangés)
- SPARC, KiDS r < R_sp : rang 3 par construction ; fraction dégénérée pour m = 3,4 eV.
- KiDS r > R_sp : rang 0, figé (cas de 839).
- Univers linéaire : rang 0, figé.
- Forêt Lyman-α (z = 2 à 5) : la masse en halos (rang 3) est la fraction de Sheth–Tormen au-dessus de M_min = 1e8 M☉ (variante 1e9) ; le reste (filaments, murs, vides, rang ≤ 2) est figé. Donner cette fraction et la fraction de ces halos qui est dégénérée (σ du halo par v_circ(R200)/√2).
- Amas X-COP, groupes : fraction non dégénérée.
- **Critère B** : SPARC dégénéré à ≥ 99 % ; X-COP non dégénéré à ≥ 95 % ; groupes non dégénérés à ≥ 80 %.

## Partie C — Croissance
Les halos souples (rang 3, dégénérés) agissent vers l'extérieur avec M_ph(R_sp) au lieu de M_ΛCDM(R_sp). Calculer ε(M, z) comme en 839 (Γ = 1,5) pour tous les halos dégénérés de 1e8 M☉ à la masse où la dégénérescence cesse, à z = 0 ; 0,5 ; 1 ; 2 ; 3 ; 5. Former ε̄(z) pondéré par la fonction de masse et intégrer la croissance avec μ(z) = 1 + ε̄(z).
- **Critère C** : |σ8(0)/σ8,ΛCDM − 1| ≤ 0,10 et |fσ8/fσ8,ΛCDM − 1| ≤ 0,10 à z = 0,3 et 0,5 (critères de 837).

## Partie D — Naines sphéroïdales (information)
Pour les 8 naines de 822 (σ, rayon de demi-lumière), dégénérescence pour m = 3,4 eV et prédiction de la loi pour σ (formule isotherme de MOND profond, σ⁴ = (4/81) G M a0) comparée à σ observé.

## Verdicts
- **COHÉRENT** : B et C tenus. La règle « rang 3 + dégénérescence » forme un cahier des charges complet, aux seuils purs, avec la seule constante m. Le mécanisme dans l'action reste à construire (O).
- **INCOHÉRENT** : B ou C violé ; dire lequel et pourquoi.

## Méthode
E calcule (`E/e_841.py`). V refait tout indépendamment à partir de ce protocole et des protocoles 832, 839 et 840, en réutilisant son propre code V, sans lire aucun E/. Python 3 -I -B, numpy/scipy seulement.
