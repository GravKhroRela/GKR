# Protocole 842 — Contenu baryonique des petits halos et croissance (étude ; l'action n'est pas modifiée)

Écrit le 2 déc. 2026, avant tout calcul. Les critères ne changent pas après.

## Question
Avec la règle de 841 (rang 3 + dégénérescence, m = 3,4 eV), un halo souple agit vers l'extérieur avec M_ph(R_sp), la masse fantôme de ses baryons. La croissance (837) dépend donc du content baryonique M_b(M200, z) des petits halos. Avec un content réaliste (étoiles + gaz, réionisation), la croissance est-elle respectée ?

## Modèles de M_b (fixés)
- **(a) Étoiles seules** : M_b = 1,3 M_*(Moster 2013 à z=0, relation de 841).
- **(b) Étoiles + gaz après réionisation (principal)** : M_b = M_* + f_b M200 / [1 + (2^{1/3} − 1) M_c(z)/M200]³ (forme de Gnedin 2000), masse de filtrage M_c(z) = 6,5e9 h⁻¹ M☉ × exp(−0,63 z) pour z ≤ 6 (forme d'Okamoto et al. 2008), et M_c = 1e6 M☉ avant la réionisation (z > 6).
- **(c) Fraction cosmique** : M_b = f_b M200 (borne haute).
- Variante de (b) : M_c(0) multiplié par 0,5 et par 2.

## Calcul (conventions de 841 et 839, Γ = 1,5)
ε(M, z) = M_ph(R_sp)/[M_b + M_NFW(R_sp)] − 1 pour les halos dégénérés de 1e8 M☉ à M_deg(z) ; ε̄(z) pondéré par Sheth–Tormen, à z = 0 ; 0,5 ; 1 ; 2 ; 3 ; 5 ; 6 ; 8 ; 10, avec μ = 1 + ε̄(z) au-delà de z = 10 pris égal à 1. Intégrer la croissance.

## Critères
- **C1** : |σ8(0)/σ8,ΛCDM − 1| ≤ 0,10 ; **C2** : |fσ8/fσ8,ΛCDM − 1| ≤ 0,10 à z = 0,3 et 0,5.
- **G-OUI** : (b) principal et ses deux variantes tiennent C1 et C2. Préciser σ8/σ8,ΛCDM (sens S8 si < 1).
- **G-NON** : (b) principal viole C1 ou C2.
- **G-FRAGILE** : (b) principal tient, mais une variante viole.
- Information : ε(M) pour M = 1e9, 1e10, 1e11, 1e12 à z = 0 dans les trois modèles ; fraction de M_b en gaz.

## Méthode
E calcule (`E/e_842.py`). V refait tout indépendamment à partir de ce protocole et des protocoles 839 et 841, en réutilisant son propre code V, sans lire aucun E/. Python 3 -I -B, numpy/scipy seulement.
