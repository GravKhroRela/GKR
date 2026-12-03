# Protocole 839 — Phase souple bornée par le croisement des couches (rayon de splashback)

Écrit le 2 déc. 2026, avant tout calcul. Les critères ne changent pas après.

## Hypothèse testée
Le condensat est en phase souple là où ses couches se sont croisées (écoulement multi-flux, σ_c > 0), à l'intérieur du halo d'une galaxie ; il reste figé là où il est à flux unique (champ linéaire, accrétion froide extérieure). Le bord est le rayon de splashback R_sp. C'est un critère local et sans constante. La distinction entre galaxies et amas (clause ρ/σ³) est hors du champ de ce dossier.

## Rayon de splashback (fixé)
More, Diemer & Kravtsov 2015 : R_sp/R200m = 0,54 [1 + 0,53 Ω_m(z)] [1 + 1,36 exp(−Γ/3,04)], Γ = taux d'accrétion. Principal Γ = 1,5 ; variantes Γ = 0,5 et 3. R200m avec 200 ρ̄_m(z), converti depuis M200c par le profil NFW (Dutton–Macciò). Lentilles à z = 0,22.

## Partie A — Lentilles (conventions et code de 838 : ΔΣ projeté, terme à deux halos de Sheth–Tormen principal et b = 0)
- Modèle **S** : phase souple jusqu'à R_w = R_sp, puis condensat figé avec continuité du flux.
- Données : D1 GAMA ; D2 KiDS isolées entier ; D3 KiDS tranches.
- Contamination par satellites au-delà de R = 0,3 Mpc (Brouwer 2021, MICE) : facteur f_sat appliqué aux modèles. Lectures : f_sat = 1 (aucune) et f_sat = 1,3 (estimation publiée).
- **Critère A** : S admis si χ²(S) − χ²(L) ≤ +10 sur D1, et, avec f_sat = 1,3, sur D2 entier et D3 entier (principal b ST). Comparer aussi à L avec f_sat = 1,3.

## Partie B — Croissance (837)
Vu de l'extérieur, un halo en phase souple jusqu'à R_sp agit avec la masse M_ph(<R_sp) au lieu de M_ΛCDM(<R_sp) = M_b + M_NFW(<R_sp). Calculer ε(M) = M_ph(R_sp)/M_ΛCDM(R_sp) − 1 pour les halos de galaxies 10^10,5 à 10^13 M☉, puis la moyenne pondérée par la masse ε̄ = ∫ n_ST M F(M) ε dM / ρ̄_m, avec F(M) = fraction de M200 dans R_sp.
- **Critère B** : |ε̄| ≤ 0,07 (tolérance de 837).

## Partie C — Galaxies (SPARC)
Fraction des points SPARC mesurés à l'intérieur de R_sp (halo de Moster). **Critère C** : ≥ 99 %.

## Verdicts
- **SB-OUI** : A, B et C tenus. Le bord physique de la phase souple est le croisement des couches.
- **SB-PARTIEL** : A tenu seulement avec f_sat = 1,3, ou B tenu seulement pour une partie des masses. Le rapport précise.
- **SB-NON** : A ou B violé dans toutes les lectures.

## Méthode
E calcule (`E/e_839.py`). V refait tout indépendamment à partir de ce protocole et du protocole 838, en réutilisant son propre code V de 838, sans lire aucun E/. Python 3 -I -B, numpy/scipy.
