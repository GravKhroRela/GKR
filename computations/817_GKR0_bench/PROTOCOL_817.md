# Protocole 817 — Banc d'essai de l'action de travail GKR-0, histoire comprise

Écrit le 2 décembre 2026, avant tout calcul. Les critères ne changent plus ; tout écart sera déclaré « hors protocole ». **Analytique d'abord.**

## L'action de travail GKR-0 (accord de l'auteur pour le banc, 2 déc. ; pas d'adoption dans l'article ni dans le traité)

- **κ = 0** : on retire v_μ ; 6 degrés de liberté.
- **Correction de Gauss** : P_vac = λ q_vac, avec −D·q_vac ≥ 0.
- **Auto-gravité restaurée** : ΔL_self = +(1/8πG) λ(u)² |g_c|² (c_self = 1, pondéré par λ²).
- **Épaisseur de paroi** : ℓ_w = 100 pc (P) ; W₀,ₚ = 3,625e-14 Pa ; σ_w = (16/3) W₀,ₚ ℓ_w.

**Critère de paroi (816).** f(R) = [ΔP_pol(g_b) − g_b p_c]/4πG − 2σ_w/R > 0, avec p_c ≤ g_D ; sinon, échec. Seuil g_c* = ΔP_pol/g_b.

**Idée directrice (auteur).** L'histoire fixe la quantité de condensat de chaque objet. Les disques, à l'histoire calme, ont gardé leurs baryons (Posti et al. 2019 ; Di Teodoro et al. 2023). On tire donc le halo de condensat **des données de chaque objet** (ajustement ΛCDM de sa courbe de rotation) et non de l'appariement d'abondance (Moster), qui ignore la morphologie. Moster est gardé comme variante.

## A — Trous noirs et système solaire (analytique)

**A1.** Montrer que GKR-0 ne change rien aux résultats de 771 (système solaire : γ = β = 1, α₁ = α₂ = 0, pas de plateau) ni à ceux de 788 (raccord des trous noirs). Arguments à établir :
- κ n'intervient que pour un condensat à flots multiples en phase souple ;
- ΔL_self n'agit que sur le condensat et contribue à T_μν à l'ordre v²/c² ;
- donner la borne numérique de l'effet de ΔL_self sur une planète, avec la densité locale de condensat ≤ 0,01 M☉/pc³.

Statut visé : D (conditionnel aux dossiers cités).

## B — Galaxies : les 175 galaxies de SPARC

**Halo ΛCDM par galaxie**
- Fichiers `untrusted/sparc/rotmod/*_rotmod.dat`.
- V_bar² = Υ_d V_disk|V_disk| + Υ_b V_bul|V_bul| + V_gas|V_gas|, avec Υ_d = 0,5 et Υ_b = 0,7.
- Ajustement NFW de V_obs : V² = V_bar² + V_NFW².
  - Paramètres : log M200 ∈ [8 ; 14,5] et log c.
  - Prior gaussien sur log c : Dutton–Macciò, h = 0,674, σ = 0,11 dex.
  - On minimise χ² + prior.
- La masse de condensat est M_NFW ajusté (tout le halo), jusqu'à 3 R200, puis le fond Ω_c ρ_crit (δ = 1).

**Baryons**
- Jusqu'à R_last : g_b = V_bar²/R, depuis les données.
- Au-delà : g_b = G M_b,last/R², avec M_b,last = V_bar²(R_last) R_last/G.

**Tenue.** La galaxie est **couverte** s'il existe R ∈ [R_last ; 30 R200] tel que f(R) > 0. On rapporte R_eq, le plus grand R tel que f > 0 en continu depuis le premier R qui tient.

**Variantes**
- (V1) halo de Moster (M* = 0,5 L[3,6]) ;
- (V2) ℓ_w = 30 pc ;
- (V3) Υ_d = 0,6.

**Critère B.** f_cov ≥ 0,9 sur les 175 galaxies **et** sur celles de qualité Q = 1, dans la convention principale.

## C — Super-spirales (Di Teodoro et al. 2023, table 3)

- M_b = 10^logMs_dec + 10^logMgas, baryons ponctuels.
- Halo NFW (log M_h, log c de la table 3), jusqu'à 3 R200, puis le fond.
- R ∈ [3 R_M ; 30 R200], ℓ_w = 100 pc.

**Critère C.** Au moins 13 objets sur 15 tiennent. On signale à part NGC5635 et UGC12591, dont la décomposition est jugée « extrêmement incertaine » par les auteurs.

## D — Groupes et amas

- Les 14 groupes de Gastaldello qui exigent le figé (modèle de 813, μ = 0) et les 12 amas X-COP (modèle de 816, f_gas = 0,15), à ℓ_w = 100 pc.
- **D2 (analytique).** Un domaine souple hérité, plongé dans un milieu où p_c > g_D partout, est reconquis : la paroi recule sans ancrage (799). Il n'est donc pas nécessaire de suivre l'histoire en détail.

**Critère D.** 14/14 et 12/12 figés.

## E — Lentilles KiDS (Brouwer et al. 2021, fig. 3, quatre tranches de masse)

**Chaîne de 801, identique pour tous les modèles** : g = 4G·ESD ; tranches M* = 10^9,4, 10^10,45, 10^10,7, 10^10,9 ; M_b = 1,3 M*.

**Halo**
- Relation M200(M_b) tirée des ajustements de la partie B : régression de la médiane de log M200 contre log M_b sur les galaxies SPARC de Q = 1.
- Variante : Moster.

**Modèles comparés**
- Loi pure (L) ;
- GKR-0 : la loi pour R < R_eq ; au-delà, G[M_b + M_c(<R)]/R².

**Critère E.** χ²_GKR0 − χ²_L ≤ 10 (N = 60).

## F — Cosmologie

- **Fraction de volume** Q = ∫ φ(M*) (4π/3) R_eq³ dlog M*, avec la fonction de masse stellaire de Baldry et al. 2012 (convertie à h = 0,674, M* ∈ [10⁸ ; 10^11,5]).
- R_eq est calculé avec la relation de halo de E, M_b = M* (variante : 1,5 M*), ℓ_w = 100 pc, et δ ∈ {1 ; 10}.
- **Croissance.** Δσ8/σ8 ≈ min(Q, 1) × 0,0745, ce qui correspond au cas le plus défavorable de 816 (z_s = 3).

**Critère F (δ = 1).** Q < 0,1 et Δσ8/σ8 ≤ 0,02.

## Information (sans effet sur le verdict)

- **Prédiction elliptiques / disques.** R_eq pour une galaxie elliptique, avec un halo de Moster, comparé à celui d'un disque de même masse (halo SPARC).
- Distribution de η = M_b/(f_b M200) sur SPARC.

## Verdict global

| Verdict | Condition |
|---|---|
| **BANC PASSÉ** | A, B, C, D, E et F satisfaits |
| Sinon | On liste chaque partie en échec et sa cause, puis l'on propose une correction ciblée. Aucune correction n'est appliquée dans ce dossier. |

## Organisation et concordance

- **E** : `817_GKR0_bench/E/`. **V** : `817_GKR0_bench/V/`, agent indépendant qui ne lit pas E.
- Concordance : f_cov à ±3 galaxies ; R_eq médian à 10 % ; Q à 15 % ; χ² à 5 % ; mêmes verdicts.
- `python3 -I -B`, numpy et scipy. Rien dans /tmp, aucun kill.
- Constantes : G = 6,674e-11, M☉ = 1,989e30 kg, kpc = 3,0857e19 m, a0 = 1,132e-10 m/s², B = 6a0, H0 = 67,4, h = 0,674, Ω_c = 0,264, Ω_m = 0,315, f_b = 0,157.

## Limites déclarées

- Statique et sphérique.
- Le halo ΛCDM ajusté sert de mesure de la quantité de condensat liée à chaque galaxie (I) : c'est ce que l'histoire a déposé autour d'elle, selon ΛCDM.
- La chaîne KiDS est grossière (801), et sert seulement à comparer les modèles entre eux.
