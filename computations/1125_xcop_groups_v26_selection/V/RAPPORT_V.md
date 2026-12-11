# RAPPORT_V — dossier 1125 (vérificateur indépendant V)

Travail fait uniquement dans `V/`, sans lecture de `E/`. Code : `gkr_core.py` (définitions), `check_derivation.py`, `xcop_nfwcheck.py`, `xcop.py`, `xcop_contr.py`, `groups.py`, `extras.py` ; tous lancés par `python3 -I <script>` depuis `V/`. Sorties brutes : `xcop_out.md`, `xcop_contr_out.txt`, `groups_out_implied_nfw.md` (référence), `groups_out_z0_nfw.md`, `groups_out_implied_nfw_plus_stars.md`, `extras_out.txt`.

## 0. Verdicts (résumé)

| critère | résultat V | verdict |
|---|---|---|
| C1 (X-COP, état) | 12/12 « au-dessus » et non polarisables stables à 0,1, 0,2, 0,5 et 1 R500 (les deux β) ; **2/12 à R200** (10/12 « à la loi », M_obs/M_loi = 1,22 ± 0,18) ; NP stable 12/12 partout | **NON** (seul R200 fait échouer) |
| C2 (X-COP, niveau) | ⟨M_dyn/M_HSE⟩ = 1,051 ± 0,137 (R500), 1,058 ± 0,237 (R200) ; pentes +0,16 ± 0,30 et −0,23 ± 0,53 par dex | **OUI** |
| C3 (groupes, cohérence) | 0 couple (groupe, rayon) en contradiction dans les 8 variantes ; 2 couples non robustes (NGC2563 et RGH80 à 0,05 R500) | **OUI** |
| C4 (groupes, seuil) | « au-dessus ET NP stable à tous les rayons » : tous les groupes au-delà de M500 = 6,1e13 (au moins une variante ; 7 variantes sur 8) ou 8,0e13 (les 8 variantes). Stabilité NP seule : robuste dès ~2,2e13 (sauf IC1860 3,3e13 et MS0116 7,5e13 à 0,05 R500, non robustes) | seuil « au-dessus » **incompatible** avec 1–2,5e13 ; seuil de stabilité NP **compatible** (bord haut) |
| **Global** (règle du protocole : C1–C3) | C1 NON | **NON** — mais l'échec vient uniquement du critère « au-dessus » à R200 (marge 1,3), voir §5 |

## 1. Dérivation de E'(0), E'(1), Δ

Avec la normalisation 1/4πG : E(λ) = λ[(𝒰1(q) + q²/2)/4πG − ρσ*² + pen] − λ² q²/(8πG).

- E'(λ) = (𝒰1 + q²/2)/4πG − ρσ*² + pen − λ q²/4πG ; E''(λ) = −q²/4πG < 0 (concave).
- **E'(0) = [𝒰1(q) + q²/2]/4πG − ρσ*² + pen** — conforme au protocole.
- **E'(1) = [𝒰1(q) − q²/2]/4πG − ρσ*² + pen** — conforme.
- **Δ = E(1) − E(0) = 𝒰1(q)/4πG − ρσ*² + pen** — conforme (et à l'article, éq. de sélection).
- Pénalité : avec Π(λ) = Dλ/(1+λ), Π'(0) = D, Π(1) − Π(0) = D/2, Π'(1) = D/4 : pen_naiss / pen_coex / pen_ret = 25,1 / 12,55 / 6,275 ρ̄_c σ*² (le protocole arrondit à 12,6 / 6,3 ; sans effet). Le pen à utiliser dépend donc du seuil, comme le fait le protocole ; c'est cohérent.
- Vérifications numériques (`check_derivation.py`) : différences finies sur E(λ) (erreur relative ≤ 3e−10) ; 𝒰1'(p) = p + 𝒱'(p) (≤ 1,3e−5, erreur de différence finie) ; 𝒰1(a0) = 13/6 a0².
- Critères de stabilité : λ = 0 stable ⇔ E'(0) ≥ 0 ; λ = 1 stable ⇔ E'(1) ≤ 0 ; corrects. Comme E est concave, avec une même charge E'(0) < 0 ⇒ E'(1) < 0 ; la fenêtre E'(0) ≥ 0 et E'(1) ≤ 0 est la fenêtre d'hystérésis (0 < A < 2B_q de l'annexe).
- Constantes : ρ_crit,0 = 135,99 M☉/kpc³ (h = 0,7, G = 4,30091e−6) ; pen_naiss/σ*² = 887,5, pen_coex/σ*² = 445,5, pen_ret/σ*² = 222,8 M☉/kpc³.

**Aucune erreur dans les formules E'(0), E'(1), Δ du protocole.**

## 2. Loi sphérique et densité fantôme

- q_φ : racine de 𝒱'(q) = 2q[(1 − q/a0)^(−1/2) − 1] = g_b sur [0, a0) (brentq) ; g = g_b + q_φ ; M_loi = M_b + r²q_φ/G.
- ρ_φ = (1/4πG r²) d(r²q_φ)/dr calculée analytiquement : dq_φ/dr = (dg_b/dr)/𝒱''(q_φ), dg_b/dr = 4πGρ_b − 2g_b/r, avec 𝒱''(q) = 2[(1−x)^(−1/2) − 1] + x(1−x)^(−3/2), x = q/a0.
- Charge des données : q_d = G(M_obs − M_b)/r², ρ_d = ρ_obs − ρ_b (jamais négative ici) ; q_d ≥ a0 ⇒ NP forcé (𝒰1 = ∞).
- Classement : « au-dessus » si M_obs/M_loi > 1,3, « au-dessous » si < 1/1,3, sinon « à la loi ».

## 3. X-COP

### Hypothèses de V
- Masse observée : NFW (c200, R200) d'Ettori+19, normalisée à M_HSE200 en R200. Contrôle (`xcop_nfwcheck.py`) : 200ρ_c(z)·(4π/3)R200³ = M_HSE200 à ≤ 0,1 % (A2029 : 2,6 %) et M_NFW(R500) = M_HSE500 à ≤ 0,2 % (A2029 : 1,9 %) ; R500 tabulé retrouvé à 0,1 %. Les M_HSE d'Eckert sont donc bien les masses observées et le NFW reproduit les deux.
- Gaz : f_gas(r) = f_gas500 (r/R500)^β pour r ≤ R500, β ∈ {0 ; 0,4} ; entre R500 et R200, loi de puissance passant par f_gas500 et f_gas200 publiés (donc M_gas(R200) = f_gas200 M_HSE200 dans les deux variantes).
- Étoiles : BCG Hernquist 1e12 M☉, R_e = 30 kpc (a = R_e/1,8153) + composante satellite qui suit le NFW, normalisée pour que M_*(R500) = 0,012 M500 et M_*(R200) = 0,010 M200 (loi de puissance entre les deux).
- ρ_b inclut la dérivée de f_gas(r) et de f_sat(r).

### C1 — résumé (nombre d'amas sur 12)

| β | rayon | au-dessus | NP stable | au-dessus ET NP stable | M_obs/M_loi moy ± σ [min, max] | P stable (E'(1)_φ ≤ 0) | Δ_φ < 0 | NP forcé (q_d ≥ a0) |
|---|---|---|---|---|---|---|---|---|
| 0 | 0,1 R500 | 12 | 12 | 12 | 2,17 ± 0,40 [1,43 ; 2,81] | 12 | 1 | 10 |
| 0 | 0,2 R500 | 12 | 12 | 12 | 2,19 ± 0,29 [1,69 ; 2,65] | 12 | 0 | 9 |
| 0 | 0,5 R500 | 12 | 12 | 12 | 1,88 ± 0,17 [1,61 ; 2,18] | 9 | 0 | 0 |
| 0 | R500 | 12 | 12 | 12 | 1,49 ± 0,13 [1,31 ; 1,80] | 6 | 0 | 0 |
| 0 | R200 | **2** | 12 | **2** | 1,22 ± 0,18 [0,94 ; 1,61] | 5 | 0 | 0 |
| 0,4 | 0,1 R500 | 12 | 12 | 12 | 3,17 ± 0,74 [1,81 ; 4,28] | 12 | 8 | 10 |
| 0,4 | 0,2 R500 | 12 | 12 | 12 | 3,01 ± 0,45 [2,19 ; 3,70] | 12 | 0 | 10 |
| 0,4 | 0,5 R500 | 12 | 12 | 12 | 2,17 ± 0,20 [1,87 ; 2,50] | 11 | 0 | 0 |
| 0,4 | R500 | 12 | 12 | 12 | 1,49 ± 0,13 [1,31 ; 1,80] | 8 | 0 | 0 |
| 0,4 | R200 | **2** | 12 | **2** | 1,22 ± 0,18 [0,94 ; 1,61] | 5 | 0 | 0 |

Δ_d (charge des données) > 0 partout (12/12 × 5 rayons × 2 β) : la phase non polarisable est globalement préférée avec la charge observée. La stabilité NP est très large : hors points forcés, E'(0)_d ≥ 1,3 ρ_dσ*² (0,1 R500) et ≥ 20 ρ_dσ*² (R200) ; la pénalité pèse ≤ 0,5 % de |E'(0)|.

À R200, M_obs/M_loi par amas : A1644 1,24 ; A1795 1,16 ; A2029 1,23 ; A2142 1,19 ; A2255 1,23 ; A2319 0,94 ; A3158 1,11 ; **A3266 1,52** ; A644 1,21 ; A85 1,14 ; RXC1825 1,10 ; **ZW1215 1,61**. Sensibilité à la marge : au-dessus à R200 = 11/12 (marge 1,10), 8/12 (1,15), 6/12 (1,20), 2/12 (1,30).

**C1 : NON** (R200 : 2/12 < 10/12). Aux quatre rayons ≤ R500 : OUI (12/12, les deux β).

Diagnostic supplémentaire : en appliquant aux amas les règles de contradiction de C3, 5 amas sont du type « à la loi, polarisable instable, NP stable » à R200 (A2029, A2142, A2255, A2319, A85 ; les deux β). Pour ZW1215 et A644 E'(1)_φ est à moins d'une pen_ret de zéro (sensible à ρ̄_c et à la pente de f_gas).

### C2 — niveau

M_dyn/M_HSE = (f_gas + f_*)/(f_b,cos Y_b), f_b,cos = 0,156, Y_b = 0,94 (R500) / 0,96 (R200).

| cluster | M500 [1e14] | ratio R500 | ratio R200 | M_law/M_obs(R500) beta=0 |
|---|---|---|---|---|
| A1644 | 3.48 | 0.955 | 0.908 | 0.691 |
| A1795 | 4.63 | 1.030 | 1.028 | 0.689 |
| A2029 | 8.65 | 1.043 | 1.082 | 0.639 |
| A2142 | 8.95 | 1.159 | 1.189 | 0.668 |
| A2255 | 5.26 | 1.125 | 1.042 | 0.709 |
| A2319 | 7.31 | 1.371 | 1.649 | 0.764 |
| A3158 | 4.26 | 1.071 | 1.102 | 0.714 |
| A3266 | 8.80 | 0.982 | 0.788 | 0.613 |
| A644 | 5.66 | 0.982 | 0.995 | 0.651 |
| A85 | 5.65 | 1.105 | 1.128 | 0.699 |
| RXC1825 | 4.08 | 0.989 | 1.102 | 0.685 |
| ZW1215 | 7.66 | 0.805 | 0.681 | 0.555 |

- R500 : **1,051 ± 0,137** (médiane 1,037) ; sans A2319 (forte pression non thermique, α500 = 44 %) 1,022 ± 0,098.
- R200 : **1,058 ± 0,237** (médiane 1,062) ; sans A2319 1,004 ± 0,154.
- Pente vs log M (par dex) : +0,16 ± 0,30 (R500), −0,23 ± 0,53 (R200) : compatibles avec 0.
- Si la loi s'appliquait (β = 0) : M_loi/M_HSE(R500) = **0,673 ± 0,054** (l'article annonce 1,05 ± 0,14 et 0,67 ± 0,05 : reproduit).

**C2 : OUI** (les deux moyennes dans [0,9 ; 1,15]). Remarque : C2 ne contient aucun ingrédient GKR (c'est la clôture baryonique f_gas + f_* ≈ f_b Y_b, identique en ΛCDM) ; il teste la cohérence de la phase NP avec la fraction cosmique, pas la v26 elle-même.

## 4. Groupes (Gastaldello+07, 16 groupes)

### Hypothèses de V
- NFW : r_s = r_D/c_D, M(r) = M_D m(r/r_s)/m(c_D). Le fichier ne donne pas z ; le contrôle M_D/(Δρ_c,0 (4π/3) r_D³) vaut 1,003–1,081 (RXJ1159 1,081, A2717 1,048…), ce qui correspond à E²(z) : Δ est relatif à ρ_crit(z). V utilise le ρ_crit(z) impliqué par (Δ, r_D, M_D) pour R500/R200 (référence) ; le cas ρ_crit,0 (`groups_out_z0_nfw.md`) donne des M500 plus grands de ≤ 2 % et les mêmes conclusions.
- Masse totale = NFW publié (protocole). Sensibilité : NFW = composante sombre seule + étoiles ajoutées (`groups_out_implied_nfw_plus_stars.md`).
- Gaz : f_gas(r) = f_D (r/r_D)^β, β ∈ {0 ; 0,4} ; galaxie centrale Hernquist, M_* = Υ_K L_K, Υ_K ∈ {0,6 ; 1,0}, R_e = 4 kpc (M_*/1e11)^0,8 × {0,67 ; 1,5} ; 8 variantes.
- Avertissement données : l'en-tête du CSV signale une extraction ar5iv « UNRELIABLE », colonnes « to be checked ». Non vérifié par V (pas d'accès web).

### Types de contradiction (règles du protocole)
- A : « au-dessus » et NP instable ; L : « à la loi », P instable et NP stable ; B : « au-dessous », P stable et NP instable.

### Group NFW conversion (rho_crit: implied, h = 0.7)

| group | Delta | c_D | r_D | M_D/(Delta rho_c 4pi/3 r_D^3) | c200 | R200 | M200 [1e13] | c500 | R500 [kpc] | M500 [1e13] | r_D/R500 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| NGC5044 | 1250 | 3.8 | 295 | 1.012 | 8.41 | 653 | 3.21 | 5.71 | 443 | 2.51 | 0.67 |
| NGC1550 | 2500 | 4.5 | 215 | 1.003 | 13.00 | 621 | 2.74 | 8.96 | 428 | 2.24 | 0.50 |
| NGC2563 | 2500 | 2.4 | 185 | 1.020 | 7.48 | 577 | 2.23 | 5.05 | 389 | 1.72 | 0.48 |
| A262 | 2500 | 2.1 | 292 | 1.013 | 6.68 | 929 | 9.24 | 4.48 | 624 | 6.99 | 0.47 |
| NGC533 | 1250 | 6.1 | 262 | 1.015 | 13.02 | 559 | 2.02 | 8.97 | 385 | 1.65 | 0.68 |
| MKW4 | 1250 | 4.3 | 353 | 1.025 | 9.42 | 773 | 5.40 | 6.42 | 527 | 4.27 | 0.67 |
| IC1860 | 1250 | 3.2 | 319 | 1.021 | 7.20 | 718 | 4.30 | 4.85 | 483 | 3.29 | 0.66 |
| NGC5129 | 1250 | 5.2 | 226 | 1.022 | 11.22 | 488 | 1.35 | 7.69 | 334 | 1.09 | 0.68 |
| NGC4325 | 2500 | 2.8 | 208 | 1.030 | 8.55 | 635 | 3.00 | 5.80 | 431 | 2.35 | 0.48 |
| ESO5520200 | 1250 | 2.5 | 422 | 1.030 | 5.77 | 974 | 10.85 | 3.85 | 649 | 8.03 | 0.65 |
| AWM4 | 1250 | 3.0 | 465 | 1.031 | 6.79 | 1053 | 13.70 | 4.56 | 707 | 10.39 | 0.66 |
| ESO3060170 | 2500 | 2.1 | 343 | 1.039 | 6.68 | 1091 | 15.37 | 4.48 | 732 | 11.63 | 0.47 |
| RGH80 | 500 | 5.1 | 397 | 1.038 | 7.55 | 588 | 2.40 | 5.10 | 397 | 1.85 | 1.00 |
| MS0116 | 1250 | 2.0 | 405 | 1.040 | 4.74 | 961 | 10.50 | 3.13 | 633 | 7.51 | 0.64 |
| A2717 | 500 | 3.0 | 710 | 1.048 | 4.56 | 1080 | 15.04 | 3.00 | 710 | 10.68 | 1.00 |
| RXJ1159 | 500 | 5.6 | 584 | 1.081 | 8.26 | 862 | 7.87 | 5.60 | 584 | 6.13 | 1.00 |

### Groups: per (group, radius) over the 8 variants

obs counts a/l/b = above/law/below; NPs, Ps = number of variants with NP (resp. P) stable; contr = variants in contradiction (types).

| group | M500 [1e13] | r/R500 | r [kpc] | M_obs/M_law min–max | a/l/b | NPs | Ps | Delta_d<0 | Delta_phi<0 | contr (types) | robust |
|---|---|---|---|---|---|---|---|---|---|---|---|
| NGC5129 | 1.09 | 0.05 | 17 | 0.84–1.45 | 2/6/0 | 3 | 8 | 6 | 8 | 0 () |  |
| NGC5129 | 1.09 | 0.1 | 33 | 1.24–1.90 | 7/1/0 | 8 | 8 | 2 | 8 | 0 () |  |
| NGC5129 | 1.09 | 0.2 | 67 | 1.46–2.03 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC5129 | 1.09 | 0.5 | 167 | 1.29–1.53 | 7/1/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC5129 | 1.09 | 1.0 | 334 | 0.91–1.05 | 0/8/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC533 | 1.65 | 0.05 | 19 | 1.17–2.02 | 6/2/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC533 | 1.65 | 0.1 | 39 | 1.61–2.49 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC533 | 1.65 | 0.2 | 77 | 1.80–2.49 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC533 | 1.65 | 0.5 | 193 | 1.49–1.75 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC533 | 1.65 | 1.0 | 385 | 1.02–1.17 | 0/8/0 | 8 | 8 | 0 | 2 | 0 () |  |
| NGC2563 | 1.72 | 0.05 | 19 | 1.06–1.65 | 6/2/0 | 2 | 8 | 7 | 8 | 4 (A) |  |
| NGC2563 | 1.72 | 0.1 | 39 | 1.73–2.47 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC2563 | 1.72 | 0.2 | 78 | 2.22–2.91 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC2563 | 1.72 | 0.5 | 195 | 2.08–2.33 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC2563 | 1.72 | 1.0 | 389 | 1.43–1.71 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| RGH80 | 1.85 | 0.05 | 20 | 0.73–1.27 | 0/7/1 | 0 | 8 | 8 | 8 | 1 (B) |  |
| RGH80 | 1.85 | 0.1 | 40 | 1.08–1.72 | 4/4/0 | 7 | 8 | 5 | 8 | 0 () |  |
| RGH80 | 1.85 | 0.2 | 79 | 1.26–1.83 | 7/1/0 | 8 | 8 | 0 | 8 | 0 () |  |
| RGH80 | 1.85 | 0.5 | 199 | 1.09–1.32 | 2/6/0 | 8 | 8 | 0 | 4 | 0 () |  |
| RGH80 | 1.85 | 1.0 | 397 | 0.81–0.84 | 0/8/0 | 8 | 8 | 0 | 0 | 0 () |  |
| NGC1550 | 2.24 | 0.05 | 21 | 2.16–3.42 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC1550 | 2.24 | 0.1 | 43 | 2.69–3.90 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC1550 | 2.24 | 0.2 | 86 | 2.61–3.33 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC1550 | 2.24 | 0.5 | 214 | 1.88–1.96 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC1550 | 2.24 | 1.0 | 428 | 1.12–1.31 | 2/6/0 | 8 | 8 | 0 | 0 | 0 () |  |
| NGC4325 | 2.35 | 0.05 | 22 | 1.55–2.39 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC4325 | 2.35 | 0.1 | 43 | 2.28–3.26 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC4325 | 2.35 | 0.2 | 86 | 2.58–3.30 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC4325 | 2.35 | 0.5 | 215 | 2.11–2.25 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC4325 | 2.35 | 1.0 | 431 | 1.33–1.58 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC5044 | 2.51 | 0.05 | 22 | 1.40–2.22 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC5044 | 2.51 | 0.1 | 44 | 2.04–3.01 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC5044 | 2.51 | 0.2 | 89 | 2.28–3.06 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC5044 | 2.51 | 0.5 | 221 | 1.87–2.08 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| NGC5044 | 2.51 | 1.0 | 443 | 1.25–1.39 | 4/4/0 | 8 | 8 | 0 | 2 | 0 () |  |
| IC1860 | 3.29 | 0.05 | 24 | 1.19–1.92 | 6/2/0 | 6 | 8 | 2 | 8 | 0 () |  |
| IC1860 | 3.29 | 0.1 | 48 | 1.81–2.69 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| IC1860 | 3.29 | 0.2 | 97 | 2.14–2.89 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| IC1860 | 3.29 | 0.5 | 242 | 1.87–2.09 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| IC1860 | 3.29 | 1.0 | 483 | 1.28–1.43 | 6/2/0 | 8 | 8 | 0 | 0 | 0 () |  |
| MKW4 | 4.27 | 0.05 | 26 | 1.41–2.40 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| MKW4 | 4.27 | 0.1 | 53 | 1.95–2.99 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| MKW4 | 4.27 | 0.2 | 105 | 2.13–2.90 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| MKW4 | 4.27 | 0.5 | 263 | 1.73–1.93 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| MKW4 | 4.27 | 1.0 | 527 | 1.15–1.28 | 0/8/0 | 8 | 8 | 0 | 0 | 0 () |  |
| RXJ1159 | 6.13 | 0.05 | 29 | 1.39–2.43 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| RXJ1159 | 6.13 | 0.1 | 58 | 1.96–3.13 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| RXJ1159 | 6.13 | 0.2 | 117 | 2.22–3.20 | 8/0/0 | 8 | 8 | 0 | 7 | 0 () |  |
| RXJ1159 | 6.13 | 0.5 | 292 | 1.87–2.26 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| RXJ1159 | 6.13 | 1.0 | 584 | 1.37–1.42 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| A262 | 6.99 | 0.05 | 31 | 1.77–2.78 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| A262 | 6.99 | 0.1 | 62 | 2.47–3.55 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| A262 | 6.99 | 0.2 | 125 | 2.67–3.36 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| A262 | 6.99 | 0.5 | 312 | 2.13–2.22 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| A262 | 6.99 | 1.0 | 624 | 1.34–1.58 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| MS0116 | 7.51 | 0.05 | 32 | 1.26–1.98 | 7/1/0 | 7 | 8 | 2 | 8 | 0 () |  |
| MS0116 | 7.51 | 0.1 | 63 | 2.09–3.04 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| MS0116 | 7.51 | 0.2 | 127 | 2.73–3.65 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| MS0116 | 7.51 | 0.5 | 316 | 2.65–2.95 | 8/0/0 | 8 | 8 | 0 | 6 | 0 () |  |
| MS0116 | 7.51 | 1.0 | 633 | 1.91–2.14 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| ESO5520200 | 8.03 | 0.05 | 32 | 1.31–2.14 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| ESO5520200 | 8.03 | 0.1 | 65 | 2.02–3.02 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| ESO5520200 | 8.03 | 0.2 | 130 | 2.46–3.32 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| ESO5520200 | 8.03 | 0.5 | 325 | 2.22–2.47 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| ESO5520200 | 8.03 | 1.0 | 649 | 1.55–1.74 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| AWM4 | 10.39 | 0.05 | 35 | 1.82–2.97 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| AWM4 | 10.39 | 0.1 | 71 | 2.59–3.89 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| AWM4 | 10.39 | 0.2 | 141 | 2.87–3.86 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| AWM4 | 10.39 | 0.5 | 354 | 2.38–2.61 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| AWM4 | 10.39 | 1.0 | 707 | 1.60–1.77 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| A2717 | 10.68 | 0.05 | 36 | 1.38–2.28 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| A2717 | 10.68 | 0.1 | 71 | 1.95–3.09 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| A2717 | 10.68 | 0.2 | 142 | 2.16–3.10 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| A2717 | 10.68 | 0.5 | 355 | 1.83–2.16 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| A2717 | 10.68 | 1.0 | 710 | 1.38–1.40 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| ESO3060170 | 11.63 | 0.05 | 37 | 2.01–3.20 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| ESO3060170 | 11.63 | 0.1 | 73 | 2.85–4.12 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| ESO3060170 | 11.63 | 0.2 | 146 | 3.15–3.99 | 8/0/0 | 8 | 8 | 0 | 8 | 0 () |  |
| ESO3060170 | 11.63 | 0.5 | 366 | 2.56–2.69 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |
| ESO3060170 | 11.63 | 1.0 | 732 | 1.62–1.93 | 8/0/0 | 8 | 8 | 0 | 0 | 0 () |  |

Robust contradictions (all 8 variants): 0 pairs, 0 groups

Pairs in contradiction in at least one variant: 2 pairs, 2 groups
Contradiction type counts over all (group, radius, variant): {'A': 4, 'B': 1}

### C4: transition mass

Group 'good' = above AND NP stable at all 5 radii.

| group | M500 [1e13] | good in n/8 variants | radii above (min over variants) | radii NP-stable (min over variants) |
|---|---|---|---|---|
| NGC5129 | 1.09 | 0/8 | 1/5 | 4/5 |
| NGC533 | 1.65 | 0/8 | 3/5 | 5/5 |
| NGC2563 | 1.72 | 2/8 | 4/5 | 4/5 |
| RGH80 | 1.85 | 0/8 | 0/5 | 3/5 |
| NGC1550 | 2.24 | 2/8 | 4/5 | 5/5 |
| NGC4325 | 2.35 | 8/8 | 5/5 | 5/5 |
| NGC5044 | 2.51 | 4/8 | 4/5 | 5/5 |
| IC1860 | 3.29 | 5/8 | 3/5 | 4/5 |
| MKW4 | 4.27 | 0/8 | 4/5 | 5/5 |
| RXJ1159 | 6.13 | 8/8 | 5/5 | 5/5 |
| A262 | 6.99 | 8/8 | 5/5 | 5/5 |
| MS0116 | 7.51 | 7/8 | 4/5 | 4/5 |
| ESO5520200 | 8.03 | 8/8 | 5/5 | 5/5 |
| AWM4 | 10.39 | 8/8 | 5/5 | 5/5 |
| A2717 | 10.68 | 8/8 | 5/5 | 5/5 |
| ESO3060170 | 11.63 | 8/8 | 5/5 | 5/5 |

Threshold (all 8 variants): highest-mass failing group M500 = 7.51e13; all groups above 8.03e13 are good

Threshold (at least one variant): highest-mass failing group M500 = 4.27e13; all groups above 6.13e13 are good

Per-variant threshold (lowest M500 above which every group is good):
- beta=0.0, Y_K=0.6, Re x0.67: last failing M500 = 4.27e13, threshold = 6.13e13
- beta=0.0, Y_K=0.6, Re x1.5: last failing M500 = 4.27e13, threshold = 6.13e13
- beta=0.0, Y_K=1.0, Re x0.67: last failing M500 = 7.51e13, threshold = 8.03e13
- beta=0.0, Y_K=1.0, Re x1.5: last failing M500 = 4.27e13, threshold = 6.13e13
- beta=0.4, Y_K=0.6, Re x0.67: last failing M500 = 4.27e13, threshold = 6.13e13
- beta=0.4, Y_K=0.6, Re x1.5: last failing M500 = 4.27e13, threshold = 6.13e13
- beta=0.4, Y_K=1.0, Re x0.67: last failing M500 = 4.27e13, threshold = 6.13e13
- beta=0.4, Y_K=1.0, Re x1.5: last failing M500 = 4.27e13, threshold = 6.13e13

NP stability alone (all radii, all variants):
- NGC5129 (M500 1.09e13): NP unstable at [0.05] R500 in 5 (radius,variant) cases
- NGC2563 (M500 1.72e13): NP unstable at [0.05] R500 in 6 (radius,variant) cases
- RGH80 (M500 1.85e13): NP unstable at [0.05, 0.1] R500 in 9 (radius,variant) cases
- IC1860 (M500 3.29e13): NP unstable at [0.05] R500 in 2 (radius,variant) cases
- MS0116 (M500 7.51e13): NP unstable at [0.05] R500 in 1 (radius,variant) cases

### Lecture C3
- **0 contradiction robuste** (8/8 variantes). Non robustes : NGC2563 à 0,05 R500 (type A, 4/8 variantes : au-dessus mais NP instable, cuspide NFW dense ρ_d ≈ 7e6 M☉/kpc³ et q_d ≈ 0,7–0,9 a0) ; RGH80 à 0,05 R500 (type B, 1/8 : Υ_K = 1, R_e × 0,67).
- Aucun point de type L : E'(1)_φ ≤ 0 pour les 16 × 5 × 8 points (l'état polarisable est stable partout dans les groupes) ; la plupart des points sont donc dans la fenêtre d'hystérésis (NP et P stables), où les règles ne peuvent pas produire de contradiction.
- Cohérence positive : les points où NP est instable (0,05–0,1 R500 de NGC5129, RGH80, NGC2563, IC1860, MS0116) sont presque tous « à la loi » (ratio 0,73–1,27), comme l'impose la v26.
- Sensibilité « NFW = sombre + étoiles » : 0 contradiction, même non robuste ; NP stable à tous les rayons pour tous les groupes.
- Δ_φ < 0 (phase polarisable préférée avec la charge fantôme) à 0,05–0,2 R500 dans tous les groupes jusqu'à 1,2e14 ; Δ_d < 0 seulement au centre des groupes légers (NGC5129, NGC2563, RGH80, IC1860, MS0116).

**C3 : OUI** (0 contradiction robuste ; ≤ 2 groupes touchés même en non robuste).

### Lecture C4
- Critère strict (au-dessus ET NP stable aux 5 rayons) : le dernier groupe en échec est MKW4 (M500 = 4,3e13, « à la loi » à R500 dans 8/8 variantes, ratio 1,14–1,27) — ou MS0116 (7,5e13) pour la variante Υ_K = 1, R_e × 0,67, β = 0. Seuil : **6,1e13** (7 variantes sur 8) / **8,0e13** (8/8). Les échecs au-dessus de 2,5e13 viennent surtout du ratio ≤ 1,3 à R500 (NGC5044, IC1860, MKW4) ; s'y ajoutent, à 0,05 R500, un ratio « à la loi » avec NP instable pour IC1860 (2/8) et MS0116 (1/8).
- En se limitant à r ≤ 0,5 R500 : tous les groupes ≥ 2,2e13 sont bons dans 8/8 variantes sauf IC1860 (6/8) et MS0116 (7/8) ; NGC533 (1,65e13) 6/8.
- Stabilité NP seule : instable seulement à 0,05–0,1 R500 et pour M500 ≤ 3,3e13 (NGC5129 1,1e13, NGC2563 1,7e13, RGH80 1,85e13, IC1860 3,3e13), plus MS0116 (7,5e13) dans 1/8 variante. NGC533, NGC1550, NGC4325, NGC5044 (1,65–2,5e13) sont NP stables partout.
- **C4** : le seuil « au-dessus » (6–8e13) est **incompatible** avec le seuil de sélection 1–2,5e13 ; le seuil de stabilité NP (~2–3,3e13, IC1860 en bord) est **compatible au bord haut**. Avec seulement 16 groupes et une marge de 30 %, le seuil « au-dessus » est fixé par la marge à R500 plus que par la physique de sélection.

## 5. Erreurs, ambiguïtés et faiblesses du protocole

1. **Formules** : E'(0), E'(1), Δ exacts ; rapports de pénalité 1 : ½ : ¼ corrects (12,6 et 6,3 sont des arrondis de 12,55 et 6,275, sans effet). Aucune erreur de formule.
2. **C1 à R200 teste la marge, pas l'état** : avec la loi v26 (a0 = 3493), M_loi/M_obs ≈ 0,82 à R200 ; le critère « au-dessus » (> 1,3) y échoue pour 10/12 amas alors que tous sont NP stables (Δ_d > 0, E'(0) ≫ 0). En phase NP la charge est libre : être à moins de 30 % de la loi n'y est pas interdit. Le NON global repose entièrement sur ce point.
3. **Incohérence interne C1/C3** : appliquées aux amas, les règles de contradiction de C3 marquent 5 amas à R200 (type L). Le type L lui-même est discutable : si P est instable et NP stable, la v26 prédit NP, où la charge est libre ; tomber près de la loi est une coïncidence permise, pas une contradiction (sauf à exiger « charge de données ≈ fantôme » de façon chiffrée, ce que le protocole ne fait pas).
4. **Type B** : l'article admet des écarts sous la loi par épuisement de la charge (r_ex) ; « au-dessous » avec P stable n'est une contradiction qu'en deçà de r_ex. Sans effet ici (1 point non robuste).
5. **Fenêtre d'hystérésis** : dans les groupes, P est stable à tous les points, et NP presque partout ; la plupart des points tombent dans la fenêtre où l'état dépend de l'histoire. C3 est donc peu contraignant par construction.
6. **Δ des groupes de Gastaldello** : relatif à ρ_crit(z) (retrouvé par cohérence, E² jusqu'à 1,08) ; z absent du fichier, non précisé dans le protocole. Effet ≤ 2 % sur M500.
7. **« Masse totale = NFW publié »** : si le NFW de Gastaldello est la composante sombre seule (ajustements NFW + étoiles), M_obs doit inclure la galaxie centrale ; cela supprime les contradictions non robustes et rend tous les groupes NP stables. À vérifier sur l'article source.
8. **Baryons X-COP** : le protocole fixe f_* = 0,012/0,010 mais aucun profil ; V a ajouté BCG + satellites qui suivent le NFW (voir §3). Le fichier `author_xcop_12_clusters.csv` du même dossier donne d'autres f_gas500 (ex. A1644 0,132 contre 0,128) et f_*500 = 0,012–0,017 : les deux sources ne concordent pas ; V a suivi le protocole (`xcop_eckert19.csv`, f_* = 0,012).
9. **ρ̄_c = 0,26 ρ_crit** : plausible (Ω_m − Ω_b ≈ 0,25–0,26 pour h = 0,7) ; la pénalité est négligeable devant les termes en q² dans les amas, sauf pour le signe de E'(1)_φ de ZW1215 et A644 à R200.
10. **C2** ne contient aucun ingrédient GKR (clôture baryonique) : il n'est pas discriminant.
11. Le CSV de Gastaldello est signalé comme extraction non fiable dans son en-tête ; tout le bloc groupes en dépend.

## 6. Verdict global

- C1 **NON** (12/12 jusqu'à R500 ; 2/12 à R200, par la marge 1,3), C2 **OUI**, C3 **OUI**, C4 seuil « au-dessus » **incompatible** (6–8e13) mais stabilité NP **compatible** (~2–3e13).
- **Verdict global selon la règle fixée : NON**, entièrement dû à C1 à R200. Si R200 était exclu, ou si C1 ne demandait que la stabilité NP, le verdict serait OUI (C1–C3).

## Annexe — table X-COP complète (β = 0 puis β = 0,4)

### X-COP, beta = 0.0

| cluster | radius | r [kpc] | M_b/M_obs | M_obs/M_law | obs | q_d/a0 | E'(0)_d | NP stable | q_phi/a0 | E'(1)_phi | P stable | Delta_d | Delta_phi |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A1644 | 0.1R500 | 105 | 0.239 | 1.43 | above | 0.62 | 6.52e+10 | Y | 0.371 | -1.84e+10 | Y | 2.23e+10 | -2.87e+09 |
| A1644 | 0.2R500 | 211 | 0.170 | 1.69 | above | 0.61 | 8.87e+10 | Y | 0.308 | -7.63e+09 | Y | 4.71e+10 | 3.07e+09 |
| A1644 | 0.5R500 | 527 | 0.145 | 1.66 | above | 0.48 | 5.69e+10 | Y | 0.255 | -1.95e+09 | Y | 3.12e+10 | 5.38e+09 |
| A1644 | R500 | 1054 | 0.140 | 1.45 | above | 0.33 | 2.66e+10 | Y | 0.213 | -5.18e+08 | Y | 1.42e+10 | 4.60e+09 |
| A1644 | R200 | 1778 | 0.136 | 1.24 | law | 0.23 | 1.19e+10 | Y | 0.175 | -1.56e+08 | Y | 6.15e+09 | 3.32e+09 |
| A1795 | 0.1R500 | 115 | 0.182 | 2.43 | above | 1.74 | forced | Y | 0.488 | -1.76e+10 | Y | inf | 9.21e+09 |
| A1795 | 0.2R500 | 231 | 0.162 | 2.37 | above | 1.34 | forced | Y | 0.417 | -5.33e+09 | Y | inf | 1.43e+10 |
| A1795 | 0.5R500 | 576 | 0.153 | 1.92 | above | 0.72 | 1.64e+11 | Y | 0.314 | -6.34e+08 | Y | 1.05e+11 | 1.05e+10 |
| A1795 | R500 | 1153 | 0.151 | 1.45 | above | 0.36 | 3.35e+10 | Y | 0.231 | -1.05e+08 | Y | 1.85e+10 | 5.93e+09 |
| A1795 | R200 | 1755 | 0.154 | 1.16 | law | 0.22 | 1.16e+10 | Y | 0.186 | -5.56e+07 | Y | 6.09e+09 | 3.85e+09 |
| A2029 | 0.1R500 | 142 | 0.172 | 2.65 | above | 2.03 | forced | Y | 0.503 | -1.19e+10 | Y | inf | 1.66e+10 |
| A2029 | 0.2R500 | 285 | 0.159 | 2.53 | above | 1.57 | forced | Y | 0.441 | -2.22e+09 | Y | inf | 1.97e+10 |
| A2029 | 0.5R500 | 712 | 0.154 | 2.05 | above | 0.86 | 2.77e+11 | Y | 0.340 | 5.93e+08 | N | 1.93e+11 | 1.37e+10 |
| A2029 | R500 | 1423 | 0.153 | 1.57 | above | 0.44 | 5.20e+10 | Y | 0.254 | 3.82e+08 | N | 2.98e+10 | 7.66e+09 |
| A2029 | R200 | 2173 | 0.162 | 1.23 | law | 0.27 | 1.76e+10 | Y | 0.209 | 2.16e+08 | N | 9.46e+09 | 5.14e+09 |
| A2142 | 0.1R500 | 142 | 0.194 | 2.28 | above | 1.59 | forced | Y | 0.485 | -1.28e+10 | Y | inf | 1.38e+10 |
| A2142 | 0.2R500 | 285 | 0.177 | 2.23 | above | 1.32 | forced | Y | 0.433 | -2.74e+09 | Y | inf | 1.84e+10 |
| A2142 | 0.5R500 | 712 | 0.171 | 1.89 | above | 0.81 | 2.24e+11 | Y | 0.349 | 7.21e+08 | N | 1.51e+11 | 1.45e+10 |
| A2142 | R500 | 1424 | 0.170 | 1.50 | above | 0.45 | 5.41e+10 | Y | 0.270 | 5.95e+08 | N | 3.11e+10 | 8.86e+09 |
| A2142 | R200 | 2224 | 0.178 | 1.19 | law | 0.28 | 1.92e+10 | Y | 0.224 | 3.67e+08 | N | 1.04e+10 | 6.03e+09 |
| A2255 | 0.1R500 | 120 | 0.236 | 1.52 | above | 0.70 | 1.08e+11 | Y | 0.388 | -1.69e+10 | Y | 5.32e+10 | 1.20e+08 |
| A2255 | 0.2R500 | 239 | 0.186 | 1.69 | above | 0.68 | 1.22e+11 | Y | 0.337 | -6.67e+09 | Y | 7.09e+10 | 6.20e+09 |
| A2255 | 0.5R500 | 598 | 0.168 | 1.61 | above | 0.53 | 7.55e+10 | Y | 0.290 | -1.27e+09 | Y | 4.33e+10 | 8.20e+09 |
| A2255 | R500 | 1196 | 0.165 | 1.41 | above | 0.38 | 3.57e+10 | Y | 0.246 | -8.17e+07 | Y | 1.96e+10 | 6.76e+09 |
| A2255 | R200 | 2033 | 0.156 | 1.23 | law | 0.26 | 1.62e+10 | Y | 0.202 | 8.99e+07 | N | 8.59e+09 | 4.69e+09 |
| A2319 | 0.1R500 | 135 | 0.220 | 2.29 | above | 2.03 | forced | Y | 0.562 | -1.02e+10 | Y | inf | 2.55e+10 |
| A2319 | 0.2R500 | 269 | 0.207 | 2.16 | above | 1.53 | forced | Y | 0.494 | -6.69e+07 | Y | inf | 2.75e+10 |
| A2319 | 0.5R500 | 673 | 0.202 | 1.73 | above | 0.80 | 2.21e+11 | Y | 0.379 | 1.62e+09 | N | 1.49e+11 | 1.78e+10 |
| A2319 | R500 | 1346 | 0.201 | 1.31 | above | 0.40 | 4.08e+10 | Y | 0.280 | 7.46e+08 | N | 2.30e+10 | 9.60e+09 |
| A2319 | R200 | 2040 | 0.247 | 0.94 | law | 0.23 | 1.24e+10 | Y | 0.246 | 5.20e+08 | N | 6.59e+09 | 7.35e+09 |
| A3158 | 0.1R500 | 112 | 0.207 | 1.93 | above | 1.12 | forced | Y | 0.438 | -1.88e+10 | Y | inf | 2.86e+09 |
| A3158 | 0.2R500 | 225 | 0.173 | 2.01 | above | 0.96 | 3.95e+11 | Y | 0.377 | -6.71e+09 | Y | 2.91e+11 | 9.31e+09 |
| A3158 | 0.5R500 | 562 | 0.160 | 1.75 | above | 0.61 | 1.06e+11 | Y | 0.299 | -1.13e+09 | Y | 6.37e+10 | 8.96e+09 |
| A3158 | R500 | 1123 | 0.157 | 1.40 | above | 0.35 | 3.05e+10 | Y | 0.232 | -1.94e+08 | Y | 1.66e+10 | 5.88e+09 |
| A3158 | R200 | 1766 | 0.165 | 1.11 | law | 0.22 | 1.13e+10 | Y | 0.192 | -5.60e+07 | Y | 5.89e+09 | 4.12e+09 |
| A3266 | 0.1R500 | 143 | 0.178 | 2.12 | above | 1.14 | forced | Y | 0.409 | -1.38e+10 | Y | inf | 5.16e+09 |
| A3266 | 0.2R500 | 286 | 0.154 | 2.19 | above | 1.02 | forced | Y | 0.364 | -4.66e+09 | Y | inf | 1.03e+10 |
| A3266 | 0.5R500 | 715 | 0.146 | 1.96 | above | 0.72 | 1.61e+11 | Y | 0.305 | -3.63e+08 | Y | 1.03e+11 | 1.02e+10 |
| A3266 | R500 | 1430 | 0.144 | 1.63 | above | 0.45 | 5.46e+10 | Y | 0.248 | 2.28e+08 | N | 3.14e+10 | 7.21e+09 |
| A3266 | R200 | 2325 | 0.118 | 1.52 | above | 0.30 | 2.29e+10 | Y | 0.187 | 1.28e+08 | N | 1.24e+10 | 4.08e+09 |
| A644 | 0.1R500 | 123 | 0.166 | 2.81 | above | 2.27 | forced | Y | 0.515 | -1.49e+10 | Y | inf | 1.51e+10 |
| A644 | 0.2R500 | 246 | 0.151 | 2.65 | above | 1.65 | forced | Y | 0.440 | -3.67e+09 | Y | inf | 1.82e+10 |
| A644 | 0.5R500 | 615 | 0.145 | 2.08 | above | 0.82 | 2.40e+11 | Y | 0.324 | -1.52e+08 | Y | 1.63e+11 | 1.17e+10 |
| A644 | R500 | 1230 | 0.144 | 1.54 | above | 0.39 | 4.00e+10 | Y | 0.233 | 1.45e+07 | N | 2.24e+10 | 6.17e+09 |
| A644 | R200 | 1847 | 0.149 | 1.21 | law | 0.24 | 1.34e+10 | Y | 0.188 | -8.30e+06 | Y | 7.09e+09 | 3.99e+09 |
| A85 | 0.1R500 | 124 | 0.197 | 2.15 | above | 1.39 | forced | Y | 0.464 | -1.65e+10 | Y | inf | 7.87e+09 |
| A85 | 0.2R500 | 247 | 0.173 | 2.15 | above | 1.15 | forced | Y | 0.405 | -5.09e+09 | Y | inf | 1.34e+10 |
| A85 | 0.5R500 | 618 | 0.164 | 1.82 | above | 0.69 | 1.47e+11 | Y | 0.320 | -4.12e+08 | Y | 9.28e+10 | 1.11e+10 |
| A85 | R500 | 1235 | 0.162 | 1.43 | above | 0.38 | 3.71e+10 | Y | 0.245 | 7.81e+07 | N | 2.06e+10 | 6.86e+09 |
| A85 | R200 | 1921 | 0.169 | 1.14 | law | 0.24 | 1.33e+10 | Y | 0.201 | 7.53e+07 | N | 7.03e+09 | 4.67e+09 |
| RXC1825 | 0.1R500 | 110 | 0.191 | 2.12 | above | 1.28 | forced | Y | 0.443 | -1.91e+10 | Y | inf | 3.08e+09 |
| RXC1825 | 0.2R500 | 221 | 0.160 | 2.18 | above | 1.06 | forced | Y | 0.378 | -6.77e+09 | Y | inf | 9.35e+09 |
| RXC1825 | 0.5R500 | 552 | 0.148 | 1.86 | above | 0.64 | 1.20e+11 | Y | 0.293 | -1.21e+09 | Y | 7.36e+10 | 8.51e+09 |
| RXC1825 | R500 | 1105 | 0.145 | 1.46 | above | 0.35 | 3.10e+10 | Y | 0.223 | -2.67e+08 | Y | 1.70e+10 | 5.35e+09 |
| RXC1825 | R200 | 1719 | 0.165 | 1.10 | law | 0.21 | 1.08e+10 | Y | 0.190 | -1.13e+08 | Y | 5.65e+09 | 3.98e+09 |
| ZW1215 | 0.1R500 | 136 | 0.155 | 2.29 | above | 1.16 | forced | Y | 0.386 | -1.44e+10 | Y | inf | 2.44e+09 |
| ZW1215 | 0.2R500 | 272 | 0.129 | 2.42 | above | 1.03 | forced | Y | 0.336 | -5.36e+09 | Y | inf | 7.43e+09 |
| ZW1215 | 0.5R500 | 679 | 0.120 | 2.18 | above | 0.72 | 1.62e+11 | Y | 0.277 | -9.01e+08 | Y | 1.04e+11 | 7.80e+09 |
| ZW1215 | R500 | 1358 | 0.118 | 1.80 | above | 0.45 | 5.39e+10 | Y | 0.224 | -8.60e+07 | Y | 3.09e+10 | 5.58e+09 |
| ZW1215 | R200 | 2200 | 0.102 | 1.61 | above | 0.30 | 2.19e+10 | Y | 0.171 | 5.35e+05 | N | 1.19e+10 | 3.33e+09 |

C1 summary (count of 12 clusters):

| radius | above | NP stable | above AND NP stable | M_obs/M_law mean ± std [min, max] |
|---|---|---|---|---|
| 0.1R500 | 12/12 | 12/12 | 12/12 | 2.17 ± 0.40 [1.43, 2.81] |
| 0.2R500 | 12/12 | 12/12 | 12/12 | 2.19 ± 0.29 [1.69, 2.65] |
| 0.5R500 | 12/12 | 12/12 | 12/12 | 1.88 ± 0.17 [1.61, 2.18] |
| R500 | 12/12 | 12/12 | 12/12 | 1.49 ± 0.13 [1.31, 1.80] |
| R200 | 2/12 | 12/12 | 2/12 | 1.22 ± 0.18 [0.94, 1.61] |

### X-COP, beta = 0.4

| cluster | radius | r [kpc] | M_b/M_obs | M_obs/M_law | obs | q_d/a0 | E'(0)_d | NP stable | q_phi/a0 | E'(1)_phi | P stable | Delta_d | Delta_phi |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A1644 | 0.1R500 | 105 | 0.162 | 1.81 | above | 0.68 | 9.22e+10 | Y | 0.315 | -1.58e+10 | Y | 4.01e+10 | -4.53e+09 |
| A1644 | 0.2R500 | 211 | 0.109 | 2.19 | above | 0.65 | 1.08e+11 | Y | 0.253 | -7.16e+09 | Y | 6.04e+10 | 1.04e+08 |
| A1644 | 0.5R500 | 527 | 0.114 | 1.91 | above | 0.49 | 6.21e+10 | Y | 0.229 | -2.26e+09 | Y | 3.46e+10 | 3.64e+09 |
| A1644 | R500 | 1054 | 0.140 | 1.45 | above | 0.33 | 2.67e+10 | Y | 0.213 | -6.52e+08 | Y | 1.42e+10 | 4.47e+09 |
| A1644 | R200 | 1778 | 0.136 | 1.24 | law | 0.23 | 1.19e+10 | Y | 0.175 | -1.56e+08 | Y | 6.15e+09 | 3.32e+09 |
| A1795 | 0.1R500 | 115 | 0.099 | 3.58 | above | 1.92 | forced | Y | 0.383 | -1.78e+10 | Y | inf | -1.24e+09 |
| A1795 | 0.2R500 | 231 | 0.096 | 3.27 | above | 1.45 | forced | Y | 0.336 | -7.06e+09 | Y | inf | 5.70e+09 |
| A1795 | 0.5R500 | 576 | 0.119 | 2.22 | above | 0.75 | 1.83e+11 | Y | 0.282 | -1.39e+09 | Y | 1.19e+11 | 7.61e+09 |
| A1795 | R500 | 1153 | 0.151 | 1.45 | above | 0.36 | 3.36e+10 | Y | 0.231 | -2.37e+08 | Y | 1.86e+10 | 5.80e+09 |
| A1795 | R200 | 1755 | 0.154 | 1.16 | law | 0.22 | 1.16e+10 | Y | 0.186 | -5.56e+07 | Y | 6.09e+09 | 3.85e+09 |
| A2029 | 0.1R500 | 142 | 0.087 | 4.09 | above | 2.23 | forced | Y | 0.386 | -1.43e+10 | Y | inf | 2.54e+09 |
| A2029 | 0.2R500 | 285 | 0.092 | 3.55 | above | 1.69 | forced | Y | 0.353 | -5.08e+09 | Y | inf | 9.03e+09 |
| A2029 | 0.5R500 | 712 | 0.120 | 2.38 | above | 0.90 | 3.17e+11 | Y | 0.306 | -4.19e+08 | Y | 2.26e+11 | 1.01e+10 |
| A2029 | R500 | 1423 | 0.153 | 1.57 | above | 0.44 | 5.20e+10 | Y | 0.254 | 2.66e+08 | N | 2.99e+10 | 7.54e+09 |
| A2029 | R200 | 2173 | 0.162 | 1.23 | law | 0.27 | 1.76e+10 | Y | 0.209 | 2.16e+08 | N | 9.46e+09 | 5.14e+09 |
| A2142 | 0.1R500 | 142 | 0.098 | 3.49 | above | 1.78 | forced | Y | 0.372 | -1.42e+10 | Y | inf | 1.38e+09 |
| A2142 | 0.2R500 | 285 | 0.102 | 3.14 | above | 1.44 | forced | Y | 0.346 | -5.34e+09 | Y | inf | 8.20e+09 |
| A2142 | 0.5R500 | 712 | 0.133 | 2.20 | above | 0.84 | 2.58e+11 | Y | 0.313 | -3.77e+08 | Y | 1.77e+11 | 1.07e+10 |
| A2142 | R500 | 1424 | 0.170 | 1.50 | above | 0.45 | 5.42e+10 | Y | 0.270 | 4.71e+08 | N | 3.12e+10 | 8.74e+09 |
| A2142 | R200 | 2224 | 0.178 | 1.19 | law | 0.28 | 1.92e+10 | Y | 0.224 | 3.67e+08 | N | 1.04e+10 | 6.03e+09 |
| A2255 | 0.1R500 | 120 | 0.144 | 2.05 | above | 0.78 | 1.59e+11 | Y | 0.315 | -1.46e+10 | Y | 9.01e+10 | -3.37e+09 |
| A2255 | 0.2R500 | 239 | 0.113 | 2.26 | above | 0.74 | 1.57e+11 | Y | 0.272 | -6.75e+09 | Y | 9.54e+10 | 1.64e+09 |
| A2255 | 0.5R500 | 598 | 0.131 | 1.87 | above | 0.56 | 8.41e+10 | Y | 0.260 | -1.81e+09 | Y | 4.90e+10 | 5.81e+09 |
| A2255 | R500 | 1196 | 0.165 | 1.41 | above | 0.38 | 3.58e+10 | Y | 0.246 | -2.17e+08 | Y | 1.97e+10 | 6.63e+09 |
| A2255 | R200 | 2033 | 0.156 | 1.23 | law | 0.26 | 1.62e+10 | Y | 0.202 | 8.99e+07 | N | 8.59e+09 | 4.69e+09 |
| A2319 | 0.1R500 | 135 | 0.107 | 3.68 | above | 2.33 | forced | Y | 0.429 | -1.57e+10 | Y | inf | 5.10e+09 |
| A2319 | 0.2R500 | 269 | 0.118 | 3.10 | above | 1.70 | forced | Y | 0.396 | -4.88e+09 | Y | inf | 1.29e+10 |
| A2319 | 0.5R500 | 673 | 0.156 | 2.02 | above | 0.85 | 2.62e+11 | Y | 0.340 | 1.53e+08 | N | 1.81e+11 | 1.32e+10 |
| A2319 | R500 | 1346 | 0.201 | 1.31 | above | 0.40 | 4.09e+10 | Y | 0.280 | 6.10e+08 | N | 2.31e+10 | 9.47e+09 |
| A2319 | R200 | 2040 | 0.247 | 0.94 | law | 0.23 | 1.24e+10 | Y | 0.246 | 5.20e+08 | N | 6.59e+09 | 7.35e+09 |
| A3158 | 0.1R500 | 112 | 0.120 | 2.71 | above | 1.24 | forced | Y | 0.351 | -1.72e+10 | Y | inf | -3.24e+09 |
| A3158 | 0.2R500 | 225 | 0.104 | 2.73 | above | 1.04 | forced | Y | 0.304 | -7.40e+09 | Y | inf | 3.05e+09 |
| A3158 | 0.5R500 | 562 | 0.125 | 2.02 | above | 0.64 | 1.17e+11 | Y | 0.268 | -1.75e+09 | Y | 7.18e+10 | 6.37e+09 |
| A3158 | R500 | 1123 | 0.157 | 1.40 | above | 0.35 | 3.06e+10 | Y | 0.232 | -3.31e+08 | Y | 1.67e+10 | 5.74e+09 |
| A3158 | R200 | 1766 | 0.165 | 1.11 | law | 0.22 | 1.13e+10 | Y | 0.192 | -5.60e+07 | Y | 5.89e+09 | 4.12e+09 |
| A3266 | 0.1R500 | 143 | 0.098 | 3.04 | above | 1.25 | forced | Y | 0.320 | -1.28e+10 | Y | inf | -1.18e+09 |
| A3266 | 0.2R500 | 286 | 0.091 | 2.99 | above | 1.09 | forced | Y | 0.292 | -5.55e+09 | Y | inf | 4.08e+09 |
| A3266 | 0.5R500 | 715 | 0.114 | 2.27 | above | 0.74 | 1.78e+11 | Y | 0.274 | -1.04e+09 | Y | 1.15e+11 | 7.45e+09 |
| A3266 | R500 | 1430 | 0.144 | 1.63 | above | 0.45 | 5.47e+10 | Y | 0.248 | 1.15e+08 | N | 3.14e+10 | 7.10e+09 |
| A3266 | R200 | 2325 | 0.118 | 1.52 | above | 0.30 | 2.29e+10 | Y | 0.187 | 1.28e+08 | N | 1.24e+10 | 4.08e+09 |
| A644 | 0.1R500 | 123 | 0.086 | 4.28 | above | 2.48 | forced | Y | 0.401 | -1.69e+10 | Y | inf | 1.23e+09 |
| A644 | 0.2R500 | 246 | 0.089 | 3.70 | above | 1.78 | forced | Y | 0.354 | -6.22e+09 | Y | inf | 7.95e+09 |
| A644 | 0.5R500 | 615 | 0.114 | 2.41 | above | 0.85 | 2.69e+11 | Y | 0.291 | -1.00e+09 | Y | 1.86e+11 | 8.59e+09 |
| A644 | R500 | 1230 | 0.144 | 1.54 | above | 0.39 | 4.00e+10 | Y | 0.233 | -1.10e+08 | Y | 2.25e+10 | 6.04e+09 |
| A644 | R200 | 1847 | 0.149 | 1.21 | law | 0.24 | 1.34e+10 | Y | 0.188 | -8.30e+06 | Y | 7.09e+09 | 3.99e+09 |
| A85 | 0.1R500 | 124 | 0.106 | 3.16 | above | 1.55 | forced | Y | 0.363 | -1.62e+10 | Y | inf | -1.29e+09 |
| A85 | 0.2R500 | 247 | 0.102 | 2.97 | above | 1.25 | forced | Y | 0.325 | -6.62e+09 | Y | inf | 5.32e+09 |
| A85 | 0.5R500 | 618 | 0.128 | 2.11 | above | 0.72 | 1.65e+11 | Y | 0.287 | -1.22e+09 | Y | 1.06e+11 | 8.09e+09 |
| A85 | R500 | 1235 | 0.162 | 1.43 | above | 0.38 | 3.72e+10 | Y | 0.245 | -5.24e+07 | Y | 2.07e+10 | 6.73e+09 |
| A85 | R200 | 1921 | 0.169 | 1.14 | law | 0.24 | 1.33e+10 | Y | 0.201 | 7.53e+07 | N | 7.03e+09 | 4.67e+09 |
| RXC1825 | 0.1R500 | 110 | 0.111 | 2.98 | above | 1.41 | forced | Y | 0.356 | -1.76e+10 | Y | inf | -3.24e+09 |
| RXC1825 | 0.2R500 | 221 | 0.097 | 2.95 | above | 1.14 | forced | Y | 0.306 | -7.46e+09 | Y | inf | 3.10e+09 |
| RXC1825 | 0.5R500 | 552 | 0.115 | 2.15 | above | 0.67 | 1.32e+11 | Y | 0.263 | -1.79e+09 | Y | 8.21e+10 | 6.05e+09 |
| RXC1825 | R500 | 1105 | 0.145 | 1.46 | above | 0.35 | 3.11e+10 | Y | 0.223 | -4.00e+08 | Y | 1.70e+10 | 5.21e+09 |
| RXC1825 | R200 | 1719 | 0.165 | 1.10 | law | 0.21 | 1.08e+10 | Y | 0.190 | -1.13e+08 | Y | 5.65e+09 | 3.98e+09 |
| ZW1215 | 0.1R500 | 136 | 0.092 | 3.16 | above | 1.25 | forced | Y | 0.309 | -1.28e+10 | Y | inf | -2.00e+09 |
| ZW1215 | 0.2R500 | 272 | 0.079 | 3.24 | above | 1.09 | forced | Y | 0.272 | -5.71e+09 | Y | inf | 2.65e+09 |
| ZW1215 | 0.5R500 | 679 | 0.094 | 2.50 | above | 0.74 | 1.76e+11 | Y | 0.249 | -1.38e+09 | Y | 1.14e+11 | 5.66e+09 |
| ZW1215 | R500 | 1358 | 0.118 | 1.80 | above | 0.45 | 5.40e+10 | Y | 0.224 | -1.92e+08 | Y | 3.10e+10 | 5.47e+09 |
| ZW1215 | R200 | 2200 | 0.102 | 1.61 | above | 0.30 | 2.19e+10 | Y | 0.171 | 5.35e+05 | N | 1.19e+10 | 3.33e+09 |

C1 summary (count of 12 clusters):

| radius | above | NP stable | above AND NP stable | M_obs/M_law mean ± std [min, max] |
|---|---|---|---|---|
| 0.1R500 | 12/12 | 12/12 | 12/12 | 3.17 ± 0.74 [1.81, 4.28] |
| 0.2R500 | 12/12 | 12/12 | 12/12 | 3.01 ± 0.45 [2.19, 3.70] |
| 0.5R500 | 12/12 | 12/12 | 12/12 | 2.17 ± 0.20 [1.87, 2.50] |
| R500 | 12/12 | 12/12 | 12/12 | 1.49 ± 0.13 [1.31, 1.80] |
| R200 | 2/12 | 12/12 | 2/12 | 1.22 ± 0.18 [0.94, 1.61] |

