# Dossier 1137 — Rapport du vérificateur V

Chauffage de la charge figée du cœur d'amas par le frottement dynamique des galaxies qui construisent la BCG.
V a travaillé seulement dans `V/` et n'a rien lu de `E/`. Ce rapport reprend les calculs d'un premier vérificateur, arrêté avant la rédaction. Son code et ses sorties ont été relus. Les analyses ont été relancées sur les modèles terminés. Aucune nouvelle simulation N-corps n'a été lancée.

Fichiers : `nbody.c`, `setup.py`, `run.py`, `analyse.py`, `summary.py` (code d'origine). Ajouts de la reprise : `check_V.py` (contrôles), `bcg_variants.py` (variantes de BCG à l'analyse). Sorties : `summary_out.txt`, `check_out.txt`, `bcg_out.txt`.

## 1. Méthode (relue)

- **Hôte** : charge = (1 − f_b) NFW, avec M200 = 1e15 (ou 0,4e15), c200 de Dutton–Macciò à z = 0,25, f_b = 0,156, et une coupure gaussienne au-delà de 2 R200. Les particules sont tirées d'une FD d'Eddington isotrope, calculée dans le potentiel charge + graine in situ (Hernquist, (1 − f_ex) M*, R_e de Shen+03). Les particules ont plusieurs masses : environ 2e6 M☉ au centre et jusqu'à environ 1e11 dehors. N = 5e5 (1e6 pour le test de résolution).
- **Gravité** : la charge (hôte et matière arrachée) suit le monopôle d'une grille log-radiale fine (4000 nœuds), recalculé à chaque pas. Il n'y a donc pas de relaxation à deux corps entre particules de l'hôte. Les satellites sont rigides et tronqués. Chacun interagit directement avec chaque particule par des forces de paire conservant l'impulsion : le frottement naît du sillage des particules. La graine est fixe à l'origine. Intégration leapfrog KDK, dt = 1e-3 kpc/(km/s) ≈ 1 Myr, durée 6 Gyr, 4 instantanés (0, 2, 4, 6 Gyr).
- **Satellites** : 6 galaxies (7 pour f_ex = 0,9) de 0,5 à 3e11 M☉, pour un total de f_ex M*. Profil Hernquist, R_e de Shen+03. Départ à R0 ∈ [60, 200] kpc, vitesse tangentielle (0,3–0,6) v_c, entrée sur [0, 3] Gyr.
- **Charge des satellites** :
  - `law` : 𝒱'(q) = g_b(r) = G M*(<r)/r², et M_ch(<r) = r² q/G. **Vérifié** : il n'y a pas de terme « − M* » (conforme à la correction du protocole). La résolution de 𝒱'(q) = g_b est exacte à 1e-12. On retrouve les limites q → a0 (M_ch = a0 r²/G) si g_b ≫ a0, et q → √(a0 g_b) si g_b ≪ a0.
  - `nfw` (variante b) : (1 − f_b) d'un NFW de Moster+13 avec c de DM14.
  - `none` (variante a) : pas de charge.
- **Marée** : à chaque pas, r_J est calculé avec r³ = m(<r) R³ / (M_h (3 − s)) et la troncature est monotone. La masse arrachée (étoiles et charge) est réémise sous forme de particules de 1e7 M☉ (étoiles) et 4e7 M☉ (charge), dans la coquille [r_J, r_t ancien], avec la vitesse du satellite plus une dispersion. Elle reste dans le système et gravite par le monopôle.
- **Mesures** (`analyse.py`) :
  - La charge comprend les particules d'hôte, la charge arrachée, et la charge encore liée aux satellites (Monte-Carlo sur les tables tronquées).
  - β : ajustement gNFW de 3 à 100 kpc, r_s fixé à 483 kpc (pondération √n_eff par intervalle).
  - Pente locale moyenne : ajustement en loi de puissance de 5 à 20 kpc.
  - log r_core : ajustement NFW à cœur, de 3 à 100 kpc.
  - γ_tot : charge simulée + BCG finale (Hernquist, 1,5e12, R_e = 30 kpc), sur 0,003–0,03 R200 (5,7–57 kpc).

## 2. Erreurs et écarts trouvés

Aucune erreur trouvée n'invalide un modèle. Points relevés :

1. **Charge des satellites** : la formule est correcte (M_ch = r² q/G), et la table « law » a été vérifiée numériquement (`check_out.txt`). Pour une galaxie de 3e11 M☉, le rapport M_ch/M* vaut 0,07 à 1 kpc, 0,43 à 10 kpc et 0,93 à 20 kpc. La charge de la loi est donc peu dense au centre et étendue, comme l'annonce le protocole.
2. **Masse hors de r_J à l'entrée non introduite** : à l'activation, tout ce qui est au-delà de r_J(R0) est jeté. C'est environ 20 % des étoiles des satellites : 8,4e11 entrées sur 1,05e12 en référence, 7,8e11 dans la variante (a). Il faut aussi y ajouter la charge hors de r_J ; pour la loi elle diverge à grand r et doit donc de toute façon être coupée. C'est un écart à la lettre du point « le matériel arraché reste dans le système » pour l'état d'entrée, et il réduit un peu l'énergie apportée. **Impact limité** : avec f_ex = 0,9 (1,08e12 entrés), β = 0,867, comme en référence (0,864). Le chauffage sature, et le verdict ne change pas.
3. **Dépôt cumulatif de la grille** : chaque particule est comptée une maille trop loin vers l'extérieur (0,0018 dex, soit 0,4 % en rayon). C'est négligeable, et le contrôle sans satellite le confirme.
4. **Restes fusionnés rigides** : quand R ≤ r_t, le satellite n'est plus tronqué et reste rigide. Fin de référence : un seul satellite est encore lié (1,5e11 M☉ à R = 36 kpc, hors du cœur). Effet faible.
5. **Limites de la méthode** (ce ne sont pas des erreurs de code) :
   - Le sillage n'a pas de gravité propre (méthode restreinte), donc le frottement est peut-être sous-estimé, d'un facteur ≲ 2.
   - Les forces entre satellites ne sont pas symétriques.
   - La graine est fixe.
   - Dans la variante (b), les sous-halos de Moster sont pris non pré-épluchés (1–1,5e14 M☉). La charge liée à l'entrée y est donc très grande (1,07e13 M☉). (b) est un cas extrême de charge piquée.
6. **Centrage** : le centre par sphère rétrécissante est à 0,07–0,6 kpc de l'origine dans tous les modèles. Mesurer autour de ce centre change β de ≤ 0,005 et la pente locale de ≤ 0,016. Le centrage à l'origine est donc valide.

## 3. Résultats par modèle (instantané final, t = 6 Gyr)

Valeurs initiales (t = 0) pour M200 = 1e15 : β = 0,991, pente locale 5–20 = 1,041, γ_tot = 1,373. Pour M200 = 0,4e15 : 0,992, 1,066 et 1,475.

| Modèle | β gNFW (3–100) | pente 5–20 | log r_core | γ_tot | M_ch(<10 kpc) | M* accrétée (entrée) | déposée <20 kpc / f_ex M* |
|---|---|---|---|---|---|---|---|
| nosat (ic1) | 0,974 ± 0,005 | 1,052 | −0,44 | 1,375 | 2,09e11 | — | — |
| nosat_ic2 | 0,970 ± 0,006 | 0,998 | −0,39 | 1,372 | 1,98e11 | — | — |
| **ref_law** (s7) | 0,864 ± 0,022 | 0,754 | 0,54 | 1,193 | 1,59e11 | 8,44e11 | 0,20 |
| ref_law_s11 | 0,846 ± 0,016 | 0,854 | 0,56 | 1,221 | 1,65e11 | 8,49e11 | 0,15 |
| ref_law_N1M | 0,886 ± 0,013 | 0,921 | 0,39 | 1,241 | 1,86e11 | 8,46e11 | 0,30 |
| a_none (s7) | 0,888 ± 0,011 | 0,849 | 0,41 | 1,313 | 1,58e11 | 7,78e11 | 0,11 |
| a_none_s11 | 0,859 ± 0,014 | 0,841 | 0,51 | 1,250 | 1,53e11 | 7,77e11 | 0,10 |
| b_nfw (s7) | 0,973 ± 0,036 | 0,793 | 0,20 | 1,163 | 2,60e11 | 9,10e11 | 0,04 |
| b_nfw_s11 | 1,044 ± 0,020 | 0,924 | −3,0 (pas de cœur) | 1,245 | 3,44e11 | 9,11e11 | 0,35 |
| fex09_law | 0,867 ± 0,020 | 0,784 | 0,52 | 1,229 | 1,63e11 | 1,08e12 (f_ex M* = 1,35e12) | 0,07 |
| m04_law (0,4e15) | 0,878 ± 0,018 | 0,990 | 0,41 | 1,360 | 1,58e11 | 8,64e11 | 0,26 |

Évolution de β pour la référence : 0,991 (0 Gyr), 0,951 (2 Gyr), 0,886 (4 Gyr), 0,864 (6 Gyr). La décroissance ralentit en fin de simulation.

**Variantes de la BCG finale** (à l'analyse seulement ; les satellites ne sont pas remis à l'échelle). γ_tot pour M* = 0,7 / 1,5 / 3e12 :

| Modèle | 0,7e12 | 1,5e12 | 3e12 |
|---|---|---|---|
| ref_law | 1,037 | 1,193 | 1,398 |
| ref_law_s11 | 1,065 | 1,221 | 1,424 |
| ref_law_N1M | 1,095 | 1,241 | 1,438 |
| nosat | 1,237 | 1,375 | 1,557 |

**Devenir des satellites (ref_law)** : 5 sur 6 sont détruits. Deux arrivent jusqu'à R ≈ 1 kpc ; les autres sont épluchés à 23–39 kpc. Le satellite de 1,5e11 M☉ est encore lié à 36 kpc. La charge de la loi est arrachée surtout dehors : 1,41e12 M☉ de charge arrachée, et seulement 7,9e10 M☉ encore liés. Sans charge (variante a), les satellites sont plus légers et coulent moins : 3 sur 6 (s7) et 5 sur 6 (s11) sont encore liés à la fin.

## 4. Contrôle numérique, graine et résolution

- **Sans satellite** (ic1, ic2), sur 6 Gyr : Δβ = −0,017 et −0,027 ; Δ(pente 5–20) = +0,011 et −0,029 ; Δγ_tot = +0,002 et −0,011. Tout reste dans ±0,05 : **contrôle respecté**. log r_core n'est pas contraint quand il n'y a pas de cœur (−1,4 → −0,4, sans signification physique).
- **Graine des orbites** (s7 / s11) : ref_law 0,864 / 0,846, a_none 0,888 / 0,859, b_nfw 0,973 / 1,044. La dispersion est d'environ 0,02–0,07 sur β, et va jusqu'à 0,1 sur la pente 5–20.
- **Résolution** (0,5M → 1M) : β 0,864 → 0,886 (Δ = 0,022), γ_tot 1,193 → 1,241. La pente 5–20 bouge plus (0,754 → 0,921), parce que le devenir stochastique des satellites diffère (trois arrivent à R ≈ 1 kpc avec 1M, deux avec 0,5M). β est robuste à environ ±0,03 ; la pente locale 5–20 seulement à environ ±0,1.
- Référence sur 3 réalisations : **β = 0,865 ± 0,020**, pente 5–20 = 0,84 ± 0,08, **γ_tot = 1,218 ± 0,024**.

## 5. Verdicts

- **C1 (charge, référence GKR, satellites selon la loi)** : β = 0,846–0,886 (moyenne 0,865), donc |β − 0,50| = 0,35–0,39 > 0,34 → **NON**. L'échec est de peu par rapport au seuil PARTIEL, mais il vaut pour les 3 réalisations. Le chauffage n'aplatit la charge que de Δβ ≈ −0,11 à −0,13 par rapport au témoin (0,97), alors qu'il faudrait environ −0,47. Il sature : f_ex = 0,9 donne le même β. M200 = 0,4e15 donne β = 0,878, aussi NON. Pour information, la pente locale 5–20 vaut 0,75–0,92 (PARTIEL pour une réalisation, NON pour les deux autres).
- **C2 (total)** : γ_tot = 1,193 / 1,221 / 1,241, soit |Δ| = 0,03–0,08 ≤ 0,09 → **OUI** pour la BCG de référence. Ce résultat dépend fortement de la BCG : 0,7e12 → 1,04–1,10 (PARTIEL à OUI), 3e12 → 1,40–1,44 (NON). Sans satellite, γ_tot = 1,375 (NON). L'accord du total vient pour l'essentiel des étoiles de la BCG ; la charge reste trop raide. Pour 0,4e15 : 1,360 → NON.
- **C3 (cohérence)** : la masse accrétée (8,4–8,5e11 en référence) reste sous f_ex M* = 1,05e12 : OUI. Environ 20 % de la masse des satellites est perdue à l'entrée (point 2.2). L'arrivée est partielle : 5 satellites sur 6 sont détruits, mais la fraction déposée sous 20 kpc ne vaut que 0,15–0,30 f_ex M*. Le contrôle numérique est respecté. → **OUI, avec réserve** (dépôt surtout hors de 20 kpc ; frottement peut-être sous-estimé par la méthode restreinte).
- **C4 (signature GKR)** :
  - β(loi) − β(a, sans charge) = −0,024 (s7) et −0,013 (s11). Ce n'est pas significatif, la dispersion entre graines étant d'environ 0,02–0,03.
  - β(loi) − β(b, NFW piqué) = −0,11 (s7) et −0,20 (s11).
  - La loi aide donc par rapport à (b) : la charge de la loi est arrachée tôt, et M_ch(<10 kpc) est le même avec la loi que sans charge (1,6e11), alors que (b) apporte de la charge dense au centre (2,6–3,4e11) et annule le chauffage (β ≈ 1,0).
  - Mais la loi ne fait pas mieux qu'un satellite sans charge. La signature GKR existe par rapport au cas non polarisable, et elle ne suffit pas.

**Conclusion V** : le chauffage par frottement dynamique pendant l'assemblage de la BCG aplatit la charge figée de β ≈ 0,97 à environ 0,86. C'est insuffisant face à β_obs = 0,50 ± 0,10 (C1 NON). Le total passe (C2 OUI pour la BCG de référence), mais grâce aux étoiles. Aucune erreur de code n'invalide les modèles.
