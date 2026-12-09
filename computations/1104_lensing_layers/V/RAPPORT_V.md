# 1104 — Rapport du vérificateur V (indépendant, sans lecture de E/)

**Verdict : NON.** r_0,9 < 150 kpc pour M_b = 3e9 et 1e10 M⊙ dans tous les états de charge testés, et pour 3e10 avec le halo hérité aux masses de Kravtsov. Pour aucune masse, r_0,9 n'atteint min(r_ex, 300 kpc). La couche où λ < 1 empiète sur la zone où la loi est lue. En revanche, le déficit au-delà de 300 kpc (4,6σ) ne change pas d'ordre de grandeur (Q4).

## Modèle (code : `halo.py`, `q1.py`, `q3.py`, `q3b.py`, `q3c.py` ; énergie : `core.py` de 1102/V)
- **SHMR** : Kravtsov et al. 2018, ligne M200c (log M1 = 11,39 ; log ε = −1,618 ; α = −1,795 ; δ = 4,345 ; γ = 0,619), forme de Behroozi. On prend M* = M_b/1,4 si M* > 1e10, sinon M_b/2.
- **Concentration** : Dutton–Macciò 2014, z = 0 : log c200 = 0,905 − 0,101 log(M200 h/1e12).
- **Charge** : 0,84 × NFW, paroi à ρ_c = 12,55 ρ̄_c.
- **Baryons** : sphère de Hernquist, a = 2 kpc (M_b/1e10)^0,3, sans effet au-delà de 100 kpc.
- **Énergie** : énergie de 1103, q = G M_c(<r)/r², pénalité relaxée Dλ/(1+λ), u = 0 à la paroi, minimisation partant de u = 1. K_u = 6,115e12 M⊙(km/s)²/kpc (V_∞ = 16,5 km/s), avec ×0,7 et ×1,4 pour la sensibilité.
- **Convergence** : passer de n = 350 à 1400 nœuds déplace r_0,9 de moins de 0,1 kpc. Le minimum obtenu en partant de plusieurs états initiaux est le même que depuis u = 1.

**Écart d'inventaire avec l'article.** Avec ces paramètres, je trouve r_ex = 107, 101, 137, 180 et 254 kpc. Je définis r_ex comme le rayon où r²ψ_ph/G égale toute la charge du domaine. L'article donne 250 / 260 / 450–540 kpc. **Doubler M200 (+0,3 dex) redonne les valeurs de l'article** (r_ex = 215, 202, 274, 359, 508 kpc). L'article utilise donc des halos environ deux fois plus massifs que ma lecture de Kravtsov. Je donne les deux cas.

## Q1 — r_0,9 et λ(100/200/300/500 kpc), K_u nominal

| M_b | R_paroi | r_0,9 | λ(100) | λ(200) | λ(300) | λ(500) |
|---|---|---|---|---|---|---|
| **Halo hérité NFW (Kravtsov)** |
| 3e9 | 236 | **47** | 0,37 | 0,01 | 0 | 0 |
| 1e10 | 283 | **70** | 0,68 | 0,07 | 0 | 0 |
| 3e10 | 378 | **123** | 0,96 | 0,44 | 0,05 | 0 |
| 6e10 | 467 | 177 | 1,00 | 0,82 | 0,28 | 0 |
| 1e11 | 575 | 243 | 1,00 | 0,97 | 0,68 | 0,02 |
| **NFW, M200 × 2 (inventaire de l'article)** |
| 3e9 | 300 | **79** | 0,77 | 0,11 | 0 | 0 |
| 1e10 | 360 | **113** | 0,94 | 0,35 | 0,03 | 0 |
| 3e10 | 482 | 187 | 1,00 | 0,86 | 0,33 | 0 |
| 6e10 | 596 | 256 | 1,00 | 0,98 | 0,74 | 0,04 |
| 1e11 | 733 | 327 | 1,00 | 1,00 | 0,95 | 0,19 |
| **Charge à la loi jusqu'à r_ex (article), sans charge au-delà (paroi = r_ex)** |
| 3e9 | 250 | **91** | 0,86 | 0,10 | 0 | — |
| 1e10 | 255 | **126** | 0,97 | 0,26 | 0 | — |
| 3e10 | 260 | 155 | 1,00 | 0,49 | 0 | — |
| 6e10 | 360 | 232 | 1,00 | 0,97 | 0,35 | — |
| 1e11 | 495 | 331 | 1,00 | 1,00 | 0,96 | 0 |
| **Charge à la loi jusqu'à r_ex (article), puis héritée jusqu'à la paroi NFW** |
| 3e9 | 250 | **91** | 0,86 | 0,10 | 0 | — |
| 1e10 | 283 | **139** | 0,98 | 0,45 | 0 | 0 |
| 3e10 | 378 | 199 | 1,00 | 0,90 | 0,16 | 0 |
| 6e10 | 467 | 280 | 1,00 | 1,00 | 0,82 | 0 |
| 1e11 | 575 | 375 | 1,00 | 1,00 | 0,99 | 0,17 |

**Sensibilité à K_u.** K_u × 0,7 multiplie r_0,9 par 1,1 à 1,25 ; K_u × 1,4 le multiplie par 0,78 à 0,92. Exemples, NFW : 3e9 → 59 / 36 kpc, 1e10 → 85 / 56 kpc ; loi jusqu'à r_ex, 3e9 → 111 / 71 kpc. Le verdict ne change pas.

Dans tous les cas, r_0,9 vaut environ 0,2 à 0,7 fois R_paroi. La couche de transition fait 150 à 350 kpc d'épaisseur, en accord avec l'échelle 4,4 (V_∞/V) r.

**Critique du profil de charge.** Une charge NFW héritée n'est pas l'état de la phase polarisée : l'article fait porter la masse fantôme par la charge jusqu'à l'épuisement. La charge à la loi, en r⁻², est plus dense que le NFW entre 100 et 300 kpc. Elle gagne plus de chaleur latente et repousse r_0,9 vers l'extérieur, d'un facteur 1,3 à 2. Mais elle n'atteint min(r_ex, 300) pour aucune masse. De plus, dans l'état à la loi, le domaine a un bord net à r_ex (ρ_loi ≫ 12,55 ρ̄_c), et u = 0 y impose la couche *à l'intérieur* de r_ex.

## Q2 — Position de r_0,9

| M_b | min(r_ex art., 300) | r_0,9 NFW / NFW×2 / loi→r_ex / loi+héritée |
|---|---|---|
| 3e9 | 250 | 47 / 79 / 91 / 91 |
| 1e10 | 255 | 70 / 113 / 126 / 139 |
| 3e10 | 260 | 123 / 187 / 155 / 199 |
| 6e10 | 300 | 177 / 256 / 232 / 280 |
| 1e11 | 300 | 243 / 327 / 331 / 375 |

- **3e9 et 1e10** : r_0,9 < 150 kpc partout, d'où le NON.
- **3e10** : r_0,9 entre 150 kpc et le minimum (PARTIEL), sauf avec le NFW aux masses de Kravtsov, où il tombe à 123 kpc.
- **6e10** : r_0,9 vaut 0,6 à 0,93 fois le minimum.
- **1e11** : seule masse où r_0,9 dépasse 300 kpc, et seulement dans trois états sur quatre (pas avec le NFW de Kravtsov). Il reste sous r_ex (495).

## Q3 — Équilibre au repos à λ partiel

**Dérivation.** L'article définit 𝒰_λ(λq) = λ𝒰1(q) + λ(1−λ)q²/2, et l'énergie de sélection utilisée pour λ est la même. La force de soutien sur la charge, à λ fixé, est donc la dérivée en q : λ𝒰1'(q) + λ(1−λ)q. L'équilibre s'écrit

 (a) g_b + q = λ𝒰1'(q) + λ(1−λ)q, soit g_b = λ𝒱'(q) − (1−λ)² q.

La charge sent donc une fraction (1−λ)² de sa propre gravité, que seul le terme non linéaire 𝒱' ≈ q²/a0 compense.

La forme du protocole, (b) g_b + q = λ𝒰1'(λq), donne g_b = λ𝒱'(λq) − (1−λ²)q, bien plus sévère. Elle n'est pas cohérente avec l'énergie de sélection : je la donne en borne pessimiste.

**Résultat (`q3.py`).** Paramétré par y, avec p = B D(y) et 𝒰1'(p) = B(2y − D) :
- en (a), 2λy − (1+λ²)D(y) = g_b/B ;
- en (b), λ(2y − D) − D/λ = g_b/B.

Sur la branche stable (croissante), la solution existe toujours si q peut monter jusqu'à a0. Mais elle exige q_eq ≳ (1−λ)² a0/[3(1+λ²)] même quand g_b → 0. L'équilibre au repos n'existe donc que si la charge disponible suffit : c'est le seuil λ_min.

À 300 kpc, q_eq/ψ_ph pour λ = 0,95 ; 0,9 ; 0,8 ; 0,7 ; 0,5 :

| M_b | g_b/a0 | (a) | (b) |
|---|---|---|---|
| 3e9 | 4e-5 | 1,25 ; 2,2 ; 7,7 ; 18 ; 57 | 17 ; 35 ; 77 ; … |
| 3e10 | 4e-4 | 1,09 ; 1,36 ; 2,8 ; 6,1 ; 18 | 5,5 ; 11 ; 25 ; … |
| 1e11 | 1,3e-3 | 1,06 ; 1,21 ; 1,9 ; 3,6 ; 10 | 3,2 ; 6,3 ; 14 ; … |

Avec l'inventaire de l'article à 300 kpc, λ_min vaut 0,91 (a) ou 0,995 (b) pour 6e10, et 0,82 (a) ou 0,98 (b) pour 1e11. Pour 3e9 à 3e10, 300 kpc est déjà au-delà de r_ex : il n'y a d'équilibre à la loi pour aucun λ.

**Rayon jusqu'où la loi tient au repos (`q3c.py`, état « loi → r_ex »).** Je l'appelle r_eq : c'est le premier rayon où r² q_eq(λ(r))/G dépasse l'inventaire.

| M_b | r_eq (a) | r_eq (b) | r_ex (article) |
|---|---|---|---|
| 3e9 | 103 | 70 | 250 |
| 1e10 | 134 | 100 | 255 |
| 3e10 | 167 | 134 | 260 |
| 6e10 | 243 | 201 | 360 |
| 1e11 | 345 | 287 | 495 |

r_0,9 est donc le bon indicateur : r_eq(a) ≈ r_0,9 + 5–12 kpc. Pour les trois tranches légères, **la zone où la loi est réalisable passe de r_ex à environ 0,4–0,65 r_ex**.

**Vitesse circulaire de lentille à 300 kpc (`q3b.py`).** Dans un domaine borné, le champ reste newtonien de la masse réelle, sans glissement. λ n'agit donc sur la lentille qu'en déplaçant la charge.
- **1e11** est le seul cas où un équilibre au repos existe à 300 kpc (λ(300) = 0,95–0,99). V_lens/V_loi = **1,003 à 1,03** : la charge est plus concentrée, et la vitesse monte légèrement, vers les données.
- **Partout ailleurs** (λ(300) ≤ 0,82), il n'y a pas d'état au repos : V_lens(300) dépend seulement de la répartition de l'inventaire. Elle est comprise entre la charge héritée non redistribuée (0,59–0,92 V_loi) et tout l'inventaire sous 300 kpc (0,58–1,30 V_loi).
- **Entre r_eq et r_ex** (100–260 kpc pour les tranches légères), la loi n'est pas un état au repos. Si la charge y garde une répartition de type hérité, la vitesse de lentille y est de 15 à 40 % sous la loi.

**Point indicatif, non abouti.** J'ai itéré naïvement « charge à l'équilibre au repos, paroi au bord de la charge » (`q3.py sc`). Le domaine se contracte sans point fixe (R → 15–90 kpc en 30 itérations). Un état à la loi qui remplit seul un domaine borné, avec u = 0 à son bord, n'est donc pas statique à ce K_u. Il faut qu'une charge non polarisée de type poussière, soutenue par sa dispersion, subsiste à l'extérieur. Ce schéma n'est pas un calcul dynamique.

## Q4 — Le déficit de 4,6σ au-delà de 300 kpc
**L'ordre de grandeur ne change pas.**
- λ ne change ni l'inventaire du domaine ni la paroi : le champ reste newtonien de la masse réelle.
- Le 4,6σ est déjà un minimum sur les répartitions de la charge du domaine. Restreindre les répartitions admissibles, ce que fait λ < 1, ne peut que le maintenir ou l'aggraver.
- À 1 Mpc, la masse enclose est l'inventaire quel que soit λ.

Le changement porte en fait **sous 300 kpc** : « jeu égal avec la loi » suppose la loi jusqu'à r_ex. Pour les tranches de 3e9 à 3e10, elle ne tient au repos que jusqu'à 100–170 kpc. Je n'ai pas les données KiDS/Mistele ici, donc je ne peux pas chiffrer le χ² entre 100 et 300 kpc, mais un écart de 15 à 40 % en vitesse y est possible. À recalculer par E ou par le bilan avec les données.

## Fichiers (/home/claude/gkr/dossier_1104/V/)
- Halo et r_ex : `out_halo.txt`.
- Q1 : `out_q1_nfw.txt`, `out_q1_nfw_M2.txt`, `out_q1_nfw_Mhalf.txt`, `out_q1_alt1.txt` (loi + héritée), `out_q1_alt2.txt` (loi avec l'inventaire propre, paroi à r_ex propre : r_0,9 = 40, 51, 82, 117, 172 kpc), `out_q1_alt3.txt` (loi → r_ex de l'article).
- Q3 : `out_q3_table.txt`, `out_q3b.txt`, `out_q3c.txt`, `out_q3_sc_*.txt` (itération indicative).
