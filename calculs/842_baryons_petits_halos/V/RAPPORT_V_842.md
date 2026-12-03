# Rapport V — Dossier 842 : contenu baryonique des petits halos et croissance

Vérificateur V, 2 déc. 2026. J'ai appliqué `PROTOCOLE_842.md` tel qu'il est écrit, avec les conventions des protocoles 839 et 841. **Je n'ai lu aucun fichier E/.**

**Code**
- Repris de mes dossiers V antérieurs : `vbase.py`, `v837cos.py` (BBKS, Sheth–Tormen, croissance), `v838.py` (M_loi) et `v839.py` (Rsp_of), tous dans `839_splashback/V/`.
- Les fonctions de `841_croisement_couches/V/v841.py` (M_deg, ε̄, croissance) sont recopiées à l'identique dans `v842.py`, parce que v841.py s'exécute à l'import.
- La surcharge de R200m introduite en 841 est conservée, avec un intervalle de recherche [1e-5 ; 10] R200, nécessaire jusqu'à z = 10.

**Fichiers** (dans `calculs/842_baryons_petits_halos/V/`)
- `v842.py` → `run_principal.out`, `res842.npz` ;
- `v842_plafond.py` → `plafond.out` (lecture hors protocole).

**Exécution** : Python 3 -I -B, numpy et scipy seulement. Constantes : f_b = 0,049/0,315 = 0,15556 ; h = 0,674 ; m = 3,4 eV (s* = 1,908e-40 SI).

**Contrôle de continuité avec V/841**
- ε(a, 1e8, z = 0) = −0,959 et ε(a, 10^11,5) = +0,960 (V/841 : −0,96 et +0,96) ;
- ε̄(a, z = 0,5) = −0,0894 (V/841 : −0,089).

Le modèle (a) reproduit donc exactement le principal de 841.

## Conventions retenues (lectures)

- **Halo** (principal, convention 839/841) : M200c défini sur ρ_c(0), concentration de Dutton–Macciò z = 0, M_* de Moster 2013 à z = 0. R_sp de More+15 avec Ω_m(z) et R200m(z), Γ = 1,5.
- **M_ph(R_sp)** = M_loi(R_sp ; M_b) (loi GKR, masse ponctuelle M_b). M_ΛCDM = M_b + M_NFW(<R_sp).
- **ε̄(z)** = ∫_{1e8}^{M_deg(z)} (dn_ST/dlnM) M F ε dlnM / ρ̄_m, avec F = M_NFW(<R_sp)/M200. M_deg(z) est pris au sens principal de 841 (ρ̄ = 200 ρ_c(z), σ = v_c(R200)/√2) : log M_deg = 12,94 ; 13,06 ; 13,19 ; 13,42 ; 13,60 ; 13,86 ; 13,96 ; 14,12 ; 14,25 aux z du protocole.
- **Croissance** : μ = 1 + ε̄(z), interpolé linéairement en z sur la grille 0 ; 0,5 ; 1 ; 2 ; 3 ; 5 ; 6 ; 8 ; 10, et μ = 1 au-delà de z = 10.
- **Masse de filtrage** : M_c(z) = 6,5e9/h × e^{−0,63 z} M☉ = 9,64e9 e^{−0,63 z} M☉ pour z ≤ 6, soit 2,20e8 M☉ à z = 6 ; M_c = 1e6 M☉ pour z > 6.
- **(b), M_* sans facteur 1,3** : lecture littérale du protocole. La variante avec 1,3 M_* est donnée plus bas.

## ε(M) à z = 0

| log M200 | (a) 1,3 M_* | **(b)** | (b) M_c × 0,5 | (b) M_c × 2 | (c) f_b M200 |
|---|---|---|---|---|---|
| 9 | −0,866 | **+0,618** | +2,114 | −0,271 | +8,53 |
| 10 | −0,561 | **+3,842** | +4,558 | +2,774 | +5,42 |
| 11 | +0,377 | **+3,315** | +3,376 | +3,198 | +3,33 |
| 12 | +0,663 | **+2,148** | +2,151 | +2,140 | +1,91 |
| (8, information) | −0,959 | −0,876 | −0,680 | −0,944 | +13,13 |

**Contenu baryonique du modèle (b) à z = 0**

| log M200 | M_* | M_gaz | Fraction de M_b en gaz | M_b/(f_b M200) |
|---|---|---|---|---|
| 9 | 1,9e4 | 3,6e6 | **0,995** | 0,023 |
| 10 | 4,6e6 | 8,0e8 | **0,994** | 0,51 |
| 11 | 1,0e9 | 1,44e10 | **0,934** | 0,99 |
| 12 | 3,4e10 | 1,54e11 | **0,818** | 1,21 |
| (8) | 81 | 878 | 0,916 | 0,0006 |

- Variantes à 1e9 / 1e10 / 1e11 / 1e12 : fraction en gaz 0,999 / 0,996 / 0,937 / 0,819 pour M_c × 0,5, et 0,974 / 0,990 / 0,930 / 0,817 pour M_c × 2.
- Modèle (a) : la fraction « gaz » vaut 0,3/1,3 = 23 %, si l'on lit le facteur 1,3 comme du gaz froid. Modèle (c) : la composition n'est pas spécifiée.

**ε(M, z), modèle (b)** : au-dessus de 1e9, ε reste positif et grand à toutes les époques.

| z | 1e8 | 1e9 | 1e10 | 1e11 | 1e12 |
|---|---|---|---|---|---|
| 0,5 | −0,85 | +0,81 | +3,23 | +2,54 | +1,59 |
| 1 | −0,80 | +1,06 | +2,82 | +2,06 | +1,25 |
| 2 | −0,63 | +1,57 | +2,25 | +1,48 | +0,85 |
| 3 | −0,30 | +1,94 | +1,87 | +1,16 | +0,63 |
| 5 | +0,96 | +2,06 | +1,41 | +0,82 | +0,42 |
| 6 | +1,67 | +1,96 | +1,26 | +0,72 | +0,36 |
| 8 | +2,70 | +1,72 | +1,04 | +0,58 | +0,27 |
| 10 | +2,32 | +1,47 | +0,87 | +0,46 | +0,19 |

## ε̄(z)

Le poids ∫ n M F dlnM / ρ̄_m vaut 0,467 ; 0,434 ; 0,383 ; 0,249 ; 0,149 ; 0,053 ; 0,031 ; 0,010 ; 0,003 aux z de la grille.

| Modèle | z = 0 | 0,5 | 1 | 2 | 3 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|---|---|
| (a) étoiles seules | −0,003 | −0,089 | −0,128 | −0,127 | −0,096 | −0,044 | −0,027 | −0,009 | −0,003 |
| **(b) principal** | **+1,021** | **+0,741** | **+0,557** | **+0,320** | **+0,197** | **+0,084** | **+0,053** | **+0,018** | **+0,005** |
| (b) M_c(0) × 0,5 | +1,175 | +0,864 | +0,659 | +0,389 | +0,241 | +0,096 | +0,058 | +0,018 | +0,005 |
| (b) M_c(0) × 2 | +0,871 | +0,623 | +0,458 | +0,251 | +0,150 | +0,066 | +0,045 | +0,018 | +0,005 |
| (c) f_b M200 | +1,865 | +1,357 | +1,026 | +0,586 | +0,338 | +0,112 | +0,063 | +0,018 | +0,005 |

À z = 8 et 10, les variantes de (b) et le modèle (c) coïncident : avant la réionisation, M_c = 1e6 M☉ et tout le gaz est retenu.

## Croissance rapportée à ΛCDM (C1 : σ8(0) ; C2 : fσ8 à z = 0,3 et 0,5 ; tolérance ±10 %)

| Lecture | σ8/σ8,ΛCDM | fσ8 (0,3) | fσ8 (0,5) | C1 | C2 |
|---|---|---|---|---|---|
| (a) étoiles seules | 0,926 (−7,4 %) | 0,876 | 0,877 | tenu | **violé** |
| **(b) principal** | **1,286 (+28,6 %)** | **1,609** | **1,512** | **violé** | **violé** |
| (b) M_c(0) × 0,5 | 1,344 | 1,733 | 1,617 | violé | violé |
| (b) M_c(0) × 2 | 1,228 | 1,489 | 1,410 | violé | violé |
| (c) f_b M200 | 1,540 | 2,186 | 1,979 | violé | violé |
| *Lectures hors protocole, toutes sur (b)* | | | | | |
| (b) avec 1,3 M_* | 1,289 | 1,616 | 1,517 | violé | violé |
| (b) Γ = 0,5 / Γ = 3 | 1,363 / 1,215 | 1,777 / 1,455 | 1,651 / 1,383 | violé | violé |
| (b) M_min = 1e9 | 1,262 | 1,580 | 1,482 | violé | violé |
| (b) dégénérescence au bord | 1,271 | 1,569 | 1,485 | violé | violé |
| (b) halo défini à z (Moster13(z), DM14(z), ρ_c(z)) | 1,254 | 1,561 | 1,465 | violé | violé |
| (b) marche à z = 6 (ε̄(6⁺) = +0,063 avant réionisation) | 1,287 | 1,610 | 1,513 | violé | violé |
| (b) μ = 1 au-delà de z = 6 | 1,277 | 1,598 | 1,501 | violé | violé |
| (b) M_b plafonné à f_b M200 | 1,277 | 1,586 | 1,494 | violé | violé |
| (a) halo défini à z | 0,795 | 0,685 | 0,684 | violé | violé |
| (c) halo défini à z | 1,568 | 2,245 | 2,033 | violé | violé |

Témoin : avec ε̄ = 0, on retrouve 1,000000 sur les trois quantités.

## Verdict : **G-NON**

Le modèle (b) principal viole C1 (σ8 à +28,6 %) et C2 (fσ8 à +61 % et +51 %). Ses deux variantes M_c × 0,5 et × 2 violent aussi, de même que toutes les lectures hors protocole de (b).

Le sens de l'écart est **opposé à la tension S8** : σ8/σ8,ΛCDM > 1.

**Pourquoi.** Après la réionisation, les halos de 1e9,5 à 1e11 M☉ gardent presque tout leur gaz (M_c ≈ 1e10 M☉ à z = 0 et 2e8 M☉ à z = 6). Leur M_b n'est plus quelques 1e6 M☉ d'étoiles mais ≈ f_b M200. Or la loi GKR appliquée à une masse ponctuelle M_b ≈ f_b M200 donne M_ph(R_sp) ≫ M_ΛCDM(R_sp), avec ε ≈ +2 à +4 entre 1e10 et 1e11. Le régime profond amplifie la masse fantôme de façon d'autant plus forte que la masse est faible.

L'ε̄ négatif de (a) (841 : les naines « légères ») devient ainsi fortement positif. Le résultat de croissance bascule de −12 % (a) à +61 % (b) en fσ8. C'est la confirmation quantitative de l'avertissement de 841 : C dépend entièrement de M_b dans les petits halos. Avec un contenu baryonique réaliste (gaz retenu au-dessus de M_c), la règle « rang 3 + dégénérescence » ne respecte pas la croissance.

Aucune des trois lectures du protocole ((a), (b), (c)) ne tient à la fois C1 et C2. (a) tient C1, mais viole C2 à −12 %.

## Ambiguïtés et lectures

1. **M_* dans (b)** : le protocole écrit M_* et non 1,3 M_*. J'ai pris M_* comme principal. Avec 1,3 M_*, l'écart reste inférieur à 1 point.
2. **M_* de Moster à quel z dans (b)** : j'ai gardé la relation z = 0 de 841, puisque (a) le précise. La lecture « halo à z » est donnée ; elle ne change pas le verdict.
3. **(b) peut dépasser f_b M200** : à 1e12, M_b/(f_b M200) = 1,21, parce que M_* est ajouté au gaz retenu de la forme de Gnedin. Lecture plafonnée hors protocole : σ8 = 1,277, verdict inchangé.
4. **Discontinuité de M_c à z = 6** : elle passe de 2,2e8 à 1e6 M☉. J'ai évalué z = 6 avec la forme d'Okamoto (« z ≤ 6 ») et interpolé linéairement entre 6 et 8. Une marche à 6⁺ ou μ = 1 au-delà de z = 6 change moins de 1 point.
5. **Unités de M_c** : 6,5e9 h⁻¹ M☉ converti en 9,64e9 M☉ (M200 en M☉).
6. **Convention de halo à z élevé** : le halo z = 0 sur ρ_c(0) de 839/841 a été conservé jusqu'à z = 10. Il faut alors un R200m < R200c, d'où l'intervalle de recherche élargi. La lecture « halo défini à z » est donnée ; elle ne change pas le verdict.
7. **M_deg** : principal de 841 (densité moyenne 200 ρ_c(z)). Variante « au bord » donnée.
8. **Formules de filtrage** : Gnedin 2000 et Okamoto 2008 sont pris sous la forme exacte que fixe le protocole (exposant 3, facteur 2^{1/3} − 1, pente 0,63), sans contrôle sur les articles, faute de réseau.
9. **Statut** : il s'agit d'une étude ; l'action n'est pas modifiée. M_ph est calculé, comme en 839 et 841, avec la loi GKR appliquée à M_b ponctuel à R_sp.

## Résumé (10 lignes)

1. Code V de 839 et 841 réutilisé. Le modèle (a) reproduit exactement 841 : ε(1e8) = −0,96, ε̄(0,5) = −0,089.
2. ε(M) à z = 0 pour 1e9 / 1e10 / 1e11 / 1e12 : (a) −0,87 / −0,56 / +0,38 / +0,66 ; (b) +0,62 / +3,84 / +3,32 / +2,15 ; (c) +8,5 / +5,4 / +3,3 / +1,9.
3. Gaz dans M_b(b) à z = 0 : 99,5 % / 99,4 % / 93,4 % / 81,8 % aux quatre masses. M_b(b) vaut 2 %, 51 %, 99 % et 121 % de f_b M200.
4. ε̄(z), modèle (b), z = 0 → 10 : +1,02 ; +0,74 ; +0,56 ; +0,32 ; +0,20 ; +0,084 ; +0,053 ; +0,018 ; +0,005.
5. ε̄(z), modèle (a) : −0,003 → −0,128 (z = 1) → −0,003 (z = 10) ; modèle (c) : +1,87 à z = 0.
6. Croissance (a) : σ8 0,926, fσ8 0,876 et 0,877 (C1 tenu, C2 violé).
7. Croissance (b) : σ8 **1,286**, fσ8 **1,609** et **1,512**. Variantes M_c × 0,5 : 1,344 / 1,733 / 1,617 ; M_c × 2 : 1,228 / 1,489 / 1,410.
8. Croissance (c) : σ8 1,540, fσ8 2,19 et 1,98. Toutes les lectures hors protocole de (b) (1,3 M_*, Γ, M_min, bord, halo à z, z = 6, plafond) violent.
9. Cause : avec le gaz retenu, M_b ≈ f_b M200 au-dessus de M_c ~ 1e10 M☉, et la loi GKR donne ε ≈ +2 à +4 sur 1e10–1e11. L'effet est opposé au sens S8.
10. **Verdict V : G-NON.** (b) principal viole C1 et C2, et ses deux variantes violent aussi. La croissance n'est pas respectée avec un contenu baryonique réaliste.
