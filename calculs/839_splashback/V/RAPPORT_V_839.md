# Rapport V — dossier 839 : phase souple bornée par le rayon de splashback

V, 2 déc. 2026. Calcul indépendant à partir de `PROTOCOLE_839.md` et de `PROTOCOLE_838.md`. Je n'ai lu aucun fichier E/.

**Code**
- `V/v839.py` : R200m, R_sp, modèle S, f_sat, parties A, B et C.
- `V/v839_run.py` : exécution complète.
- `V/v839_extra.py` : partie B en fonction de z et plages de masse.

**Modules repris de mes V antérieurs, sans modification de fond**
- `v838.py` : copie de V/838, seul le chemin `HERE` change. Il contient la projection ΔΣ, le terme à deux halos BBKS et le biais de Sheth–Tormen.
- `vbase.py` : loi, NFW, Moster, Dutton–Macciò.
- `v837cos.py` : BBKS, croissance, fonction de masse de Sheth–Tormen de 837.

**Sorties** : `run_principal.out`, `run_extra.out`.

**Exécution** : `python3 -I -B`, numpy/scipy seulement.

**Contrôle de continuité** : χ²(L, f_sat = 1) redonne exactement les valeurs de V/838 :
- D1 : 20,70 (b ST) et 18,61 (b = 0) ;
- D2 : 105,78 et 128,76 ;
- D3 : 249,30 et 258,82.

## 1. Rayon de splashback (galaxie KiDS moyenne, log M_gal = 10,69, z = 0,22)

**Halo de 838.** On prend M_* = M_gal/1,3, puis Moster z = 0 donne log M200c = 12,066 avec c(Dutton–Macciò) = 8,235. On en tire R200c = 222,5 kpc sur ρ_c(0).

**Passage à R200m.** R200m est le rayon où la densité moyenne du NFW vaut 200 ρ̄_m(0,22), en physique : R200m = 280,1 kpc, soit R200m/R200c = 1,2587. On a Ω_m(0,22) = 0,4550.

| Γ | R_sp/R200m | R_sp [kpc] | **R_sp/R200c** |
|---|---|---|---|
| 0,5 | 1,4435 | 404,3 | **1,817** |
| 1,5 (principal) | 1,2267 | 343,6 | **1,544** |
| 3 | 1,0100 | 282,9 | **1,271** |

**Variante de lecture** : halo défini sur ρ_c(0,22) et c de Dutton–Macciò 2014 à z = 0,22. On obtient R200c = 206,2 kpc et R_sp/R200c = 1,999 / 1,699 / 1,398. Je retiens le halo de 838 (ρ_c(0)) pour rester cohérent avec la partie A.

**Tranches D3, Γ = 1,5.** R_sp = 173 / 298 / 413 / 596 kpc. Le rapport R_sp/R200c vaut de 1,538 à 1,550.

## 2. Partie A — lentilles

**Modèle S.** C'est H1 de 838 avec R_w = R_sp : M = M_loi(r) pour r ≤ R_sp, puis M_ph(R_sp) + M_NFW(r) − M_NFW(R_sp). La projection, la troncature à 20 Mpc et le terme à deux halos sont ceux de V/838.

**f_sat (lecture principale).** On multiplie le modèle total (1 halo + 2 halos) par f_sat pour R > 0,3 Mpc. Pour D1/D2, cela concerne 8 classes sur 15 (R de 360 à 2223 kpc).
- Variante : f_sat sur le seul terme à un halo (§4).

Notations : S(f) et L(f) sont les χ² avec f_sat = f. N = 15, 15 et 60 pour D1, D2 et D3.

### Γ = 1,5 (principal)
| jeu | b | S(1) | L(1) | S(1,3) | L(1,3) | S1−L1 | **S1,3−L1** | **S1,3−L1,3** |
|---|---|---|---|---|---|---|---|---|
| D1 | ST | 17,90 | 20,70 | 16,95 | 27,92 | **−2,80** | −3,75 | −10,97 |
| D1 | 0 | 20,87 | 18,61 | 18,31 | 20,73 | +2,26 | −0,29 | −2,41 |
| D2 | ST | 182,62 | 105,78 | 96,21 | 91,27 | +76,85 | **−9,57** | **+4,94** |
| D2 | 0 | 272,51 | 128,76 | 179,64 | 61,62 | +143,75 | +50,88 | +118,03 |
| D3 | ST | 277,75 | 249,30 | 218,51 | 251,97 | +28,45 | **−30,79** | **−33,46** |
| D3 | 0 | 349,92 | 258,82 | 266,20 | 193,76 | +91,10 | +7,37 | +72,44 |

### Γ = 0,5
| jeu | b | S(1) | L(1) | S(1,3) | L(1,3) | S1−L1 | S1,3−L1 | S1,3−L1,3 |
|---|---|---|---|---|---|---|---|---|
| D1 | ST | 17,83 | 20,70 | 18,10 | 27,92 | −2,87 | −2,60 | −9,82 |
| D1 | 0 | 20,39 | 18,61 | 18,78 | 20,73 | +1,79 | +0,17 | −1,95 |
| D2 | ST | 158,49 | 105,78 | 83,31 | 91,27 | +52,71 | −22,47 | −7,97 |
| D2 | 0 | 242,97 | 128,76 | 157,60 | 61,62 | +114,21 | +28,84 | +95,99 |
| D3 | ST | 265,50 | 249,30 | 208,92 | 251,97 | +16,20 | −40,38 | −43,05 |
| D3 | 0 | 333,84 | 258,82 | 250,15 | 193,76 | +75,02 | −8,68 | +56,39 |

### Γ = 3
| jeu | b | S(1) | L(1) | S(1,3) | L(1,3) | S1−L1 | S1,3−L1 | S1,3−L1,3 |
|---|---|---|---|---|---|---|---|---|
| D1 | ST | 18,03 | 20,70 | 16,25 | 27,92 | −2,67 | −4,45 | −11,67 |
| D1 | 0 | 21,37 | 18,61 | 18,23 | 20,73 | +2,76 | −0,38 | −2,50 |
| D2 | ST | 207,15 | 105,78 | 115,56 | 91,27 | +101,38 | +9,78 | **+24,29** |
| D2 | 0 | 301,87 | 128,76 | 207,19 | 61,62 | +173,11 | +78,43 | +145,58 |
| D3 | ST | 294,58 | 249,30 | 229,36 | 251,97 | +45,28 | −19,94 | −22,61 |
| D3 | 0 | 370,28 | 258,82 | 283,01 | 193,76 | +111,46 | +24,19 | +89,26 |

### Critère A (b ST, Γ = 1,5)

**Résultat : A est tenu.**
- **D1** : S − L = −2,80 (f_sat = 1 des deux côtés) et −3,75 (S à 1,3 contre L à 1). Le critère est tenu.
- **D2 entier, f_sat = 1,3** :
  - −9,57 contre L(1) ;
  - +4,94 contre L(1,3).
  - Le critère est tenu dans les deux comparaisons.
- **D3 entier, f_sat = 1,3** : −30,8 contre L(1) et −33,5 contre L(1,3). Le critère est tenu.
- **Sans contamination (f_sat = 1)** : A est violé sur D2 (+76,9) et sur D3 (+28,5). A n'est donc tenu **qu'avec f_sat = 1,3**.

**Sensibilités**
- **Γ = 0,5** : tenu partout (D2 −22,5 / −8,0).
- **Γ = 3** : D2 donne +9,78 contre L(1), à la limite, et +24,3 contre L(1,3). Le critère est violé dans cette seconde comparaison.
- **b = 0** : A est violé sur D2 à tout Γ (≥ +28,8), et sur D3 dès Γ = 1,5 en comparaison L(1,3).

## 3. Partie B — croissance

**Calcul**
- Halos de M200c = 10^10,5 à 10^13 M☉, NFW Dutton–Macciò sur ρ_c(0).
- Masse baryonique : M_b = 1,3 M_*(Moster z = 0), par la convention de 838.
- On calcule R_sp(Γ, z), puis :
  - ε = M_loi(R_sp; M_b) / [M_b + M_NFW(<R_sp)] − 1 ;
  - F = M_NFW(<R_sp)/M200 ;
  - ε̄ = ∫ (dn_ST/dlnM) M F ε dlnM / ρ̄_m, avec la fonction de masse de V/837 (BBKS, σ8 = 0,811).

**Lecture** : le principal est à z = 0 (halos actuels, croissance tardive de 837). Le tableau donne aussi z = 0,22, l'époque des lentilles.

**ε(M), Γ = 1,5**

| log M200 | z = 0 : ε | z = 0 : F | z = 0,22 : ε | z = 0,22 : F |
|---|---|---|---|---|
| 10,5 | −0,211 | 1,326 | −0,284 | 1,230 |
| 11,0 | +0,377 | 1,344 | +0,251 | 1,242 |
| 11,5 | +0,960 | 1,364 | +0,783 | 1,255 |
| 12,0 | +0,663 | 1,385 | +0,517 | 1,269 |
| 12,5 | +0,032 | 1,408 | −0,055 | 1,284 |
| 13,0 | −0,399 | 1,433 | −0,448 | 1,300 |

- **Maximum.** ε atteint +0,98 vers log M = 11,6 (z = 0).
- **Plages où |ε| ≤ 0,07.** Il n'y a que deux bandes étroites autour des changements de signe :
  - à z = 0 : [10,65 ; 10,76] et [12,47 ; 12,60] ;
  - à z = 0,22 : [10,73 ; 10,85] et [12,38 ; 12,51].
- Pour la galaxie KiDS moyenne à z = 0,22, ε = +0,44.

**ε̄ (pondération par la masse, normalisée à ρ̄_m)**

| | Γ = 0,5 | **Γ = 1,5** | Γ = 3 |
|---|---|---|---|
| z = 0 | +0,156 | **+0,106** | +0,059 |
| z = 0,22 | +0,105 | +0,066 | +0,030 |

- Poids ∫ n M F dM / ρ̄_m ≈ 0,32 (z = 0, Γ = 1,5). La moyenne propre aux halos de galaxies est donc ⟨ε⟩ = +0,33.
- Tendance avec z (Γ = 1,5) : ε̄ = +0,033 à z = 0,5 et +0,000 à z = 1.

**Critère B (|ε̄| ≤ 0,07)**
- **Violé dans le principal** (z = 0, Γ = 1,5 : +0,106).
- Tenu seulement si on prend z = 0,22 (+0,066, à la limite) ou Γ = 3 (+0,059).
- Par masse, |ε| ≤ 0,07 ne vaut que sur ~0,1 dex autour de 10^10,7 et 10^12,5. Partout ailleurs, |ε| atteint 0,2 à 1.

## 4. Partie C — SPARC

**Calcul.** M_* = 0,5 L[3.6] (colonne 8). Halo de Moster z = 0, avec c de Dutton–Macciò et R200c sur ρ_c(0). R_sp à z = 0, avec Ω_m = 0,315 et R200m sur 200 ρ̄_m(0). On utilise les 175 galaxies et 3391 points (colonne 1 de rotmod).

**Résultat : 3391/3391 = 100,000 % des points à l'intérieur de R_sp**, pour les trois valeurs de Γ.
- Le pire cas est UGC00128 : R_max/R_sp = 0,22 (Γ = 1,5), soit 0,27 avec Γ = 3.
- **Critère C tenu**, avec une très large marge.

## 5. Verdict

| critère | principal | sensibilités |
|---|---|---|
| A | **tenu**, mais seulement grâce à f_sat = 1,3 (f_sat = 1 : D2 +76,9, D3 +28,5) | violé avec b = 0 ; avec Γ = 3, D2 donne +24,3 contre L(1,3) |
| B | **violé** : ε̄ = +0,106 > 0,07 | tenu à z = 0,22 (+0,066) ou avec Γ = 3 (+0,059) ; violé à Γ = 0,5 |
| C | **tenu** (100 %) | — |

**Lecture de la grille de verdicts**
- **SB-OUI** est exclu, puisque B est violé dans le principal.
- **SB-NON** demande « A ou B violé dans toutes les lectures ». Ce n'est le cas ni de A (tenu avec f_sat = 1,3) ni de B (tenu dans deux lectures).
- **SB-PARTIEL** s'applique : A n'est tenu qu'avec f_sat = 1,3, et B n'est tenu ni dans le principal ni pour l'ensemble des masses.

**Verdict V : SB-PARTIEL, à la limite de SB-NON pour la partie B.** Le seuil de 0,07 n'est atteint que par des lectures secondaires (époque z = 0,22, Γ = 3). Pour toutes les masses sauf deux bandes de 0,1 dex, |ε(M)| vaut de 0,2 à 1.

## 6. Ambiguïtés et lectures

1. **Définition du halo pour R200m.**
   - Choix : M200c sur ρ_c(0) (convention de 838), puis R200m sur 200 ρ̄_m(z) physique, en gardant le même profil NFW.
   - Variante ρ_c(z) : R_sp/R200c passe de 1,544 à 1,699 (Γ = 1,5). Je ne l'ai pas propagée aux χ². Elle déplace R_sp d'environ +10 % en rapport à R200c, mais R200c lui-même baisse ; R_sp vaut 350 kpc au lieu de 344.
2. **Application de f_sat.**
   - Principal : sur le modèle total au-delà de R = 0,3 Mpc, en R projeté. Pour D1/D2, R est calculé avec M_gal = 10^10,69 ; pour D3, on utilise les R publiés.
   - Variante sur le seul terme à un halo, avec Γ = 1,5 et b ST :
     - D2 : S1,3 − L1 = +3,75 (tenu) et S1,3 − L1,3 = +31,05 (violé) ;
     - D3 : −29,1 et −9,0 ;
     - D1 : −3,9 et −9,0.
   - Dans cette variante, A ne tient donc que contre L(1).
3. **Référence L dans le critère A.**
   - Le protocole dit « avec f_sat = 1,3 sur D2 et D3 … Comparer aussi à L avec f_sat = 1,3 ». Je lis la comparaison principale contre L(f_sat = 1), et la seconde contre L(1,3) ; les deux sont données.
   - Dans le principal (Γ = 1,5, b ST, f_sat sur le total), les deux comparaisons passent.
   - Remarque : f_sat = 1,3 améliore fortement L avec b = 0 sur D2 (128,8 → 61,6). Avec b ST, l'amélioration est faible (105,8 → 91,3).
4. **Part de f_sat dans A.** Sans f_sat, S est fortement rejeté par KiDS (+77 sur D2, +28 sur D3). Le résultat A repose entièrement sur la correction de contamination de 30 %, appliquée en bloc au-delà de 0,3 Mpc.
5. **D1 ne discrimine toujours pas.** Tous les |Δχ²| sont ≤ 11 et S est légèrement préféré. Le juge effectif est KiDS.
6. **Époque de la partie B.**
   - Le protocole ne fixe pas z ; j'ai pris z = 0 en principal. ε̄ décroît avec z : 0,106 / 0,066 / 0,033 / 0,000 à z = 0 / 0,22 / 0,5 / 1.
   - Aux z > 0, j'ai gardé Moster et Dutton–Macciò z = 0 ainsi que ρ_c(0) pour M200. Seuls R200m, Ω_m(z), la fonction de masse et R_sp évoluent. C'est une approximation.
7. **Normalisation de ε̄.** La normalisation par ρ̄_m (et non par ∫ n M F dM) dilue ε par la fraction de masse dans ces halos, environ 0,32. La moyenne propre aux halos de galaxies vaut +0,33 (z = 0) et +0,22 (z = 0,22). B n'est atteint qu'au prix de cette dilution.
8. **M_b dans la partie B.** J'ai pris M_b = 1,3 M_*(Moster), sans gaz chaud ni baryons hors galaxie.
   - Le signe de ε dépend fortement de M_b, parce que M_ph ∝ √M_b en régime profond.
   - Une autre convention, par exemple M_b = f_b M200, changerait ε de façon importante.
9. **SPARC.** Galaxies à L faible : Moster est extrapolé très bas (M_* min = 10^6,78), mais R_sp reste ≥ 86 kpc (Γ = 1,5) et ≥ 71 kpc (Γ = 3), bien au-delà des points mesurés. Le résultat de C est robuste.

## 7. Résumé (10 lignes)

1. Galaxie KiDS moyenne (log M200c = 12,07, R200c = 222,5 kpc, z = 0,22) : R_sp/R200c = 1,817 / 1,544 / 1,271 pour Γ = 0,5 / 1,5 / 3, avec R200m/R200c = 1,259.
2. A, D1 (b ST, Γ = 1,5) : χ² S/L = 17,90/20,70 (f_sat = 1) et 16,95/27,92 (f_sat = 1,3) ; S − L = −2,8. Le critère est tenu.
3. A, D2 entier, f_sat = 1,3 : S = 96,2 contre L = 105,8 (f = 1) et 91,3 (f = 1,3) ; écarts −9,6 et +4,9, tenu. Avec f_sat = 1 : +76,9, violé.
4. A, D3 entier, f_sat = 1,3 : S = 218,5 contre L = 249,3 et 252,0 ; écarts −30,8 et −33,5, tenu. Avec f_sat = 1 : +28,5.
5. Avec b = 0 : D2 S − L ≥ +50 à Γ = 1,5 (f_sat = 1,3), donc A est violé. Avec Γ = 3, D2 donne +24,3 contre L(1,3).
6. A est donc tenu dans le principal, mais uniquement grâce à f_sat = 1,3.
7. B : ε(M) va de −0,21 (10^10,5) à +0,96 (10^11,5), puis −0,40 (10^13) ; ε̄ = +0,106 (z = 0, Γ = 1,5), au-delà de 0,07, donc violé.
8. B est tenu seulement à z = 0,22 (+0,066) ou à Γ = 3 (+0,059). Par masse, |ε| ≤ 0,07 ne vaut que sur deux bandes de 0,1 dex.
9. C : 3391/3391 points SPARC (100 %) dans R_sp ; le pire cas a R_max/R_sp = 0,22, donc le critère est tenu.
10. **Verdict V : SB-PARTIEL** (A seulement avec f_sat = 1,3 ; B violé dans le principal, tenu dans deux lectures secondaires), à la limite de SB-NON pour B.
