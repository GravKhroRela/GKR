# 1142 — Rapport du vérificateur indépendant V : lentilles faibles, épuisement et note de l'auteur sur la paroi

Travail indépendant : rien lu dans `E/`.
- Sources lues : PROTOCOLE.md ; gkr_v26_2.tex (Épuisement §197 et annexe §394, Lentilles faibles §244 et annexe §450, Parois §376, questions ouvertes §266–268) ; BILAN 1104 et 1114 ; RAPPORT_V 1114.
- Code réutilisé en lecture seule : `halo.py` (1104/V : Kravtsov 2018, ligne M200c, appliquée à M* ; Dutton–Macciò ; charge 0,84 NFW ; paroi à 12,55 ρ̄) et `core.py` (1102/V : 𝒰1, law_q). La covariance de déprojection et le terme à deux halos sont repris du code V de 881/882, uniquement pour des variantes.
- Données : Mistele+2024, table 1, échantillon « All », 4 tranches.
- Note de l'auteur (10 déc.) : lue comme une donnée à vérifier. Ses scripts (`verifier_paroi.py`, `verifier_cavites.py`) ne sont pas dans le dossier : ils n'ont pas été vus.
- Étiquettes : D démontré, C chiffré sur modèle, I indication.

Scripts et sorties (`/home/claude/gkr/dossier_1142/V/`) :
- `lib1142.py`
- `q1_rex.py` → `out_q1_rex.txt` ; `q1_origin.py` → `out_q1_origin.txt`
- `q2_lensing.py` → `out_q2_lensing.txt` ; `q2_replica882.py` → `out_q2_replica882.txt` ; `q2_sens.py` → `out_q2_sens.txt`
- `q3_wall.py` → `out_q3_wall.txt` ; `q3_configs.py` → `out_q3_configs.txt`

## Verdicts
- **C1 : NON.** Avec l'inventaire de Kravtsov (×1), r_ex vaut 101–254 kpc, et non 250–540. Sous 300 kpc, le modèle ne fait pas jeu égal avec la loi (Δχ² de +8 à +46). Au-delà de 300 kpc, le déficit est de 12 à 17σ, et non de 4,6σ. Les chiffres de l'article ne se retrouvent qu'avec des halos environ deux fois plus massifs (×2).
- **C2 : OUI, l'accord est conditionnel.** Il l'est même doublement : à l'inventaire (×2), et à l'existence d'un équilibre à la loi jusqu'à r_ex, que la v26.2 n'a pas à paroi libre (1114). Un énoncé est proposé plus bas.
- **C3 : PARTIEL.** Les cinq relations analytiques demandées sont exactes ; je les ai re-dérivées et vérifiées numériquement, y compris K_j par variation seconde directe. La positivité tient pour les cinq configurations, et aussi avec l'inventaire de Kravtsov. Mais la note ajoute à l'action plusieurs objets et constantes non dérivés : une coïncidence imposée s_a = s, un inventaire N conservé de rapport ζ universel, et un carré orienté qui change le coût de bord de K_u. Le calcul épais, le test des cavités et la 3D ne sont pas vérifiés.

---

## Q1 — Rayon d'épuisement r_ex (C)

r_ex est le rayon où la charge à la loi, r²ψ_ph(g_b)/G, atteint la charge du domaine jusqu'à la paroi (12,55 ρ̄). Baryons de Hernquist, sans gaz chaud.

| M_b (M⊙) | M200 ×1 | M_dom ×1 | **r_ex ×1** | **r_ex ×2** | article |
|---|---|---|---|---|---|
| 3e9 | 1,35e11 | 1,64e11 | **107** | 215 | 250 |
| 1e10 | 2,27e11 | 2,79e11 | **101** | 202 | — |
| 3e10 | 5,21e11 | 6,53e11 | **137** | 274 | 260 |
| 6e10 (≈ Voie lactée) | 9,52e11 | 1,21e12 | **180** | 359 | 360 |
| 1e11 | 1,72e12 | 2,22e12 | **254** | 508 | 450–540 |

- Pour retrouver les r_ex de l'article, il faut multiplier M200 par **1,8 à 2,3** (250 → ×2,32 ; 260 → ×1,90 ; 360 → ×2,01 ; 450/540 → ×1,77/×2,12).
- **Origine probable de ce facteur** (`out_q1_origin.txt`). La relation de Kravtsov est écrite en masse stellaire. Appliquée à M_b au lieu de M* (comme dans le code de 882), elle donne ×1,2–1,7. Prendre la ligne M_vir au lieu de M200c ajoute ×1,1. Le cumul (ligne M_vir appliquée à M_b) donne ×1,4–2,0 et r_ex = 158–464 kpc, ce qui recouvre les chiffres de l'article.
- **Gaz chaud (tranches KiDS).** Le gaz circumgalactique est baryonique. Il entre dans g_b et augmente donc la masse fantôme exigée par la loi. Il réduit r_ex de 17 à 38 % : ×1, 123/156/232/436 → 100/130/176/290 kpc ; ×2, 246/312/464/878 → 174/227/305/541 kpc. Hypothèses : f_CGM = 0,30/0,36/0,52/0,49 de f_b M200 (protocole 882 : Bregman 2022, Das 2023), profil β = 0,45, r_c = 0,1 R200, coupé à R200. La masse de gaz est rattachée au halo ×1, puisque c'est une donnée SZ.

## Q2 — Lentilles, Mistele+2024 « All » (C)

Modèles et conventions :
- « ex » : loi jusqu'à r_ex, puis newtonien avec toute la charge du domaine.
- « loi » : la loi seule.
- Masses des tranches : log M_b = 10,2/10,65/10,95/11,25, entrées du programme (882).
- χ² « diag » : erreurs statistiques et systématiques en quadrature, comme le demande le protocole. χ² « cov » : covariance de déprojection, en variante.
- 32 points sous 300 kpc, 48 jusqu'à 1 Mpc.
- z : déficit moyen pondéré (données − modèle) entre 300 kpc et 1 Mpc (16 points), en σ ; z > 0 signifie que le modèle est sous les données.

| gaz chaud, dispersion 0,2 dex, 2-halo | loi : χ² <300 diag/cov | ex ×1 | ex ×2 | loi : χ² ≤1 Mpc diag | ex ×1 | ex ×2 | z loi | z ex ×1 | z ex ×2 |
|---|---|---|---|---|---|---|---|---|---|
| non, non, non | 77,1 / 65,7 | 113,1 / 92,9 | 77,8 / 66,4 | 118 | 452 | 192 | +5,2 | +17,5 | +10,1 |
| non, oui, non | 77,1 / 65,7 | 123,2 / 97,6 | 82,3 / 69,4 | 118 | 442 | 203 | +5,2 | +17,3 | +10,6 |
| non, non, oui | 68,8 / 60,6 | 101,6 / 85,3 | 69,4 / 61,2 | 93 | 329 | 136 | +3,1 | +14,3 | +7,6 |
| non, oui, oui | 68,8 / 60,6 | 110,6 / 89,3 | 73,4 / 63,8 | 93 | 325 | 145 | +3,1 | +14,2 | +8,0 |
| oui, non, non | 43,6 / 46,5 | 74,1 / 73,1 | 41,7 / 44,1 | 84 | 384 | 142 | −5,6 | +16,4 | +5,1 |
| oui, oui, non | 43,6 / 46,5 | 60,7 / 59,3 | 38,6 / 42,9 | 84 | 329 | 115 | −5,6 | +15,2 | +5,3 |
| oui, non, oui | 47,3 / 48,9 | 71,4 / 70,9 | 44,8 / 46,1 | 113 | 278 | 117 | −7,3 | +13,2 | +2,7 |
| oui, oui, oui | 47,3 / 48,9 | 57,3 / 56,8 | 40,9 / 44,4 | 113 | 234 | 91 | −7,3 | +12,1 | +3,0 |

Lecture :
- **Sous 300 kpc, inventaire ×1** : Δχ²(ex − loi) = **+10 à +46** en diag et +8 à +32 en cov. Ce n'est pas jeu égal ; le modèle décroche dès 150–250 kpc dans les tranches 1–3.
- **Sous 300 kpc, inventaire ×2** : Δχ² = −6 à +5, donc jeu égal, comme l'écrit l'article.
- **Au-delà de 300 kpc** : déficit de **12 à 17σ** avec ×1, de 2,7 à 10,6σ avec ×2. Jusqu'à 1 Mpc, Δχ² ≈ +120 à +330 (×1).
- **Sensibilité à M_b ± 0,1 dex** (`out_q2_sens.txt`) : ×1 reste à +7 à +22σ au-delà de 300 kpc. Sous 300 kpc, Δχ² reste ≥ +18 dans trois des quatre variantes. La seule exception est +0,1 dex avec gaz chaud, dispersion et terme à deux halos, où le modèle fait mieux que la loi (Δχ² diag −17) : dans ce cas c'est la loi qui dépasse les données.
- **Contrôle de l'origine des chiffres de l'article** (`out_q2_replica882.txt`). Avec la configuration de 882 (ligne M_vir appliquée à M_b, gaz chaud rattaché à ce halo, dispersion, terme à deux halos), je retrouve à peu près l'article : loi χ²cov(<300) = 67 (882 : 71,6 ; article : 73), ex 59, z(ex) = +1,8 à +5,3σ. **Les chiffres de l'article (jeu égal, 4,6σ) supposent donc des halos de 1,4 à 2 fois Kravtsov(M*).**
- La définition exacte du « 4,6σ / 3,7σ » de l'article n'est pas connue de V. Le z ci-dessus est une mesure du même type, mais pas forcément la même.

**Gaz chaud circumgalactique (Das 2023, Bregman 2022) : comment le traiter, et est-ce important ?**
- C'est de la matière baryonique. Il doit entrer dans g_b (la loi le voit et exige plus de charge) et dans la masse newtonienne au-delà de r_ex. Il ne fait pas partie de l'inventaire de charge, puisque 0,84 M200 est déjà la fraction non baryonique.
- Sa masse doit être fixée par les observations SZ. Elle ne doit pas varier avec l'hypothèse faite sur la masse du halo.
- **Il compte beaucoup.** Il vaut 0,9 à 1,7 M_b (×1), et jusqu'à 2–3 M_b s'il est rattaché à des halos ×2.
- Effet sur la loi : χ²(<300) passe de 77 à 44, et le signe de l'écart au-delà de 300 kpc s'inverse (de +5σ sous les données à −6/−7σ au-dessus).
- Effet sur le modèle ex : r_ex diminue de 17 à 38 %, mais la masse ajoutée hors de r_ex compense en partie.
- Incertitudes : la tranche 1 n'a pas de mesure SZ (valeur L* de Bregman) ; f_CGM vaut 0,36 ± 0,31 dans la tranche 2. Le gaz chaud est donc l'incertitude dominante, avec la masse des halos. Tout chiffre de l'article doit indiquer la masse de gaz et la relation masse stellaire–halo employées.

## Q3 — Note de l'auteur sur la paroi

### Relations analytiques (D, vérifiées numériquement, `out_q3_wall.txt`)
1. **Annulation de l'aspiration.** À A et N fixés, ∂_M(Aε) = W'(q − g0 n) car ∂_M q = g0/A. Sur la branche saturée, W' = s, donc −s + W' = 0. Le calcul numérique donne un rapport de 1,00000000. L'expression Aε − sM = (μ0−s)N + DN²/2A − s q_s A/2g0 est exacte, car Aq/g0 = M.
   - Hors saturation, l'aspiration reste : par exemple −0,86 s pour d = 0,29 < q_s.
   - Avec n = ζM/A, on a d = (1−ζ)q. La branche saturée exige donc **q ≥ q_s/(1−ζ) = 13,3 (km/s)²/kpc sur toute la paroi**, ce qui borne R ≤ (GM/13,3)^½.
2. **Bilan mince.** En dérivant E(R) = ∫H dV + DN²/2A − s q_s A/2g0 + T0 A, on obtient R[B+𝒰1(q)] + 2g0T0 = s q_s + Lq², avec L = Dζ²/g0. Exact : l'écart entre dérivée numérique et formule est inférieur à 1e-5.
3. **Raideur K_R** = (s q_s + 5Lq²)/R − 2q𝒰1'(q) : exacte (E'' numérique 5520,8 contre 5520,3).
4. **Raideur K_j.** Je l'ai dérivée indépendamment : la variation seconde de l'aire donne η²[1 + j(j+1)/2] ; l'excès ∫q dA − g0M vaut (q/2)∫|∇_Ωη|² ; il faut ajouter le terme de volume et utiliser l'équilibre. Le résultat, H_d − 2q𝒰1' + j(j+1)[sq/R − H_d/2], est identique à la forme de la note.
   - Vérification par variation seconde directe d'une déformation P_j axisymétrique : j = 1/2/3/6 donnent 8321/23521/46318/160255 contre 8319/23519/46319/160321 pour la formule.
5. **Largeur 8w/3.** t(u = 0,9) = −4/3 et t(u = 0,1) = +4/3. Le profil u = (1 − t/√(1+t²))/2 annule exactement le carré (résidu 4e-16) quand w = ℓ√(1+q_s²/q²).
   - Avec ℓ = √0,1 kpc, la largeur vaut 0,844–0,850 kpc.
   - Près de u = 0 ou 1, le terme croisé est en u^{5/2} : le coefficient quadratique est bien conservé.
6. Contrôles annexes :
   - q𝒱'' − 𝒱' = q²/[a0(1−q/a0)^{3/2}] : exact.
   - 𝒰1'(q) − q = 𝒱'(q) de l'article, et la racine coïncide avec law_q.
   - Intervalles sans excitations : je trouve 7,13–9,73 et 24,95–25,26 (note : 7,18–9,78 et 25,13–25,42). Ils sont bien disjoints ; l'écart vient probablement d'une constante.

### Positivité pour les cinq configurations (C, `out_q3_configs.txt`)
Modèle de la note : g_b = GM_b/(r+0,015 r_ex)², charge à la loi jusqu'à r_ex. Racine mince unique R = 280/426/539/635/675 kpc (note, calcul épais : 286/434/548/645/686).

| cas | K_R/B | K_1/B | (sq/R − H_d/2)/B | d/q_s | 8w/3 (kpc) |
|---|---|---|---|---|---|
| 3e9, 250 | 3,91 | 5,95 | 2,71 | 1,58 | 0,847 |
| 3e10, 260 | 4,49 | 4,85 | 2,40 | 2,24 | 0,845 |
| 6e10, 360 | 4,82 | 4,01 | 2,22 | 2,73 | 0,845 |
| 1e11, 450 | 5,08 | 3,26 | 2,10 | 3,17 | 0,844 |
| 1e11, 540 | 5,19 | 2,92 | 2,05 | 3,37 | 0,844 |

- Les plages de la note sont retrouvées : 3,91–5,20 ; 2,89–5,94 (je trouve 2,92–5,95) ; 2,05–2,71. Elles sont évaluées aux racines minces.
- Aux R du tableau épais, toutes les grandeurs restent positives (K_R/B = 3,5–4,8).
- **Point important : les r_ex de la note sont ceux de l'article, donc ceux de l'inventaire ×2.**
- Refait avec l'inventaire de Kravtsov ×1 (M = M_dom) : racine unique à R = 209/338/420/520 kpc, soit R/r_ex = 1,9–2,5. Tout reste positif et saturé (K_R/B = 3,4–4,8 ; K_1/B = 4,2–6,4 ; d/q_s = 1,2–2,6). La marge de saturation est faible pour 3e9 (d = 2,43 contre q_s = 2).
- Le mécanisme mince ne dépend donc pas de l'inventaire. **Mais il ne change rien au problème des lentilles** : la position de la paroi au-delà de r_ex n'affecte pas V_c, et le déficit de Q2 vient de l'inventaire.

### Ce que la note ajoute à l'action
1. Une énergie de surface ∫|∇λ| ε(n,q) dV. Elle est non analytique en ∇λ et n'est réalisée que pour une transition monotone, alignée sur C (|∇λ|q = −∇λ·C). Elle introduit :
   - un **nouveau champ de surface n** (excitations de rotors) et sa charge conservée **N** ;
   - les constantes **μ0** (proposée = s + L_s a0, soit ≈ 1750 s), **D** (ou L = Dζ²/g0 = 750 kpc), **L_s = s/q_s** (q_s = 2 (km/s)²/kpc, L_s ≈ 30,8 Mpc) et **s_a** (posée égale à σ*²) ;
   - une tension facultative **T0** (posée à 0).
2. Une condition initiale universelle **ζ = N/M = 0,85**. Sa production, sa conservation dans les fusions et sa transmission ne sont pas dérivées, comme la note le reconnaît.
3. Le **carré orienté** (K_u/2)|∇u + 4[u(1−u)]^{3/2} C/(ℓ√(q²+q_s²))|². C'est un nouveau couplage u–C, impair en C. Il réemploie ℓ = √κ (la longueur de la cohésion) dans un autre rôle, et q_s.
4. La prescription de partage Λ = Σλ_k avec les coordonnées v_k : une nouvelle structure pour plusieurs domaines.
5. Les choix du test mince et du calcul épais diffèrent : Π1 sans soustraction du fond dans l'un, avec dans l'autre.

### Respect des règles du programme
- **Équivalence (masse inerte = masse grave de la charge)** : respectée formellement. Le terme cinétique de Ψ et son couplage métrique ne changent pas.
  - La nouvelle énergie lit le flux de la charge au repos. Elle agit sur la charge à la paroi et pas sur les baryons. Son effet net n'est nul que sur la branche saturée ; ailleurs (paroi lointaine où q < 13,3, portion non alignée, satellites, filaments), il reste une force propre à la charge, d'ordre s par unité de masse.
  - L'énergie de paroi gravite elle aussi : μ0 N/c² ≈ 1e-3 M avec le μ0 proposé. C'est faible, mais à vérifier.
- **Terme propre à une phase sans raison physique** : partiellement en défaut.
  - Une énergie d'interface en |∇λ| est physiquement naturelle.
  - En revanche, l'égalité s_a = s n'a pas d'origine. Elle est imposée et doit tenir à 7,5e-4 près, d'après le critère de la note.
  - Le carré orienté distingue un bord extérieur (u décroissant le long de C) d'une cavité ou d'une interface interne. La note propose de le réserver au bord extérieur, ce qui serait une règle par type d'interface tant que la prescription Λ n'est pas adoptée.
  - **Conséquence non examinée par la note :** sur son profil préféré, le carré s'annule. Le bord extérieur d'un domaine isolé ne coûte donc presque plus de gradient de K_u. Or ce coût fondait le tri des naines (§213 : V_∞ = 16,5 km/s, Aquarius et CVnIdwA non polarisables, SPARC à 97 %).
    - Le seuil linéaire (Hardy) est conservé, puisque le coefficient quadratique ne change pas.
    - Mais l'état polarisé à paroi mince devient bien moins coûteux : les naines isolées « non polarisables » pourraient n'être que métastables. Le tri par K_u et la calibration de 1103 sont à refaire.

### Ce qui reste à vérifier
- Le calcul épais : cinq coordonnées, ΔE/(sM), hessien. Les scripts de la note n'ont pas été fournis.
- Le test des cavités (T, τ, max|v|/τ) et la nucléation d'amplitude finie.
- Les modes couplés charge–vide–paroi en 3D, et la légèreté du premier mode à 3e9.
- Le seuil des groupes et la non-percolation avec l'énergie de surface.
- Le tri des naines isolées (point ci-dessus).
- Le Grand Nuage et les satellites avec Λ.
- Une dynamique causale complète, ainsi que l'origine de N et de s_a = s.

---

## C1–C3

**C1 : NON.**
- Corriger : r_ex ≈ 105, 140, 180 et 255 kpc pour M_b = 3e9, 3e10, 6e10 (≈ Voie lactée) et 1e11 M⊙. Avec le gaz chaud des tranches KiDS : 100–290 kpc.
- χ²(<300 kpc), modèle « ex » contre loi : Δχ² = +10 à +46 (diag) selon le gaz chaud, la dispersion et le terme à deux halos.
- Au-delà de 300 kpc : déficit de 12–17σ, et non 4,6σ.
- Les chiffres de l'article ne valent qu'avec des halos ×1,8–2,3. Ces halos viennent de la ligne M_vir de Kravtsov appliquée à M_b au lieu de M*.

**C2 : OUI, conditionnel.** Énoncé proposé pour l'article :
« Sous 300 kpc, la théorie ne fait jeu égal avec la loi que sous deux conditions. (i) Les halos hérités sont environ deux fois plus massifs que ne le donne la relation de Kravtsov (2018) appliquée à la masse stellaire ; avec cette relation, Δχ² ≈ +10 à +46 sur 32 points. (ii) La loi est réalisée au repos jusqu'à r_ex, ce que la v26.2 n'assure pas à paroi libre (1114) ; la solution de paroi proposée par l'auteur n'est pas encore validée. Le gaz chaud circumgalactique déplace le χ² de la loi de ~30 et domine l'incertitude. »

**C3 : PARTIEL.**
- Les cinq relations analytiques sont exactes, et K_j a été confirmé par variation seconde directe. La positivité est vérifiée dans les cinq cas, et aussi avec l'inventaire de Kravtsov.
- En revanche, la solution repose sur de nouvelles quantités (n, N, ζ, μ0, D, L_s, s_a = s, T0, le carré orienté, la prescription Λ), sur une coïncidence imposée s_a = s, et sur une saturation qui exige q ≥ 13 (km/s)²/kpc au bord.
- Elle supprime de fait le coût de bord de K_u pour les domaines isolés, ce qui rouvre le tri des naines.
- Le calcul épais, les cavités et la 3D n'ont pas été vérifiés.
