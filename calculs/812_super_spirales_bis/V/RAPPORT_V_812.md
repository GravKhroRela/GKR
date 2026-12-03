# Rapport du vérificateur indépendant (V) — dossier 812, super-spirales bis

Rédigé le 1er décembre 2026. V n'a lu ni `812/E/` ni aucun autre dossier E/ ou 810/V. Sources lues : `PROTOCOLE_812.md`, `donnees/diteodoro23_ar5iv_2e_extraction.csv` et `807_carte_separation/PROTOCOLE_807.md`. Ce dernier cite Moster 2013 sans en donner les paramètres.

Fichiers produits :
- `V/v812.py` : calcul complet ;
- `V/sortie_brute_v812.md` : sortie brute, avec les tableaux des variantes ;
- `V/limites_v812.py` et `V/sortie_limites_v812.txt` : cas limites et test à 401 rayons.

Exécution : `python3 -I -B`, avec numpy et scipy.

## 1. Mise en œuvre

**Baryons**
- Disque stellaire de Freeman : V² = (2GM/R_d) y² [I0K0 − I1K1](y), avec y = r/(2R_d) et M = M*(1 − B/T). Le calcul utilise les fonctions de Bessel mises à l'échelle (i0e, k0e…).
- Gaz : même formule, de masse 10^logMgas (facteur 1,36 déjà inclus) et de rayon 2R_d.
- Bulbe de Hernquist : V² = G M_b r/(r + a)², avec a = 0,1 R_d et M_b = (B/T) M*. Il ne concerne que NGC1167, NGC1324, NGC2713, NGC5635 et UGC08179.
- R_d = 10^logjs / (2 V_flat), en kpc.

**Loi**
- g_N = V_bar²/r. On résout g_N = 2B(y − D(y)) en y par brentq ; la fonction y − D est strictement croissante, ce qui a été vérifié.
- g = B(2y − D) et V = √(g r), avec B = 6a0 et a0 = 1,132e-10.

**Phase figée**
- V² = V_bar² + 0,84 V_NFW².
- R200 est défini à 200 ρ_c, avec H0 = 67,4, ce qui donne ρ_c = 8,533e-27 kg/m³.
- c = 10^(0,905 − 0,101 log(M200 h/10¹²)).
- Famille M : M200 obtenu par inversion de Moster 2013 (paramètres de l'énoncé).
- Famille F : on cherche la racine de V_pred(M200) = V_flat sur [log(M_b/0,157) ; 15]. La croissance de V_pred avec M200 a été vérifiée sur une grille de 60 points pour chaque objet.

**Fenêtre et écarts**
- V_pred est la moyenne de V_c sur 41 rayons régulièrement espacés de [4 ; 8] R_d.
- σ_L, σ_F, Δ_L et Δ_F sont calculés selon les formules du protocole.

### Interprétations de la lettre du protocole (déclarées)

1. **Paramètres de Moster.** PROTOCOLE_807 ne les donne pas. J'ai utilisé log M1 = 11,590, N = 0,0351, β = 1,376 et γ = 0,608. Les masses sont prises en M☉ sans correction en h, et M200 est assimilé à M200c.
2. **Incertitude de M* (elogMs) en M2 et M3.** La table 3 ne fournit pas d'erreur pour logMs_W1. J'ai pris 0,2 dex, l'« erreur typique de la table 1 » indiquée dans l'en-tête des données. En M1, j'ai utilisé elogMs_dec.
3. **Masses.** M_b = M* + M_gas, où M* inclut le bulbe. La famille M utilise le M* de la convention testée. La borne inférieure de la famille F utilise le M_b de la convention testée.
4. **V_pred** est la moyenne de V, et non de V².
5. **Classement d'un objet H** qui n'est ni « passe en figé » ni « décrit par la loi » : il est noté « aucun ». Toutes les inégalités sont strictes là où le protocole écrit « < », et larges pour « ≤ 2σ ».
6. **Contrôle de chaîne.** Un objet dont la famille F n'est pas « capable » compterait comme un échec. Ce cas ne se produit pas : les 15 objets sont capables.
7. **Verdict sans NGC5635 ni UGC12591** (information). La condition « T2 ≥ 2/3 » est lue comme la fraction T2/n_H ≥ 2/3, ce qui exige 1/1. La condition RÉFUTÉ (« au moins 2 H ») est appliquée telle quelle ; elle est donc inatteignable avec un seul objet H.
8. **Seuil.** V_seuil = 243,5√2 = 344,36 km/s. Aucun objet ne se trouve entre 344,3 et 344,36, donc cela ne change rien.

## 2. Contrôles internes

| Contrôle | Résultat |
|---|---|
| Pic de Freeman | r = 2,150 R_d, V_max = 0,62213 √(GM/R_d). Attendu : environ 2,15 R_d et 0,622. |
| Freeman comparé à une intégrale de Hankel indépendante (Σ̃(k) = Σ0 R_d²/(1 + k²R_d²)^{3/2}, intégration par quad) | Écarts relatifs ≤ 4,4e-7 pour r = 0,5 à 12 R_d |
| Freeman à 200 R_d | V²r/(GM) = 1,0001, soit la limite képlérienne |
| NFW, log M200 = 12 | R200 = 211,57 kpc. Densité moyenne : 200,00 ρ_c. V200 = V(R200) = 142,60 km/s. V_max = 165,42 km/s à 2,1626 r_s, identique à la valeur analytique. c = 8,36. |
| Moster | Aller-retour exact. log M* = 11,2 → log M200 = 13,54 ; 10,9 → 12,78 ; 11,6 → 14,56. |
| Limites de la loi | Régime faible : g → √(a0 g_N), avec un facteur 1,006 à g_N = 1e-14. Régime fort : g → g_N + a0 (exact à 1e-8). |
| Discrétisation | Avec 401 rayons au lieu de 41 : verdict et classements identiques. z_F(UGC12811) passe de 1,9978 à 1,9982. |

## 3. Convention principale : M1, R×1, B/T = 0,2, fenêtre [4 ; 8]

Unités : vitesses en km/s, R_d en kpc, masses en log M☉, écarts en dex.

| Objet | V_flat | R_d | log M_b | V_loi | V_F(M) | Δ_L | Δ_F | σ_L | σ_F | \|Δ_L\|/σ_L | \|Δ_F\|/σ_F | Groupe | Classement | Famille F | log M200 requis (F) | logMh table 3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NGC0338 | 234 | 5,49 | 11,251 | 271,1 | 355,3 | −0,064 | −0,181 | 0,050 | 0,112 | 1,28 | 1,62 | L | loi | capable | 12,18 | 12,1 ± 0,3 |
| NGC1167 | 291 | 3,85 | 11,251 | 282,7 | 338,1 | +0,013 | −0,065 | 0,052 | 0,113 | 0,24 | 0,58 | L | loi | capable | 12,88 | 12,7 ± 0,3 |
| NGC1324 | 261 | 6,06 | 11,241 | 263,6 | 359,3 | −0,004 | −0,139 | 0,046 | 0,110 | 0,09 | 1,26 | L | loi | capable | 12,59 | 12,6 ± 0,4 |
| NGC2599 | 176 | 6,51 | 10,964 | 217,9 | 259,4 | −0,093 | −0,168 | 0,094 | 0,137 | 0,99 | 1,23 | L | loi | capable | 11,88 | 11,7 ± 0,2 |
| NGC2713 | 276 | 9,08 | 11,521 | 307,1 | 528,7 | −0,046 | −0,282 | 0,053 | 0,113 | 0,88 | 2,49 | L | loi | capable | 12,52 | 12,2 ± 0,3 |
| NGC2862 | 260 | 5,30 | 11,333 | 289,5 | 387,9 | −0,047 | −0,174 | 0,044 | 0,109 | 1,05 | 1,59 | L | loi | capable | 12,36 | 12,4 ± 0,2 |
| NGC5440 | 303 | 5,22 | 11,279 | 277,9 | 354,9 | +0,038 | −0,069 | 0,046 | 0,110 | 0,81 | 0,62 | L | **non** | capable | 12,99 | 12,6 ± 0,1 |
| NGC5533 | 223 | 4,37 | 11,019 | 235,0 | 256,2 | −0,023 | −0,060 | 0,043 | 0,109 | 0,53 | 0,55 | L | loi | capable | 12,33 | 12,2 ± 0,1 |
| NGC5635 | 354 | 4,79 | 11,241 | 271,5 | 345,7 | +0,115 | +0,010 | 0,039 | 0,107 | 2,95 | 0,10 | H | **passe en figé** | capable | 13,63 | 13,4 ± 0,5 |
| NGC5790 | 292 | 7,83 | 11,527 | 316,7 | 509,2 | −0,035 | −0,242 | 0,052 | 0,113 | 0,68 | 2,14 | L | loi | capable | 12,59 | 12,7 ± 0,3 |
| UGC02849 | 231 | 9,23 | 11,264 | 258,9 | 391,6 | −0,050 | −0,229 | 0,083 | 0,130 | 0,60 | 1,76 | L | loi | capable | 12,34 | 12,3 ± 0,3 |
| UGC02885 | 278 | 7,33 | 11,297 | 270,1 | 376,7 | +0,013 | −0,132 | 0,051 | 0,112 | 0,25 | 1,17 | L | loi | capable | 12,72 | 12,5 ± 0,2 |
| UGC08179 | 318 | 10,39 | 11,497 | 297,0 | 500,9 | +0,030 | −0,197 | 0,044 | 0,109 | 0,67 | 1,80 | L | loi | capable | 12,92 | 12,6 ± 0,4 |
| UGC12591 | 450 | 7,17 | 11,611 | 341,1 | 542,6 | +0,120 | −0,081 | 0,057 | 0,115 | 2,11 | 0,71 | H | **passe en figé** | capable | 13,87 | 14,0 ± 0,8 |
| UGC12811 | 346 | 9,77 | 11,621 | 330,1 | 593,3 | +0,020 | −0,234 | 0,061 | 0,117 | 0,33 | 2,00 (1,998) | H | **loi** | capable | 13,01 | 12,8 ± 0,2 |

Dans la colonne « Classement », « loi » signifie « décrit par la loi ».

Valeurs de log M200 données par Moster (famille M) : 13,54 pour log M* = 11,2 ; 12,78 pour 10,9 ; 13,79 pour 11,3 ; 14,05 pour 11,4 ; 14,30 pour 11,5 ; 14,56 pour 11,6. Les valeurs objet par objet sont dans la sortie brute.

La famille M surprédit toujours la vitesse : V_F(M) dépasse V_flat de 15 à 70 %, sauf pour NGC5635. Elle n'est pas rejetée à 2σ pour 13 objets sur 15, parce que σ_F ≈ 0,11 dex est large. NGC5440, objet L, n'est pas « décrit par la loi » : la loi y est OK (z_L = 0,81), mais le figé l'est un peu mieux (z_F = 0,62).

### Tests et verdict principal

- **T1** : moyenne pondérée de Δ_L sur les 12 objets L = **−0,0149 ± 0,0147 dex**. On a |m| = 1,01 erreur, et |m| < 0,05 dex. **T1 est satisfait.**
- **T2 = 2/3.** NGC5635 et UGC12591 passent en figé. UGC12811 est décrit par la loi.
- **T3 = 11/12.** Seul NGC5440 fait exception.
- Objets H décrits par la loi : 1. La condition de RÉFUTÉ n'est pas remplie.

**VERDICT PRINCIPAL : SOUTENU.** Il devient **SOUTENU FRAGILE** à cause de la robustesse, voir la section 4.

Fragilités internes à signaler :
- T2 = 2/3 repose uniquement sur les deux objets dont les auteurs jugent les décompositions « extrêmement incertaines ».
- Pour UGC12591, z_L = 2,11 : la loi n'y échoue qu'à peine.
- Pour UGC12811, z_F = 1,998 : le figé y est OK à 0,002σ près. Ce point ne change pas son classement, puisque z_L est très inférieur à z_F.

## 4. Robustesse (un facteur à la fois)

| Variante | T1 (moyenne ± erreur) | T2 | T3 | H décrits par la loi | Verdict |
|---|---|---|---|---|---|
| Principale | −0,0149 ± 0,0147 (ok) | 2/3 | 11/12 | 1 | SOUTENU |
| M2 (Υ = 0,6) | −0,0115 ± 0,0181 (ok) | 2/3 | 11/12 | 1 | SOUTENU |
| **M3 (Υ = 0,9)** | **−0,0615 ± 0,0187 (échec, 3,3 erreurs et > 0,05)** | **1/3** | 11/12 | **2** (UGC12591 et UGC12811) | **RÉFUTÉ** |
| R×1,4 | +0,0005 ± 0,0147 (ok) | 2/3 | 11/12 | 1 | SOUTENU |
| B/T = 0 | −0,0164 ± 0,0147 (ok) | 2/3 | 11/12 | 1 | SOUTENU |
| B/T = 0,4 | −0,0133 ± 0,0147 (ok) | 2/3 | 11/12 | 1 | SOUTENU |
| Fenêtre [3 ; 6] | −0,0293 ± 0,0147 (ok) | 2/3 | 9/12 (à la limite) | 1 | SOUTENU |
| Fenêtre [6 ; 12] | +0,0078 ± 0,0147 (ok) | 2/3 | 10/12 | 1 | SOUTENU |

Le verdict change dans une variante, M3, où il devient RÉFUTÉ. Selon le protocole, le verdict principal est donc un **SOUTENU FRAGILE**. Pour la règle de l'auteur, il compte comme SOUTENU, mais il doit être signalé.

En M3, M* augmente de 0,176 dex. Δ_L(UGC12591) tombe alors à +0,030 (z_L = 0,42) et la loi décrit cet objet. NGC5635 passe toujours en figé. Par ailleurs, T1 échoue en M3, car la loi surprédit les objets L de 0,06 dex.

## 5. Contrôle de chaîne (famille F en M1, comparée à logMh de la table 3 à 2σ)

**14/15, pour un seuil de 12.** La chaîne baryons + fenêtre n'est pas suspecte, et le verdict n'est pas « sous réserve ».

Le seul échec est NGC5440 : log M200 requis = 12,99, contre 12,6 ± 0,1, soit 3,9σ. Les 15 objets sont « capables ». Le log M200 requis par la famille F est en moyenne supérieur d'environ 0,1 à 0,2 dex aux valeurs de la table 3 ; c'est cohérent avec f_c = 0,84 et une définition de halo qui n'est pas nécessairement la même.

## 6. Informations (sans effet sur le verdict)

- **Sans NGC5635 ni UGC12591** : T1 inchangé (−0,0149 ± 0,0147), T3 = 11/12. Le seul objet H restant, UGC12811, est décrit par la loi, donc T2 = 0/1. Résultat : **NON SOUTENU**. RÉFUTÉ est inatteignable avec un seul objet H (interprétation 7).
- **Δ_L en fonction de V_flat (15 objets, M1)** :
  - pente pondérée : **+0,089 ± 0,023 dex par 100 km/s**, avec χ² = 5,1 pour 13 degrés de liberté ; pente non pondérée : +0,083 ;
  - pente sur les seuls objets L : +0,079 ± 0,044.
- **Saut au seuil** :
  - moyennes pondérées : H = +0,096 ± 0,029 et L = −0,015 ± 0,015, d'où **H − L = +0,111 ± 0,032 dex** ;
  - avec un modèle « pente + marche », la marche vaut seulement **+0,039 ± 0,051 dex**, compatible avec zéro, et la pente vaut +0,067 ± 0,037.
  - Lecture : l'écart des objets H s'explique aussi bien par une dérive continue de Δ_L avec V_flat que par une discontinuité au seuil. Les données ne permettent pas de distinguer les deux.

## 7. Résumé

- Verdict principal (M1, R×1, B/T = 0,2, fenêtre [4 ; 8]) : **SOUTENU**, avec T1 = −0,0149 ± 0,0147 dex (satisfait), T2 = 2/3 et T3 = 11/12.
- Robustesse : SOUTENU dans 6 variantes sur 7. **M3 donne RÉFUTÉ** (T1 échoue, T2 = 1/3, 2 objets H décrits par la loi). D'où un **SOUTENU FRAGILE**.
- Contrôle de chaîne : 14/15, donc pas de réserve.
- Le SOUTENU repose entièrement sur NGC5635 et UGC12591, les deux décompositions « extrêmement incertaines ». Sans eux, le verdict est NON SOUTENU.
- La marche au seuil n'est pas significative une fois la pente continue prise en compte : +0,04 ± 0,05 dex.
