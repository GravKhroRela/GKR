# Protocole 807 — Carte (g_b, p_c) : bords des disques SPARC et amas X-COP (κ = 0)

Écrit le 1er décembre 2026, avant tout calcul. Les critères ne seront pas modifiés ensuite ; tout écart sera déclaré « hors protocole ».

## Question

Les galaxies de champ, qui doivent être souples, et les amas, qui doivent être figés, occupent-ils des régions séparables du plan (g_b, p_c) ? Si ce n'est pas le cas, aucun critère de phase local de la forme E(g_b, p_c) ne peut les traiter correctement tous les deux.

## Données et conventions (reprises de 801)

**Galaxies : SPARC, 175 objets.**
- Fichiers : `donnees/sparc/` (rotmod et MRT).
- g_b(r) = V_bar²/r, avec Υ_disque = 0,5, Υ_bulbe = 0,7 et un gaz ×1.

**Halo de condensat au niveau ΛCDM.**
- NFW avec M200 donné par Moster 2013 (M* = 0,5 L[3,6]) et c donné par Dutton–Macciò 2014.
- h = 0,674, f_c = 0,84.

**Amas : X-COP, 12 objets.**
- Fichier : `donnees/donnees_astro/contenu/07_amas_groupes_xcop/xcop_eckert19.csv`.
- Points pris en R500 et en R200.
- M_b = (f_gas + f_*) M_HSE, avec f_* = 0,012 en R500 et 0,010 en R200.
- g_b = G M_b / R².

**Champ du condensat** (convention principale « masse enclose »).
- Galaxies : p_c = f_c G M_NFW(<r) / r².
- Amas : p_c = G (M_HSE − M_b) / R².
- Le fond ρ̄ est négligé et ce choix est déclaré.

**Seuil.** g_c*(g_b) défini par E_eff(1; g_b, g_c*) = 0, à κ = 0 (formule de 801). On note y = p_c / g_c*.

**Points des galaxies.**
- (G1) principal : r = R_last.
- (G2) variante : le point r ≤ R_last où y est maximal (point le plus contraignant du disque).

**Variante de convention** (C2, informative) : pour les galaxies, la convention 801-C « champ local » p_c = (4π/3) G f_c ρ_NFW(r) r.

## Critères

**S1 (séparation monotone).** On considère toute règle de la forme « souple ⇔ p_c < F(g_b) », avec F non décroissante. C'est la forme physique attendue, puisque le gain ΔP_pol croît avec g_b.
- Une galaxie G est **incompatible** s'il existe un point d'amas A (R500 ou R200) tel que g_b(G) ≥ g_b(A) et p_c(G) ≥ p_c(A).
- N_sep est le nombre de galaxies compatibles. Il est calculé en G1 et en G2.

**S2 (séparation sans monotonie, par tranches).** Tranches de 0,2 dex en log g_b. Une galaxie est incompatible si sa tranche contient un point d'amas avec p_c ≤ p_c(G). On note N_sep2.

**S3 (famille naturelle).** On cherche une règle p_c < k · g_c*(g_b), avec un seul facteur k.
- k_min = max sur les galaxies (G1) de y.
- k_max = min sur les 24 points d'amas de y.
- La famille est séparable si k_min < k_max. On indique aussi la fraction de galaxies sauvées pour k = k_max.

## Verdict (sur G1, convention principale)

| Valeur de N_sep (S1) | Verdict |
|---|---|
| ≥ 158 (90 %) | **SÉPARABLES** : chercher le terme d'action qui produit F |
| ≤ 88 (50 %) | **RECOUVREMENT** : impossibilité pour toute règle locale monotone en (g_b, p_c) ; il manque une variable |
| entre les deux | **PARTIEL** |

G2, S2, S3 et C2 servent à vérifier que le verdict est robuste ; ils ne le remplacent pas.

## Information complémentaire (sans critère)

Pour chaque point, on relève la dispersion de vitesses du condensat.
- Galaxies : σ ≈ V_max,NFW / √2.
- Amas : σ = √(G M200 / (2 R200)).

On vérifie si σ sépare là où (g_b, p_c) échoue. C'est la candidate « état cinétique ».

## Organisation

- E et V travaillent chacun dans leur dossier, 807/E et 807/V.
- V dérive de façon indépendante et ne lit pas E.
- Contrôle visuel : figure du plan (log g_b, log p_c).
