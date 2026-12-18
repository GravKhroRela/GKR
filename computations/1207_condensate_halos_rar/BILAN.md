# 1207 — BILAN : un condensat froid dans les galaxies casse la RAR de l'hybride — OUI

18 décembre 2026. E : E/ANALYTIQUE.md, e1207.py. V : V/V_1207.md et cinq scripts (code propre, n'a pas lu E). E et V concordent.

## Résultats
| Question | Retenu | Contenu |
|---|---|---|
| Modèle | **[C] (E = V)** | Fonction des rotors reconstruite par V : a = 1,67146 a0 pour g_N = a0 (valeur de l'auteur). SPARC : 147 galaxies, 2696 points. H1 sans halo : a_rot = 1,064e-10 m/s², σ_int = 0,123 dex (V ; = 1206 E). |
| Q1 | **[D] (E = V)** | Décalage en régime profond ½ log10(1 + f). ≤ 0,03 dex ⇔ **f ≤ 0,15** (V : 0,10 près de a0, 0,07 en champ fort). Un f constant est absorbé par a_rot ; seule sa variation se voit. |
| Q2 | **[N] (E = V)** | Halos NFW (Moster 2013, Dutton & Macciò 2014, paramètres vérifiés par V) : 10 % → +0,05 dex (+0,09 à g_bar < 0,1 a0), dispersion 0,05 ; 30 % → +0,13 (+0,22), 0,10 ; 100 % → +0,32 (+0,44), 0,17 dex. Après réajustement de a_rot (V), σ_int ajoutée 0,02 / 0,05 / 0,11 dex ; à 100 %, a_rot → 0 et le modèle devient un ΛCDM à halos, moins bon que l'hybride sans halo (Δ ln L de −490 à −990). |
| Robustesse | **[N] (V)** | Behroozi 2013 : résultats quasi identiques, un peu pires. Halos à cœur (Burkert, coreNFW) : décalage global plus faible, mais décalage à faible accélération, dispersion et biais selon g_bar au-dessus du seuil. Dispersion de la relation masse stellaire – halo : dispersion ajoutée 0,07 (30 %), 0,14 dex (100 %). |
| Fraction tolérée | **[N] (V)** | ≈ 5 % d'un halo NFW (≈ 20 % d'un halo à cœur). |
| Q3 | **[I] (E = V)** | (a) **issue la plus économe** : le condensat n'est pas la matière froide des galaxies ; 𝒦(𝒬) du khronon en tient lieu en cosmologie (Blanchet–Skordis) ; la RAR reste intacte, la difficulté passe au CMB, au spectre de puissance et aux amas. (b) Exclure le condensat des galaxies demanderait des cœurs ≳ 50–100 kpc, donc une longueur de Jeans difficile à concilier avec la structure à petite échelle (forêt Lyman-α) (V). |

## Critères
- **C1** : f ≤ 0,15 (régime profond), plus strict ailleurs.
- **C2 : OUI, le risque est réel**, dès 30 % d'un halo dans toutes les variantes ; 10 % est au seuil.
- **C3** : issue (a).

## Corrections et réserves de V
- Le décalage médian est absorbé par a_rot si a_rot n'est pas fixé indépendamment (avec 10 % de halo, a_rot réajusté = 0,55 a0, hors de la fenêtre de 1206).
- Si le condensat est toute la matière froide, sa masse est (1 − f_b)M200 ≈ 0,84 M200 (E a pris M200) : effet mineur.
- Relations ΛCDM newtoniennes : ordre de grandeur seulement pour l'hybride.
- 23 galaxies hors du domaine robuste de Moster (M* < 10^8,3 M☉).
- Pour un disque, f se définit comme g_c/g_bar.

## Ce que le dossier ne doit pas affirmer
1. Qu'un halo de condensat de type ΛCDM est compatible avec la RAR de l'hybride.
2. Que l'issue (a) règle le CMB et les amas : elle les reporte sur le khronon.
3. Que les fractions tolérées sont précises : ordre de grandeur (relations ΛCDM newtoniennes).
