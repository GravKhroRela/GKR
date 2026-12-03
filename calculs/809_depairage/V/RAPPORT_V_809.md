# Rapport V — dossier 809, étape 1 (critère E1)

Vérificateur indépendant V, 1er décembre 2026. Seule l'étape 1 du protocole 809 est appliquée. Les étapes 2 et 3 ne sont pas lancées.

Je n'ai lu ni `809_depairage/E/` ni `807_carte_separation/E/`. J'ai relu mes propres conventions 807 (`807_carte_separation/V/carte807.py`) et `PROTOCOLE_807.md`, puis j'ai réécrit le calcul dans un script autonome.

## Fichiers

Tous les fichiers sont dans `calculs/809_depairage/V/`.

| Fichier | Contenu |
|---|---|
| `e1_809.py` | Script complet (`python3 -I -B e1_809.py`, numpy et scipy, matplotlib pour la figure seulement) |
| `resultats_V_809.txt` | Sortie brute : tableaux, E1 et variantes |
| `valeurs_V_809.npz` | σ, Q et ν de tous les objets |
| `E1_sigma_Q_809V.png` | Figure : log σ et log Q par population, avec le meilleur seuil |

## 1. Conventions appliquées

Constantes : G = 6,67430·10⁻¹¹ SI ; h = 0,674 ; f_c = 0,84 ; ρ_crit = 3H₀²/8πG.

Unités :
- Q est donné en M☉ kpc⁻³ (km/s)⁻³ ;
- ρ̄_c(<R) = M_c(<R) / (4π R³/3).

### (S) SPARC, 175 galaxies, au point R_last

Ce sont les conventions 807-V, inchangées.
- M* = 0,5 L[3,6] (fichier MRT).
- M200 par inversion de Moster 2013.
- c par Dutton–Macciò 2014 : log c = 0,905 − 0,101 log(M200 h/10¹² M☉).
- **σ** = V_max,NFW/√2. V_max est pris en x_m = r/r_s = 2,16258, sur le halo NFW de masse totale M200, comme en 807-V.
- **ρ̄_c** = f_c M_NFW(<R_last) / (4π R_last³/3).
- **g_N** = V_bar²/R_last, avec Υ_d = 0,5, Υ_b = 0,7 et le gaz ×1, termes signés comme en 807. Donc **ν** = σ²/V_bar²(R_last).
- g_N > 0 à R_last pour les 175 galaxies, donc aucun ν indéfini.

### (F1) X-COP, 12 amas × (R500, R200) = 24 points

- **σ** = √(G M200,HSE / 2R200). C'est la même valeur pour les deux points d'un amas.
- M_b = (f_gas + f_*) M_HSE, avec f_* = 0,012 en R500 et 0,010 en R200. C'est la convention 807.
- **ρ̄_c** = (M_HSE − M_b) / (4π R³/3).
- **ν** = σ² R / (G M_b).

### (F2) 10 groupes du fichier `auteur_milgrom10_groups.csv`, au rayon R_proj

Les champs sont pris tels quels. R_proj est utilisé directement comme rayon de la sphère : aucune déprojection.
- **σ** = sigma_obs_kms.
- **Lecture de f_gas retenue (A)** : c'est celle que donne la formule du protocole. f_gas est la fraction de gaz de la masse baryonique, donc M_b = M*(1 + f_gas/(1 − f_gas)) = M*/(1 − f_gas).
- M* = 10^log10_Mstar et M_dyn = 10^log10_Mdyn.
- f_b,tot = M_b/M_dyn, donc **ρ̄_c** = (1 − f_b,tot) M_dyn / (4π R_proj³/3) = (M_dyn − M_b) / (4π R_proj³/3).
- **ν** = σ² R_proj / (G M_b).
- **Variante B (information)** : f_gas = M_gas/M_dyn, donc M_b = M* + f_gas M_dyn.

## 2. Contrôle σ_MOND < σ_obs pour les groupes (champs du fichier)

| Groupe | Alias | R_proj (kpc) | σ_obs | σ_MOND (fichier) | Exige le figé ? | M_b (A, M☉) | Q (A) | ν (A) |
|---|---|---|---|---|---|---|---|---|
| NGC 4472 | Virgo B/M49 | 696 | 291 | 216 | oui | 3,01e12 | 3,88e-3 | 4,55 |
| NGC 3311 | Hydra I | 520 | 426 | 225 | oui | 3,62e12 | 4,20e-3 | 6,07 |
| NGC 4696 | Centaurus | 690 | 303 | 224 | oui | 3,48e12 | 3,43e-3 | 4,24 |
| NGC 1316 | Fornax | 454 | 244 | 200 | oui | 2,13e12 | 1,49e-2 | 2,94 |
| NGC 4261 | — | 358 | 276 | 168 | oui | 1,04e12 | 1,22e-2 | 6,10 |
| NGC 5846 | — | 395 | 228 | 150 | oui | 6,75e11 | 1,41e-2 | 7,07 |
| **NGC 3992** | Ursa Major | 452 | **120** | **140** | **non : exclu** | 4,83e11 | 3,13e-2 | 3,13 |
| NGC 5371 | — | 455 | 195 | 175 | oui | 1,21e12 | 1,63e-2 | 3,32 |
| NGC 3223 | Antlia | 368 | 404 | 181 | oui | 1,50e12 | 1,47e-2 | 9,31 |
| NGC 5044 | — | 480 | 245 | 164 | oui | 9,86e11 | 7,56e-3 | 6,79 |

σ est en km/s et Q en M☉ kpc⁻³ (km/s)⁻³.

**Résultat.** 9 groupes sur 10 exigent une phase figée. **Le groupe Ursa Major (NGC 3992) est déclaré et exclu**, comme le prévoit le protocole : σ_MOND = 140 km/s ≥ σ_obs = 120 km/s. F2 compte donc 9 groupes.

## 3. Valeurs par population

| Population | σ min (km/s) | σ max (km/s) | Q min | Q max | ν |
|---|---|---|---|---|---|
| S (175) | 29,0 (médiane 62,6) | 508 (UGC02487) | 1,72e-2 (UGC02487) | 1,26e3 (médiane 10,4) | 0,63–15,5 (médiane 2,44) |
| F1 R500 (12) | 877 | 1183 | 3,72e-5 | 9,14e-5 | 2,29–4,45 |
| F1 R200 (12) | 877 | 1183 | 1,53e-5 | 3,58e-5 | 2,02–4,90 |
| F2 (9, lecture A) | 195 (NGC 5371) | 426 (Hydra I) | 3,43e-3 | 1,63e-2 (NGC 5371) | 2,94–9,31 |

Les galaxies de plus bas Q sont :

| Galaxie | Q | σ (km/s) |
|---|---|---|
| UGC02487 | 1,72e-2 | 508 |
| UGC09133 | 2,21e-2 | 326 |
| UGC02885 | 2,56e-2 | 434 |
| NGC0801 | 5,0e-2 | 353 |

22 galaxies ont σ ≥ 195 km/s, c'est-à-dire au-dessus du groupe figé le plus froid. Les plus chaudes sont UGC02487 (508), UGC02885 (434), NGC6195 (423), UGC11455 (408) et NGC5371 (378).

ν ne sépare pas les populations (information seulement, pas de critère) : les intervalles de S, F1 et F2 se recouvrent largement.

## 4. Critère E1 (F = F1 en R500 et R200, soit 24 points, ∪ F2, soit 9 groupes, lecture A)

| Variable | Sens figé | Intervalle S | Intervalle F | Écart (dex) | Disjoints avec marge ≥ 0,05 dex ? | N_S,ok | N_S,ok avec seuil reculé de 0,05 dex |
|---|---|---|---|---|---|---|---|
| σ | σ grand | [29,0 ; 508] | [195 ; 1183] | **−0,416** (recouvrement) | **non** | **153/175** | 150 |
| Q | Q petit | [1,72e-2 ; 1,26e3] | [1,53e-5 ; 1,63e-2] | **+0,022** | **non** (0,022 < 0,05) | **175/175** | 174 |

Les seuils optimaux sont les suivants :
- pour σ, σ* = 195 km/s (le groupe NGC 5371) ;
- pour Q, Q* = 1,63·10⁻² (le même groupe NGC 5371).

La paire la plus proche pour Q oppose la galaxie UGC02487 (Q = 1,72·10⁻²) au groupe NGC 5371 (Q = 1,63·10⁻²).

### Variantes de robustesse (information, elles ne remplacent pas le résultat principal)

| Variante | σ : écart, N_S,ok | Q : écart, N_S,ok |
|---|---|---|
| Lecture B de f_gas | −0,416 ; 153 | +0,036 ; 175 |
| F1 en R500 seul ou en R200 seul | identique | identique (le maximum de F est un groupe) |
| Sans exclure Ursa Major (lecture A) | −0,627 ; 133 | −0,260 ; 172 |
| S contre F1 seul | +0,237 ; 175 | +2,27 ; 175 |
| S contre F2 seul | −0,416 ; 153 | +0,022 ; 175 |

Ce sont les groupes qui font échouer σ.

## 5. Verdict E1

**E1 PASSE, par la variable Q, selon la table de verdict du protocole** : N_S,ok = 175/175 ≥ 158. σ échoue avec N_S,ok = 153/175 < 158.

**Réserve, à lire avec le verdict.** Le texte du protocole définit « X sépare » par des intervalles disjoints avec une marge ≥ 0,05 dex. Pour Q, les intervalles sont disjoints, mais avec 0,022 dex seulement. **Q ne sépare donc pas au sens strict de la définition.**

La table de verdict ne porte que sur N_S,ok, et j'applique cette table. Même avec la marge imposée au seuil, N_S,ok = 174 ≥ 158. La divergence entre les deux clauses est une ambiguïté du protocole, que je déclare sans la trancher davantage. La décision revient à l'auteur.

## 6. Choix, ambiguïtés et points à signaler

1. **Lecture de f_gas (déclarée).** J'ai retenu la lecture A, f_gas = M_gas/M_b, qui est celle de la formule du protocole.
   - Hors protocole, pour information : en recalculant σ_MOND = (4 G M_b a₀/81)^{1/4} avec M_b de la lecture A, on retrouve les σ_MOND du fichier à 1–2 km/s près (a₀ = 1,132·10⁻¹⁰). Le fichier est donc cohérent en interne avec la lecture A.
   - Avec la lecture B, ce même recalcul donne σ_MOND ≥ σ_obs pour 6 groupes sur 10 : NGC 4472, NGC 4696, NGC 1316, NGC 3992, NGC 5371 et NGC 5044.
   - Le contrôle « ces groupes exigent le figé » dépend donc fortement de la lecture de f_gas. Or la lecture A implique un gaz qui ne fait que 1 à 10 % des baryons, ce qui est inhabituellement bas pour des groupes. Le protocole demande de prendre les champs tels quels, ce qui a été fait. Ce point est signalé à l'auteur.
2. **M_dyn du fichier.** Le rapport G M_dyn / (σ² R_proj) vaut entre 7,8 et 14,6. C'est élevé pour un estimateur du viriel. Les valeurs ont été prises telles quelles, et Q en dépend linéairement.
3. **R_proj utilisé comme rayon 3D**, sans déprojection. Une déprojection (R plus grand) abaisserait Q pour les groupes et élargirait l'écart. Ce n'est pas fait, car ce serait hors protocole.
4. **Marge de Q très faible.** Le verdict repose sur un seul couple, UGC02487 contre NGC 5371, à 0,022 dex. Il repose aussi sur l'exclusion d'Ursa Major : sans elle, l'écart tombe à −0,26 dex, mais N_S,ok reste à 172.
5. **Nature de Q.** Q est évalué à R_last pour les galaxies (de quelques kpc à quelques dizaines de kpc) et à 360–700 kpc pour les groupes. La séparation en Q reflète donc pour une large part l'échelle du rayon d'évaluation, ρ̄ ∝ M/R³. C'est une remarque d'interprétation, sans incidence sur le verdict.
6. **σ des galaxies.** σ est calculé sur le NFW de masse totale M200, sans le facteur f_c, comme en 807-V. Le protocole cite seulement « V_max,NFW/√2 », ce qui reste ambigu. Avec f_c, tous les σ des galaxies baissent de 0,038 dex. Q monterait alors de 0,11 dex et σ resterait en échec ; je n'ai pas fait ce calcul, car ce serait hors protocole.
7. **NGC 3992 et NGC 5371** sont à la fois des galaxies SPARC, de la population S, avec σ = 273 et 378 km/s, et des galaxies centrales de groupes F2. Les deux rôles ont été traités indépendamment, comme le veut le protocole.
8. **Aucun écart au protocole dans le calcul principal.** Tout ce qui est marqué « variante » ou « hors protocole » est informatif.

## Résumé court

- Avec les conventions 807, σ sépare SPARC et X-COP, mais pas SPARC et les groupes. Le recouvrement est de −0,42 dex et N_S,ok = 153/175 : σ échoue.
- Q = ρ̄_c/σ³ laisse les 175 galaxies au-dessus de tous les figés, soit 24 points X-COP et 9 groupes (Ursa Major est exclu par le contrôle σ_MOND ≥ σ_obs). N_S,ok = 175/175, donc **E1 PASSE** selon la table.
- La marge n'est que de 0,022 dex, sous les 0,05 dex de la définition de « sépare » : la séparation stricte avec marge n'est pas atteinte, et cette ambiguïté est déclarée.
- Le résultat est fragile : il tient à un seul couple (UGC02487 contre NGC 5371), à l'exclusion d'Ursa Major et à la lecture A de f_gas. Avec la lecture B, la plupart des groupes n'exigeraient plus le figé.
