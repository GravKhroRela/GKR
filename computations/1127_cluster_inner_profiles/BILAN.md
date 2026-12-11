# BILAN 1127 — Profils de masse au cœur des amas (v26)

11 déc. 2026. Le protocole a été écrit avant calcul. E (E/e1127.py) et V (V/RAPPORT_V.md) ont travaillé indépendamment.

**Verdict : NON (E = V)**, sur C1 et sur C2, dans les trois variantes de contraction.

## Prémisse (V, confirmée)
- Le cœur ne peut pas se polariser : le champ de la charge y dépasse a0 partout sous 100 kpc (minimum 1,6–2,7 a0). Le contact est nul à λ = 0.
- La longueur de Jeans quantique est d'environ 1e-10 kpc (m = 6e-3 eV).
- Conséquence : dans la v26 telle qu'écrite, la masse au cœur d'un amas est celle d'une matière froide sans collisions, plus la galaxie centrale.

## Résultats (grille M200 = 0,4/1/2e15 ; M_* = 0,7/1,5/3e12 ; R_e = 20/40 kpc)
| Variante | ⟨γ_tot⟩ E | ⟨γ_tot⟩ V | ⟨β_charge⟩ E | ⟨β_charge⟩ V |
|---|---|---|---|---|
| (i) sans contraction | 1,42 (1,17–1,88) | 1,42 | 1,05 | 1,05 |
| (ii) Gnedin | 1,58 (1,26–2,01) | 1,50 (1,21–1,94) | 1,36 | 1,29 |
| (iii) Blumenthal | 1,65 | 1,56 | 1,44 | 1,38 |
| **Observé** (Newman+13a,b) | **1,16 ± 0,05 +0,05/−0,07** | | **0,50 ± 0,10 +0,14/−0,13** | |

- **C1 :** NON (écart 0,34–0,42 en (ii)). Seuls quelques points de la grille passent, ceux où la BCG est légère et étendue.
- **C2 :** NON partout. La charge garde une cuspide de pente ≥ 1,03 à 5–20 kpc, contre 0,5 observé, même avec un ajustement gNFW de type Newman (V : 1,06–1,40).
- Le gaz intra-amas ne change aucun verdict (V).

## Lecture
- Le cœur des amas est un échec de la v26 face aux observations : la charge figée, froide et sans collisions garde une cuspide, alors que la composante sombre mesurée a un cœur plat (pente ~0,5, ou cœur de ~14 kpc) lié à la galaxie centrale.
- Selon la remarque de V (non utilisée comme critère), la v26 est ici exactement une matière froide sans collisions, contractée et sans rétroaction : elle n'a pas de mécanisme propre pour aplatir le cœur.

## Pistes internes à la théorie (signalées, non calculées)
1. **Le domaine de la galaxie centrale** (étiquetage, ouvert depuis 1124). S'il était polarisé, sa charge serait tenue au repos par la loi (loi d'aire, q ≤ a0) et l'excès serait repoussé au bord. Cela donnerait un cœur précisément sur 5–20 kpc, dans le sens des données (V). C'est la piste à examiner en premier.
2. Charge accrétée déjà façonnée par la loi (sous-structures), chauffage par frottement dynamique.
3. Effondrement d'une charge privée de soutien (ouvert depuis 1107).

## Réserves
- Grille de BCG générique, non ajustée aux sept BCG de Newman (γ_tot est piloté par M_*/R_e).
- β de Newman est un paramètre ajusté (dégénéré avec r_s et M/L). Un biais de 0,1–0,2 est possible, sans effet sur le verdict.
