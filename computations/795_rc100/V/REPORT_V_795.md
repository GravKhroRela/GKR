# Rapport du vérificateur indépendant V — dossier 795 (RC100)

Code : `V/v_rc100.py` (module csv, bissection à la main sur y, forme stable D(y) = y/(√(1+9y²)+3y), 200 itérations, contrôle |g(y)−g_obs|/g_obs < 1e-12). Sortie : `V/v_output.txt`. Lancement : `python3 -I -B v_rc100.py <csv>`. Rien n'a été lu dans E/.

## Contrôle 0
- 100 lignes lues.
- Aucune anomalie : toutes les lignes ont 0 < fDM < 1, Re > 0, Vc > 0, efDM > 0. Aucune ligne retirée.
- Hors protocole : g(y) est bien croissante (vérifié sur une grille y de 1e-6 à 1e6).

## Grandeurs
1. Médiane de f_S = **0,3234**
2. Médiane de fDM = **0,2900**
3. Médiane de r = **−0,0549**
4. χ²_ν = **5,0069**
5. r > 2 : **13** ; r < −2 : **16**

## Verdicts (critères du protocole, inchangés)
- **R1 : satisfait.** Médiane f_S = 0,3234 ∈ [0,31 ; 0,33] ; médiane fDM = 0,2900 ∈ [0,28 ; 0,30].
- **R2 : échoue.** Médiane r = −0,0549 ∈ [−0,08 ; −0,02] (OK) ; 13 / 16 (OK) ; mais χ²_ν = 5,0069 hors de 2,37 ± 0,05 (écart déclaré).
- R3 : à établir par comparaison avec E (non fait par V).

## Hors protocole (déclaré)
Le χ²_ν est dominé par une seule galaxie : id 24 (U4 22199), f_S = 0,580, fDM = 0,02 ± 0,04, r = −14,00, r² = 196,0 (soit 1,96 sur χ²_ν). Sans elle : Σr²/100 = 3,0472 ; sans les 3 plus fortes contributions (id 24, 5, 67) : 2,7154. Aucune de ces valeurs n'atteint 2,37 : la cause de l'écart à R2 (autre transcription de la ligne 24, autre définition de χ²_ν, autre traitement d'erreur dans le dossier 763) reste à identifier ; à vérifier contre la table publiée.
