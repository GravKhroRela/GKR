# Bilan 1137 — Chauffage de la charge figée des cœurs d'amas par le frottement dynamique

11 déc. 2026. Le protocole a été écrit avant tout calcul (formule de la charge des satellites corrigée avant tout résultat : M_ch = r² q/G). Pièces : E (E/RESULTATS_E.md, run1137.c, ic1137.py, ana1137.py, centre1137.py) et V (V/RAPPORT_V.md, avec le code d'un premier vérificateur arrêté en cours de route, repris et contrôlé par un second). V n'a pas lu E.

## Verdict : NON pour la pente de la charge (C1) ; le mécanisme existe mais ne suffit pas
| Cas de référence (M200 = 1e15, BCG 1,5e12, f_ex = 0,7, charge des satellites selon la loi) | E | V | Observé |
|---|---|---|---|
| β (gNFW 3–100 kpc) | 0,73 ± 0,03 (couche extérieure), 1,34 (dépôt central) | **0,865 ± 0,020** | 0,50 ± 0,10 |
| γ_tot (BCG observée) | 1,15 / 1,54 | **1,22 ± 0,02** | 1,16 ± 0,05 |
| Contrôle sans satellite | 0,98 | 0,97 | |

- **E = V sur le sens** : le frottement dynamique aplatit réellement la charge figée. Contrôle stable ; pas d'artefact de centrage (décalage ≤ 3 kpc).
- **E ≠ V sur l'ampleur.** Le calcul de E dépose la matière arrachée en couches statiques, et son résultat dépend entièrement de cette prescription (β de 0,73 à 1,34). Le calcul de V réémet cette matière en particules qui suivent leurs orbites, ce qui est la seule traitement physique. On retient V.
- **C1 NON** : β ≈ 0,85–0,89 pour toutes les réalisations, la résolution ×10, f_ex = 0,9 et M200 = 0,4e15.
- **C2 OUI de justesse** pour la BCG de référence (1,19–1,24). L'accord vient surtout des étoiles de la BCG : avec une BCG de 3e12, NON (1,40–1,44).
- **C3 OUI avec réserve** : seulement 15–30 % de f_ex M* se dépose sous 20 kpc. Chez V, ~20 % des étoiles hors de r_J à l'entrée sont jetées, sans effet sur β (le chauffage sature).
- **C4.** La charge des satellites selon la loi fait mieux qu'une charge en pointe (Δβ = −0,11 à −0,20), mais pas mieux que des satellites sans charge (Δβ ≈ −0,02, sous la dispersion des tirages).

## Analytique (E)
- L'énergie suffit : un noyau de 1e11 M☉ qui descend de 100 à 5 kpc libère ~1e17 M☉ (km/s)², autant que la liaison de la charge sous 15 kpc.
- L'arrêt automatique du frottement donnerait r_core ≈ 10–15 kpc si 2–5e11 M☉ arrivaient au centre.
- Il n'en arrive que 15–30 % de f_ex M*, d'où un effet limité. Limite connue de la méthode : sans gravité propre du sillage, le frottement est peut-être sous-estimé (facteur ≲ 2).

## Lecture
- Le cœur des amas reste un échec de la construction, réduit : le chauffage gravitationnel de la galaxie centrale fait passer la pente de la charge de ~1,0 à ~0,87, contre 0,5 observé.
- Pistes restantes : un frottement plus fort (sillage auto-gravitant, à vérifier) ; un cœur polarisé, qui demande un rotor sans plafond pour la charge (dossier théorique 1138 : action réciproque à couplage partiel, image de l'inductance mutuelle, piste de l'auteur).

## Correction connexe (note de l'auteur « Orbites de la charge et excitation des rotors », 11 déc.)
- Une charge tiède en orbites ne chauffe pas les rotors (bruit ≤ 1e-31 pour des quanta indépendants).
- Le 1135 ferme donc les rotors tièdes, pas la charge tiède. Ce qui manque à une charge tiède est une action réciproque à soutien partiel et un mécanisme qui fixe σ(r).
- Dans la v26, l'équilibre de Jeans sur la loi donne P = −2πGκρ² < 0 : la charge doit y être froide.
- Le BILAN 1136 est corrigé en ce sens.
