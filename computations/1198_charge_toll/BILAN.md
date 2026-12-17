# 1198 — BILAN : un péage de la charge à la paroi peut-il diluer l'excès ? NON

17 décembre 2026. E : E/ANALYTIQUE.md, e1198.py, e1198_runs.py. V : V/V_1198.md (code indépendant, n'a pas lu E). Idée de l'auteur : « la polarisation touche la charge et pas les baryons ». Avec la chute libre stricte, le seul terme propre à la charge est une constante δμ par unité de masse de charge et par phase (1195) ; question : un δμ > 0 (péage) dilue-t-il l'excès h > p ? Amendement A (avant le calcul de Q2) : Q2bis (charge sans collisions) et Q1bis (moteur fonction du champ total).

## Résultats (E et V concordent sur le verdict ; V corrige E là où indiqué)

| Question | Retenu | Contenu |
|---|---|---|
| Cadre | **correction (V)** | Péage et chaleur latente sont **le même paramètre** δμ, de signe opposé : adopter le péage supprime la chaleur latente de la v26. Les pénalités Π, étalonnées sur σ*, ne sont alors plus fixées par aucune observable. |
| Q1 moteur | **[D]** | À l'équilibre strict, fond fermé et région en excès ouverte exigent (ρ_c − ρ̄_c) δμ < 0, quels que soient ε_v et Π (V ; aucun cas sur 2e6 tirages) : **impossible avec un péage**. Le gain des rotors G_ouv est nul là où h ≥ p (E = V). Avec une hystérésis (seuils de retour et de naissance), le cas le plus favorable donne δμ_max = 18,8 ρ̄_c σ*²/(ρ_c − ρ̄_c) (E = V). |
| Q1bis moteur en g = b + h | **ouvre l'excès, mais réécrit la loi (V corrige E)** | Permis par la chute libre stricte et compatible avec un fond fermé. Mais l'ouverture demande W ≳ ½ f_c ln(h/p) g², soit 0,05–1 g², qui change la loi du même ordre que l'excès ; et g ne distingue pas excès et déficit : la loi serait modifiée de 4 % à plus de 100 % là où elle tient déjà. E avait conclu que le moteur « n'était pas l'obstacle » ; c'en est un. |
| Q2 montant | **[Ca]** | Péage nécessaire 1e3–3e4 (km/s)² (V) ; δμ_max local 12 à 780 fois plus petit ; comme δμ est une seule constante, le point le plus dense le borne à ~4 km/s au carré à 0,1 R500 (E) et ≤ 0,04–21 (km/s)² selon l'objet (V). Dilution d'une charge thermalisée ≥ 0,98 dans les cœurs, contre 0,18–0,96 demandés (E). Aucun objet de 1e10–1e12 ni aucune elliptique de 2–5e12 n'atteint h/p ≤ 1,05. Condensat de contact : rayon ~1 kpc contre un excès sur 10–500 kpc (V), et le contact est exclu par la chute libre stricte. |
| Q2bis sans collisions | **[D + C]** | Une constante ajoutée dans tout le domaine n'exerce aucune force à l'intérieur : seules les orbites qui atteignent la paroi sont touchées. Borne d'Eddington (E : normalisation 0,95 ; V : 0,3 %) : **≤ 1,1–1,2 % de la charge à r < 0,1 R500, même avec un péage infini**, contre 4–33 % à retirer ; ≤ 2 % sous R500 pour une paroi à 2,4 R200. Sous R500, la borne n'est atteinte qu'avec une paroi à R500 ou R200 et δμ ≥ |Φ(R_w)| ≈ 6e3–8e4 (km/s)² (V) ; avec δμ = 20 (km/s)², la fraction libérée est < 1e-8. |
| Q3 entrée et paroi | **[D] (V corrige E sur la paroi)** | La charge entrante monte la marche (v² − 2δμ) et est réfléchie sous √(2δμ) : **refroidissement**, l'inverse de 1071 (E = V). La force −δμ∇λ pousse la charge vers la phase fermée (E = V). Mais la pression de phase gagne +ρ_c δμ, qui **comprime le domaine ouvert** (V) : E avait écrit « ne comprime plus » ; le mécanisme de 1114 disparaît, mais un autre le remplace. |
| Q4 charge chassée | **[Ca]** | Elle va vers les régions fermées : le cœur en excès (h/p central + 0,05 à + 0,8 %, faible, V) et l'extérieur. Surtout, **sans chaleur latente les enveloppes ne s'ouvrent pas** (gain des rotors 1e-6 à 0,35 Π_coex) et tombent sous la loi : 0,45–0,80 fois la loi entre R200 et 3 R200 pour M200 = 1e12 ; avec Π = 0, la paroi recule et une bande fermée apparaît à 0,66–0,92 fois la loi (V). |

## Verdict
- **C1 : NON.** Avec la chute libre stricte, un péage est incompatible à l'équilibre avec un excès ouvert, trop petit avec hystérésis, et sans prise sur une charge sans collisions dont les orbites n'atteignent pas la paroi (≤ 1 % des cœurs). Pas de tests observationnels.
- **C2** : l'entrée refroidit ; le péage n'aide pas la paroi (pression compressive ρ_c δμ).
- **C3 : OUI, faiblement** sur le cœur ; l'effet principal est la perte des enveloppes ouvertes, sous la loi.
- **Leçon** : sans collisions, aucun terme constant par phase ne peut vider les cœurs. Diluer l'excès demande soit un mécanisme qui agit à l'intérieur du domaine (ce que la chute libre stricte interdit pour un terme propre à la charge), soit un inventaire plus faible dès la formation.

## Points ouverts (V)
Plusieurs espèces de charge avec des δμ_k de signes différents ; place du contact g dans la chute libre stricte ; ouverture héritée de la formation.

## Ce que le dossier ne doit pas affirmer (fusion E et V)
1. Qu'un péage δμ > 0 dilue la charge en excès des galaxies ou des elliptiques.
2. Que le péage peut coexister avec la chaleur latente de la v26 (même paramètre, signe opposé).
3. Que les enveloppes restent ouvertes sans chaleur latente.
4. Que le facteur exp(−δμ/σ²) décrit une charge en chute libre stricte (sans collisions).
5. Que la formule du condensat s'applique à l'excès (rayon ~1 kpc, contact exclu par la chute libre stricte).
6. Qu'un moteur fonction de g = b + h dilue sans changer la loi.
7. Que le péage aide la paroi à tenir.
8. Que la charge chassée quitte la galaxie.
9. Que δμ_max(ρ_c) est une propriété d'équilibre (seulement avec hystérésis).
10. Que la borne d'Eddington est exacte (elle ignore le moment cinétique : borne haute ; isotropie supposée).
11. Que des tests SPARC, groupes ou X-COP ont été faits.
