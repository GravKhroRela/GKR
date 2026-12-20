# 1275 — PROTOCOLE : effet Volovik — le mouvement par rapport au feuilletage remplit-il la ligne de nœuds ?

Écrit le 20 décembre 2026, avant tout calcul. V lit ce fichier et V/CONTEXTE.md ; jamais E/.

## Question

Dans la phase polaire de l'hélium 3, un écoulement du condensat par rapport au milieu décale l'énergie des quasi-particules (E → E + p·v_s) et remplit la ligne de nœuds : N(0) = N_F v_s/c (Autti et al. 2020). Le dossier 1273 a traduit ce décalage dans la GKR (perturbation P3) : un décalage transverse w de l'énergie des couches donne ε_G ≈ (12/π) w sin β et ne touche la loi que si w dépasse le gap induit y ≈ (1/6)√(g_b/a₀). Toutes les galaxies se déplacent par rapport au fond cosmique (Groupe local : ≈ 600 km/s). Si ce mouvement produit un décalage w ~ v/c, la loi céderait dans les régions de champ le plus faible, dans la gamme de SPARC. Ce dossier dit si un tel décalage existe dans la GKR, avec quelle échelle, par rapport à quel référentiel, et confronte la prédiction aux données.

## Questions

1. **Dictionnaire [D/I]** : à partir de la construction des rotors (S = (d, z), d tangent aux tranches, z selon la normale, norme fournie par l'horloge), dire si un mouvement uniforme de la charge (et des baryons) par rapport au référentiel de l'horloge décale l'énergie des couches, et sous quelle forme. Considérer au moins : (a) aucune vitesse n'entre, l'Étage II ne lisant que des quantités sur la tranche (champ des baryons, densité soutenue au repos) ; (b) un boost de rapidité v/c entre le référentiel de la charge et celui de l'horloge incline la normale dans l'espace interne et donne un décalage δ = w (n·v̂) avec w = f · v/c, f à établir. Dire laquelle découle de l'action de la v28 (CONTEXTE), ou si la question est indécidable en l'état [O].
2. **Référentiel [Ca/I]** : quelle vitesse compte, celle de la galaxie par rapport au fond cosmique ou par rapport à un feuilletage localement entraîné ? Utiliser ce que dit la v28 (horloge à peine déformée par une galaxie, K − 3H/c ~ 10⁻⁶ H/c) et les résultats anciens d'entraînement (dossiers 892, 899, version antérieure de la théorie), en disant ce qui reste valable.
3. **Loi modifiée [D/N]** : pour un décalage transverse w (β = π/2), calculer la loi q(g_b) complète avec le noyau P3 exact (fraction angulaire en forme fermée), le seuil g_b* au-dessous duquel elle s'écarte de 1 % de la loi, et la forme de l'écart (sous-critique : accélération newtonienne renforcée, pente qui monte vers 1).
4. **Confrontation SPARC [N]** : avec les données SPARC du dépôt (fichiers rotmod), sélection de la v28 (Q ≤ 2 si disponible, inclinaison ≥ 30°, erreur relative ≤ 10 %, Υ_d = 0,5, Υ_b = 0,7), calculer les résidus à la loi en fonction de g_b sous 10⁻³ a₀ (moyennes par intervalle de 0,2 dex). Comparer aux prédictions pour w = v/c, v/(3c) (et toute valeur issue de Q1) avec v = 600 km/s (fond cosmique) et v = 50 km/s (feuilletage entraîné). En déduire une borne sur w (au plus) et dire quelles hypothèses de Q1–Q2 sont exclues.
5. **Lecture [I]** : conséquences pour la GKR ; signature distinctive (écart corrélé à la vitesse par rapport au fond cosmique, ou quadrupolaire en direction de cette vitesse) ; tests futurs.

## Critères

- « Exclu » : une hypothèse prédisant un écart moyen de plus de 0,05 dex sous g_b = 10⁻⁴ a₀, là où les données n'en montrent pas (à 2σ des erreurs moyennées).
- « Compatible » : écart prédit sous les incertitudes des données.
- Si Q1 conclut (a), le dossier le dit et Q3–Q4 deviennent des bornes sur un couplage hypothétique.

## Livrables

E : E/. V : V/V_1275.md, scripts V/v1275_*.py, sorties. Statuts [D], [C], [Ca], [N], [P], [I], [O].
