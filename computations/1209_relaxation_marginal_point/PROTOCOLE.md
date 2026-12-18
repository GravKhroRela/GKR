# 1209 — PROTOCOLE : relaxation vers le point marginal (pourquoi U''_pol(0) = 4πG ?)

Écrit le 18 décembre 2026, avant tout calcul. Demande de l'auteur : « Lance la relaxation ». Cadre : v26, charge soutenue (décision de l'auteur, définitive) ; postulat U''_pol(0) = 4πG. Idée : 4πG est la valeur critique entre un vide polarisé spontanément (soutien trop faible) et la perte de la loi de Milgrom (soutien trop fort) ; un milieu qui se relaxe vers son seuil d'instabilité s'y placerait sans « connaître » G, parce que le seuil est fixé par l'autogravité elle-même.

## Cadre
ζ ≡ U''_pol(0)/(4πG) ; ε = ζ − 1. Loi en phase active (forme de 1205) : g_N = ε a + 12 a0 W_t'(a/(6 a0)), W_t = min_y[F(y) + (z − y)²/2], F(y) = ½y² + G(y), G(y) = 3∫_0^{1/3}Δ(Δ − √(Δ² + y²))dΔ.

## Questions
- **Q1 (D, N)** : stabilité en fonction de ζ. ζ < 1 : champ spontané a_sp et énergie du vide ; ζ > 1 : accélération au-dessous de laquelle la loi de Milgrom disparaît. Montrer que ζ = 1 est le seuil, et que ce seuil est fixé par l'autogravité (G) et non par une propriété des rotors.
- **Q2 (D, N)** : relaxation thermique (« thermostat ») : avec un déficit nu d (ζ_nu = 1 − d) et une température des rotors T, la contribution thermique (dossier 1205 : F''(0;T) ≈ 3 ln2 T) peut ramener la courbure totale à zéro en T* = d/(3 ln2). Le point T* est-il un attracteur (refroidissement cosmique contre chaleur libérée par la polarisation spontanée) ? À T*, la loi reste-t-elle celle de Milgrom (a ∝ √g_N) aux faibles accélérations, ou change-t-elle de pente pour z ≲ T* ? Quelle plage de d est admissible ?
- **Q3 (D, N)** : relaxation générique (criticalité auto-organisée) : la raideur est une variable lente, qui décroît vers une valeur nue ζ_∞ en l'absence de polarisation et croît quand le milieu est polarisé : dζ/dt = −γ(ζ − ζ_∞) + κ a_sp(ζ)², avec a_sp = (1 − ζ)a0 pour ζ < 1 (relaxation rapide de la polarisation). Point fixe, stabilité, écart résiduel ε* en fonction de γ/κ et ζ_∞ ; robustesse pour ζ_∞ dans [0 ; 0,99] et diverses conditions initiales.
- **Q4 (Ca, I)** : signature observable de l'écart résiduel : un champ spontané universel a_sp = |ε*|a0 agit comme un champ extérieur partout. Borne observationnelle (lentilles faibles : la RAR reste en √ jusqu'aux plus faibles accélérations mesurées) et exigence sur κ/γ.
- **Q5 (I)** : quel ingrédient microscopique fournirait κ (raidissement par la polarisation) dans les rotors (doublet J_c/15, alignement, peuplement) ? Le modèle actuel le contient-il ?

## Critères (fixés maintenant)
- **C1** : ζ = 1 est le seuil de stabilité fixé par G (OUI/NON).
- **C2** : le thermostat fonctionne-t-il pour un déficit d d'ordre un sans détruire la loi (OUI/NON, plage de d) ?
- **C3** : la relaxation générique amène-t-elle ζ à 1 pour tout ζ_∞ d'ordre un (OUI/NON), avec quel résidu ?
- **C4** : la signature observable et la condition sur κ/γ.
- **Verdict** : la relaxation peut-elle expliquer l'égalité U''_pol(0) = 4πG (OUI / CONDITIONNEL / NON), et à quelle condition microscopique.

## V
Agent indépendant, code propre, ne lit jamais E/.
