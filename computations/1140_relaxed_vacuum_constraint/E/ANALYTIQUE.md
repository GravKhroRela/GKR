# 1140 — E : analyse

Notations : X = P_vac + P_c (λ = 1), U = 𝒰1, U'' = 𝒰1''(|X|) ≥ 1. Pour la charge, la gravité vaut −g et le soutien U'(X).

## Q1 — Statique : inchangée (D)
- **Charge** (équilibre au repos) : U'(X) = g.
- **Vide**, avec le coût K_v : U'(X) − g = (terme du coût, linéaire en P_vac).
  - forme gradient, K_v n_vac² : −K_v ∇n_vac ;
  - forme « masse », K_m |P_vac|² : −K_m P_vac.
- **Charge froide** (équilibre de la loi) : U'(X) = g, d'où :
  - forme gradient : ∇n_vac = 0, soit n_vac = cste = 0 dans un domaine borné ;
  - forme masse : P_vac = 0.

  Le vide reste vide, sans contrainte de signe. La loi, la loi d'aire et la masse M_b + M_c vue de l'extérieur sont inchangées. **Pas de coquille à la paroi, pas d'effet sur les lentilles.**
- **Charge tiède** : U'(X) − g = (1/ρ)∇P pour la charge, et le même terme vaut le coût du vide pour le vide. La relation entre X et g est décalée par la pression, exactement comme dans la v26 (τ < 0,03 par la RAR). Le vide change seulement la répartition entre P_vac et P_c. **Aucun gain pour une charge tiède** (cohérent avec 1138).

## Q2 — Dynamique linéaire : le vide absorbe une partie des perturbations (D)
- Perturbation extérieure δg (barre, satellite), réponse de la charge δP_c. Le vide s'ajuste instantanément (Étage II).
  - forme gradient : U''(δP_vac + δP_c) − δg + K_v k² δP_vac = 0 ;
  - forme masse : on remplace K_v k² par K_m.
- Force nette sur la charge : f = S · (−δg + U'' δP_c), avec
  - S(k) = K_v k² / (U'' + K_v k²) = (k ℓ_v)² / (1 + (k ℓ_v)²), où ℓ_v² = K_v / U'' (forme gradient) ;
  - S = K_m / (U'' + K_m), constant (forme masse).
- La force motrice et la raideur sont toutes deux multipliées par S. La réponse statique est inchangée, mais les fréquences propres de la charge sont multipliées par √S, et la réponse aux fréquences élevées (ω ≫ √S ω0) est réduite d'un facteur S.
- Le vide fournit, dans les perturbations seulement, un fantôme sans inertie : c'est exactement l'issue que le théorème de 1109 désignait, mais portée par le vide et non par la charge. Le principe d'équivalence de la charge reste intact.

## Q3 — Barres (ordres de grandeur ; modèle : couple ∝ S ou ∝ S²)
- Réduction voulue par rapport à la v26 :
  - Voie lactée : Chiba −4,5 ± 1,4 contre −15 à −22 prédit, soit un facteur 0,20–0,30 (0,08–0,49 à 2σ) ;
  - barres rapides : ℛ ≲ 1,4 contre 2,3–4,9, en supposant ℛ − 1 ∝ freinage, soit 0,10–0,31.
- **Recouvrement : un facteur de réduction ≈ 0,10–0,30.**
- Forme masse : S ≈ 0,1–0,3 (couple ∝ S) ou 0,32–0,55 (couple ∝ S²).
- Forme gradient, avec k ≈ m/R_CR ≈ 0,3 kpc⁻¹ : ℓ_v ≈ 1,1–2,2 kpc (∝ S) ou 2,3–3,8 kpc (∝ S²).
- **Une fenêtre existe à cet ordre de grandeur, mais elle dépend du modèle de couple résonant** : avec la réponse réduite et les fréquences abaissées, les résonances se déplacent. Il faut un calcul de résonances pour conclure.

## Q4 — Effets secondaires
- **Forme gradient : rédhibitoire.** S chute aux grandes échelles. Pour un satellite à 50 kpc (sillage de k ~ 1/50 kpc⁻¹, ℓ_v ~ 2 kpc), S ~ 2×10⁻³ : la charge de l'hôte ne freine plus aucun satellite. Les fusions dans les hôtes polarisés s'arrêtent, alors que la Voie lactée a fusionné avec Gaia–Enceladus et que l'orbite de Sagittaire a décru.
- **Forme masse (S constant) :** tous les freinages par la charge sont réduits du même facteur S ≈ 0,1–0,3.
  - Satellites : le facteur 2,1 de 1108 (par rapport à un halo de même densité sans soutien) devient environ 0,2–0,6. Le seuil de fusion en un temps de Hubble passe d'environ 1/30 à 1/10–1/5 de l'hôte, à tester sur les fusions connues.
  - Moment angulaire des disques (1112) : la perte de moment angulaire diminue, ce qui est plutôt favorable.
  - Force verticale : statique, donc inchangée (82–100 contre 68 ± 4).
  - Cœurs d'amas : phase non polarisable, inchangés.
  - Convexité : U convexe plus un terme quadratique positif, donc unicité et énergie bornée.
  - Cosmologie : le vide reste vide en équilibre, donc rien ne change à l'ordre linéaire. Les rotors en dehors des domaines sont bloqués, où la contrainte n'agit pas.
- **Règles :**
  - un coût quadratique du vide, uniforme ;
  - aucune règle par phase ;
  - le principe d'équivalence de la charge respecté.
- **Constante nouvelle** : K_m, ou S, fixée par les barres.

## Verdicts E
- **C1 OUI** : la statique est inchangée, sans coquille ni effet sur les lentilles.
- **C2 PARTIEL** : une fenêtre de réduction 0,1–0,3 satisfait à la fois Chiba et Roshan à cet ordre de grandeur. Il faut un calcul de couple résonant.
- **C3 OUI** (forme masse).
- **C4** : NON pour la forme gradient (les satellites ne sont plus freinés). Pour la forme masse, c'est à tester : fusions ralenties d'un facteur 3 à 10 dans les hôtes polarisés (Gaia–Enceladus, Sagittaire, Grand Nuage, seuil de fusion).

**Lecture.** Relâcher n_vac ≥ 0 en un coût de « masse » du vide ne touche à aucun succès statique. Cela donne une seule constante S qui affaiblit tous les freinages par la charge. C'est la première piste qui rende les barres rapides compatibles sans toucher à la loi. Le prix à vérifier est le ralentissement des fusions.

## Correction après le rapport de V (le point décisif m'avait échappé)
- **Champ extérieur uniforme** : sans la contrainte dure, le vide peut se polariser uniformément dans tout le domaine pour suivre un champ extérieur.
  - Forme gradient : cela ne coûte qu'une double couche à la paroi.
  - Forme masse : le vide suit le champ extérieur dans la proportion (1 − S).
- L'effet de champ extérieur revient donc, et la charge ne suit plus ses étoiles :
  - forme gradient, dès que ℓ_v ≪ R ;
  - forme masse, avec une amplitude ~ 1 − S ≈ 0,7–0,9 pour la fenêtre des barres.
- **C'est contraire aux UDG de Coma** (avec effet de champ extérieur, χ² = 137–158). C'est précisément la contrainte n_vac ≥ 0 de la v26 qui interdit cet effet. **C4 NON pour les deux formes.**
