# 1212 — PROTOCOLE : sélection de phase quand l'horloge suit la charge (α = 0) — le croisement des courants comme déclencheur

Écrit le 18 décembre 2026, avant tout calcul. Demande de l'auteur (étape 1, « priorité absolue ») : montrer que le même système reste strictement non polarisé dans l'Univers jeune et devient polarisable dans les galaxies, éventuellement grâce au croisement des courants.

## Cadre (décisions en vigueur)
- v26 : charge soutenue, U''_pol(0) = 4πG posé (1211 : c'est la tangence, unique valeur donnant la loi profonde).
- G_cos = G impose α = L = 0 dans la famille khronométrique (pépites p. 7–8). Le coefficient de la pénalité d'expansion de la v26 (λ_kh = α/(1−2α)) disparaît, avec les seuils 25,1 / 12,55 / 6,27.
- Énergie de sélection v26 à charge donnée : E(λ) = λ[(𝒰1(q) + q²/2)/4πG − ρ_W σ*² + Π] − λ² q²/8πG ; λ(u) = sin²(πu/2) ; σ* = 248 km/s (A).
- Pépites p. 7 : « le condensat donne sa cinétique au khronon ; comobile, il est géodésique avant croisement dans la limite de poussière ; ensuite le courant moyen peut tourner ». Pépites p. 5 : « sans germe, le domaine reste fermé ; un zéro exact persiste ». Pépites p. 16 : la dispersion locale passe de 2e-4 à 0,15 au contact des courants, puis redescend.

## Questions
- **Q0 (D) — ce qui casse sans pénalité.** Avec Π = 0 : (a) sur le fond homogène (q = 0), l'état non polarisé est-il instable (A < 0) ? Taux de croissance du mode uniforme de u comparé à H (avec K_u de la v26) ; (b) sans gain permanent (σ* = 0), l'état polarisé d'une galaxie est-il instable (A > 2B_q) ? Conclusion attendue : il faut un gain permanent ET un coût propre au fond.
- **Q1 (D) — le croisement peut-il entretenir ?** Un gain qui lit la dispersion locale (multi-flux) de la charge s'annule-t-il quand la charge refroidit et se condense au repos, comme l'exige la loi (1138 : loi exacte ⇒ charge froide) ? Distinguer déclencheur et entretien.
- **Q2 (D) — l'horloge portée par la charge.** Avec α = 0, montrer (ou réfuter) à partir de L_TΨ que les tranches de l'horloge suivent le flot de la charge avant croisement : K = θ (taux d'expansion du flot), K̄ ≈ 3H(1 − δ̇/3H) dans le régime linéaire. Après croisement (halo virialisé), que vaut K̄ lissé : ≈ 0 (pas d'expansion moyenne) ? Si oui, une pénalité d'expansion lit exactement « avant / après croisement ».
- **Q3 (C) — pénalité à coefficient propre.** Π = λ δλ (P/2) K̄², avec δλ indépendant de α (α = 0 conservé). (a) Rapport pénalité / chaleur latente sur le fond, à tout z : Π/(ρ̄_c σ*²) = (3/2)(δλ/Ω_c)(c/σ*)² × [H²/H²_matière] ; borne inférieure sur δλ pour que le fond reste stable avec marge à tout z (rayonnement, matière, Λ). (b) Après croisement (Π → 0) : quelles masses de halo deviennent polarisables (Δ = 𝒰1(q)/4πG − ρσ*² < 0, charge héritée) ? Comparer à la bascule observée galaxies / groupes (1–2,5e13 M☉). (c) Pendant l'effondrement avant croisement (K < 0) : la pénalité protège-t-elle encore (fenêtre au retournement, cf. 1057) ?
- **Q4 (D, C) — compatibilités.** (a) G_cos = G : la pénalité est nulle là où λ = 0 ; le fond non polarisé garde-t-il G_cos = G exactement ? (b) Dans un domaine polarisé, la pénalité donne une cinétique locale à l'horloge : signe de v_T², ordre de α₂ local, borne des pulsars (lissage ℓ_Ψ). (c) Principe d'équivalence : la pénalité lit l'horloge, pas les vitesses de la charge ; mais si l'horloge suit la charge (Q2), lit-elle indirectement ses vitesses ? Distinguer vitesse absolue (interdite) et divergence du flot (invariante par changement de référentiel).
- **Q5 (C) — chronologie.** Le fond reste-t-il strictement non polarisé (u = 0 exact, aucun mode instable) jusqu'au premier croisement (z ~ 20–30 pour les plus petits halos) ? Rien avant la recombinaison ni pendant la croissance linéaire ?

## Critères (fixés maintenant)
- **C1** : fond linéaire strictement non polarisé à tout z avant croisement (OUI/NON).
- **C2** : galaxies virialisées (V_f = 50–300 km/s) polarisables sans seuil ajouté à la main (OUI/NON).
- **C3** : bascule galaxies / groupes à un facteur 3 près de 1–2,5e13 M☉ (OUI/NON).
- **C4** : G_cos = G et principe d'équivalence respectés (OUI/NON, ou conditions).
- **C5** : nombre de constantes : δλ remplace α (aucune constante ajoutée en net) ; dire si c'est acceptable.
Limites : halos sphériques, charge héritée de type NFW, lissage ℓ_Ψ, analytique d'abord.

## V
Agent indépendant, code propre, ne lit jamais E/.
