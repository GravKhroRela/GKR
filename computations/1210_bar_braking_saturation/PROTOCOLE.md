# 1210 — PROTOCOLE : freinage de la barre par la charge soutenue, traitement analytique de la saturation

Écrit le 18 décembre 2026, avant tout calcul. Demande de l'auteur : analytique d'abord (« est-il possible de faire des calculs analytiques ? », puis « va y »). Remplace le projet de simulation 2D. Contexte : 1115 ; 1179 et V_1179 (freinage linéaire résonant ; oscillateurs locaux ω_⊥² = s V1(q)/q, ω_∥² = s V2(q), s = 4πGρ_c ; parts linéaires −94/−101 (⊥) et −3,7/−4,8 (∥) km/s/kpc/Gyr à Ω_b = 35,5 ; saturation non tranchée ; paroi |q| = a0). Architecture v26, U''_pol(0) = 4πG posé.

## Cadre
Modèle sphérique équivalent de la Voie lactée (bulbe de Hernquist, disques exponentiels mince et épais, gaz ; masse enclose), loi 𝒱'(q0) = g_b avec 𝒱'(p) = 2p[(1 − p/a0)^{−1/2} − 1], a0 = 3493 (km/s)²/kpc ; s = (1/r²)d(r²q0)/dr. Barre : quadrupôle Φ_2(r) sin²θ e^{2i(φ−Ω_b t)}, m = 2, Ω_b = 35,5 km/s/kpc ; moment d'inertie I_bar = 5e10 – 2e11 M☉ kpc².

## Questions
- **Q0 (N)** : étalonnage : ω_⊥ et ω_∥ du modèle aux rayons 2 ; 4 ; 6,6 ; 9 kpc, comparés au tableau de 1179. Rayons de résonance ω = 2Ω_b.
- **Q1 (D)** : plafond d'énergie par unité de masse d'un élément en résonance, imposé par la paroi |q| = a0 : transverse ε_⊥ = [𝒱(a0) − 𝒱(q0)]/s ; longitudinal ε_∥ = [𝒱(a0) − 𝒱(q0) − 𝒱'(q0)(a0 − q0)]/s.
- **Q2 (D)** : bilan d'énergie et de moment cinétique (ΔE = Ω_b ΔL) : la barre ne peut être freinée durablement que si la charge balayée par la résonance peut absorber l'énergie exigée. Avec l'énergie de traversée de résonance E_LZ = πF²/(4m|Ω̇|) plafonnée à ε_max, montrer que le freinage auto-cohérent vérifie ⟨min(Ω̇_lin f/(⟨f⟩|Ω̇|), Λ)⟩ = 1, où f(θ) est la distribution angulaire du forçage et Λ = ε_max (dM/dΩ_b)/(I_bar Ω_b) ; d'où : Λ < 1 ⇒ pas de freinage durable ; Λ > 1 ⇒ freinage réduit, à calculer.
- **Q3 (N)** : valeurs de Λ (⊥ et ∥) pour la Voie lactée, et freinage auto-cohérent avec Ω̇_lin pris dans 1179.
- **Q4 (D, Ca)** : la loi de traversée non linéaire (Duffing raidissant, autorésonance de Friedland) : exposant de r(|Ω̇|), comparaison avec 0,7–0,85 (1179).
- **Q5 (Ca)** : avec pression (c_eff), l'énergie quitte la zone de résonance sous forme d'ondes (Goldreich–Tremaine) : le plafond tient-il encore ? Temps de fuite contre temps de remplissage.

## Critères (fixés maintenant)
- **C1** : Λ_⊥ < 1 (OUI/NON) avec les hypothèses les plus favorables au freinage (paroi comme seul plafond, coquille sphérique entière).
- **C2** : freinage auto-cohérent final comparé à −4,5 ± 1,4 (favorable si ≤ 8,7 en valeur absolue).
- **C3** : la conclusion survit-elle à la pression (Q5) ?
Limites : modèle sphérique, approximation locale, forçage quadrupolaire, étalonnage sur 1179.

## V
Agent indépendant, code propre, ne lit jamais E/.
