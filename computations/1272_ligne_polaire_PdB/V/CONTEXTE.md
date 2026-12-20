# 1272 — CONTEXTE pour V (autonome ; tiré de la v28 de la GKR)

## Le vide comme équation de gap critique

L'équation d'état du vide se décompose en couches d'énergie ξ ∈ [0, 1/3], de densité d'états linéaire N(ξ) = 3ξ (ligne de nœuds de la phase polaire de l'hélium 3 ; cône de Dirac du graphène). Chaque couche est un pseudo-spin BCS d'énergie E = √(ξ² + y²), où y est le champ réduit (gap). Le champ newtonien des baryons g_b agit comme un champ de paires extérieur.

Énergie des couches (θ = 0) :
F(y) = y²/2 + G(y), G(y) = ∫₀^{1/3} N(ξ)(ξ − √(ξ² + y²)) dξ = y³ − [(1 + 9y²)^{3/2} − 1]/27.
Au couplage critique (ν = 1), F″(0) = 1 − ∫N dξ/ξ = 0 : pas de terme quadratique. Avec un couplage ν, F_ν(y) = y²/2 + ν G(y), F_ν″(0) = 1 − ν.

Équation de gap avec source (B = 6 a₀) :
y = g_b/(2B) + ν y ∫₀^{1/3} N(ξ) dξ / √(ξ² + y²), ∫₀^{1/3} 3ξ dξ/√(ξ²+y²) = 3(√(1/9 + y²) − y) = √(1 + 9y²) − 3y.
La loi : g_b = 2B[y − D(y)], g = B[2y − D(y)], D(y) = y(√(1 + 9y²) − 3y) ; le champ porté par la charge est q = g − g_b = B D(y). En champ faible (ν = 1) : 3y² ≈ g_b/2B, q ≈ √(a₀ g_b) ; en champ fort g − g_b → a₀. Forme rationnelle : (g − g_b)(2g − g_b)² = a₀ g_b (4g − 3g_b).

Exposants (v28, θ = 0) : pour ν = 1/(1 + ε_G/2) > 1 sans source, y₀ = (ν² − 1)/(6ν), champ résiduel q₀ = a₀(ν² − 1)/ν (gap de Kopnin et Sonin pour le graphène, Δ₀ = ξ_m(ν² − 1)/(2ν), ici ξ_m = 1/3) ; β = 1, γ = 1, δ = 2, α_c = −1. La v28 indique aussi que, près du point critique, le rapport du gap à la température critique tend vers 2 ln 2 (convention de Kopnin–Sonin : T_c = ξ_m(ν − 1)/(2 ln 2)).

## Température des couches (annexe A de la v28)

À la température θ des couches (en unités de leur énergie), pour un écart linéaire en Δ (pseudo-spin à deux niveaux ±E), le noyau devient
K_ν,θ(y) = ν ∫₀^{1/3} N(ξ) tanh(E/θ)/E dξ,
et la susceptibilité de champ nul est décalée comme un écart à la raideur critique, ε_G(θ) = 6θ ln 2 (avec ν = 1). La v28 en tire : garder 99 % du supplément profond jusqu'à g_b = 4×10⁻⁵ a₀ demande θ ≲ 6×10⁻⁴ (écart linéaire) ; ailleurs elle donne Θ₉₉ ≃ 6,56×10⁻³ g_b/a₀. Avec température, la loi s'écrit g_b = 2B y[1 − K_ν,θ(y)], q = B y K_ν,θ(y).

## Analogie hélium 3 (revue)

En couplage faible, la phase polaire passe continûment à la phase B distordue polaire (PdB), dont la famille de gap est |Δ(k)|² = Δ_P² cos²θ_k + y² (gap complet y) ; la composante transverse est supprimée par la brisure de paires et apparaît sous T_PB. Le couplage fort de l'hélium 3 intercale une phase chirale A distordue (gap à points de nœuds aux pôles). Dans le dictionnaire de la GKR : la couche Δ = |n·m|/3 est la tranche de p_z, y l'amplitude transverse, le postulat ν = 1 place le vide sur la ligne polaire → PdB à son extrémité θ = 0.

## Données observationnelles utiles

Plus faible champ testé dans SPARC : g_b ≈ 4×10⁻⁵ a₀ ; a₀ = 1,132×10⁻¹⁰ m s⁻². L'échelle d'énergie E_c des couches n'est pas fixée par la théorie (la v28 discute E_c ~ mc², mc² ≈ 2,5–3 eV).
