# 1206 — PROTOCOLE : la relation d'accélération radiale SPARC avec la fonction des rotors (hybride)

Écrit le 18 décembre 2026, avant tout calcul. Demande de l'auteur : « fais tout » (point 3). Le seul juge est l'observation.

## Modèles (α = 2 exact)
- **H1** hybride, η = 1 : g_N = 12 a_rot W_t'(a/(6 a_rot)), W_t = min_y[F(y) + (z − y)²/2], F = ½y² + 1/27 − (1/9 + y²)^{3/2} + |y|³. Un paramètre a_rot.
- **H2** hybride, η libre : g_N = 12 η a_rot W_t'(a/(6 a_rot)). Deux paramètres.
- **M** McGaugh et al. 2016 : g = g_N/(1 − e^{−√(g_N/a0)}). Un paramètre.
- **S** fonction simple : g = g_N/2 + √(g_N²/4 + g_N a0). Un paramètre.
Chaque modèle a en plus une dispersion intrinsèque σ_int (dex), ajustée.

## Données
SPARC (Lelli, McGaugh & Schombert 2016) : data/sparc/rotmod/*.dat et SPARC_Lelli2016c.mrt. Coupes de McGaugh et al. 2016 : Q ≤ 2, Inc ≥ 30°, erreur relative sur V_obs < 10 %, R > 0.

## Ajustements
- **A (Υ fixés)** : Υ_disque = 0,5, Υ_bulbe = 0,7 ; g_bar = (V_gas|V_gas| + Υ_d V_d² + Υ_b V_b²)/R ; points avec g_bar > 0. Vraisemblance gaussienne en log10 g_obs, σ² = σ_obs² + σ_int², σ_obs = (2/ln10)·errV/V_obs. Comparer max ln L, AIC, valeurs des paramètres, et les résidus médians par tranche de g_bar.
- **B (Υ marginalisés)** : Υ_d et Υ_b libres par galaxie, avec un a priori log-normal de largeur 0,1 dex autour de 0,5 et 0,7 ; profil (maximum) par galaxie, paramètres globaux et σ_int ajustés. Mêmes comparaisons.
- Information : rapport de vraisemblance H2/H1 (η ≠ 1 est-il préféré ?) et valeur de η.

## Critères (fixés maintenant)
- **C1** : l'hybride H1 est-il au moins aussi bon que M et S (Δ ln L ≥ −2 par rapport au meilleur) en A et en B ?
- **C2** : a_rot ajusté compatible avec a0 ≈ 1,2e-10 m/s² (à 20 % près) ?
- **C3** : η compatible avec 1 (à l'incertitude près des Υ) ?
- **C4** : résidus systématiques de H1 par tranche de g_bar inférieurs à 0,03 dex ?
Pas de distance ni d'inclinaison libres (limite déclarée).

## V
Agent indépendant, code propre, ne lit jamais E/.
