# 1108 — E : analyse

## Q1 (D) — Réponse linéaire de la charge polarisée de l'hôte
Charge froide au repos, déplacement ξ, perturbation δρ = −∇·(ρξ), δp_k = 4πG (k̂k̂·ξ) ρ. On garde la gravité propre de la perturbation (+4πGρ, terme de Jeans), le soutien linéarisé (−(1+ν)4πGρ, avec 𝒰1'' = 1 + ν, cf. 1100) et la cohésion (+κk² dans le soutien). Il vient :
  **ω²(k) = 4πGρ_c [ν(k̂) + κk²]**, ν(k̂) = ν∥cos²θ + ν⊥sin²θ, ν∥ = 𝒱''(p_h), ν⊥ = 𝒱'(p_h)/p_h.
- La gravité propre du sillage est compensée par le soutien : le milieu est un ensemble d'oscillateurs stables, de fréquence ω0 = √(4πGρ_c ν), sans amplification de Jeans.
- La cohésion donne une vitesse c_κ = √(4πGρ_cκ) ≈ 1 km/s à 50 kpc ≪ V. L'écoulement est très supersonique, et la cohésion est négligeable pour le freinage.

Valeurs dans la Voie lactée (V_c = 200 km/s, M_b = 6e10 M⊙, charge = part fantôme d'un halo isotherme) :
| r (kpc) | p_h/a0 | ν∥ | ν⊥ | ω0 (1/Gyr) | V/ω0 (kpc) |
|---|---|---|---|---|---|
| 20 | 0,36 | 1,23 | 0,51 | 7,3 | 28 |
| 50 | 0,16 | 0,39 | 0,18 | 1,9 | 106 |
| 100 | 0,083 | 0,18 | 0,089 | 0,69 | 298 |
| 200 | 0,042 | 0,089 | 0,044 | 0,24 | 839 |

## Q2 — Force de freinage
- Pour un milieu d'oscillateurs (Bohr), seules les rencontres impulsives transfèrent de l'énergie, d'où une coupure b_max = 1,12 V/ω0.
- Or V/ω0 ≥ r dès 20 kpc : la coupure ne mord pas, et le logarithme est géométrique, ln(r/b_min), comme dans ΛCDM.
- La charge de l'hôte est froide et au repos : tout le milieu est plus lent que le satellite. Il n'y a donc pas le facteur de Chandrasekhar erf(X) − 2Xe^{−X²}/√π = 0,43 (X = 1) d'un halo isotherme à dispersion.
- **F_GKR/F_ΛCDM ≈ 1/0,43 ≈ 2,3** à densité égale. Il faut toutefois compter que l'auto-gravité du sillage, qui amplifie le freinage dans un halo de ΛCDM vivant (facteur ~1,5–2 selon les simulations), est compensée ici par le soutien : à prendre en compte, ce qui rapproche le rapport de 1–1,5.

## Q3 — Temps de fusion (orbite circulaire, t = 1,17 r²V_c/(GM ln Λ_eff))
| | ΛCDM, départ de 50 / 100 kpc | GKR (×1/2,3) |
|---|---|---|
| Grand Nuage (1,4e11) | 1,9 / 4,9 Gyr | 0,8 / 2,1 Gyr |
| Petit Nuage, Sagittaire (~1e10) | 10–12 / 33–37 Gyr | 4–5 / 14–16 Gyr |
| Fornax (2e9) | 42 / 141 Gyr | 18 / 60 Gyr |
| 1:1000 | 83 / 283 Gyr | 36 / 121 Gyr |
Le partage est le même que dans ΛCDM, en un peu plus rapide :
- au-dessus de ~1/30 à 1/10 de l'hôte, le satellite fusionne en quelques Gyr ;
- en dessous, il survit au-delà du temps de Hubble.

## Q4 — Observations
- **Barres** : entre 2 et 8 kpc, la charge vaut la part fantôme, faible là où dominent les baryons. Elle est bien moins dense qu'un halo de ΛCDM à pointe centrale, et le freinage des barres est donc plus faible (l'article donne ~0,08 de la densité de ΛCDM). Cela favorise les barres rapides, à vérifier avec ce cadre.
- **Nuages de Magellan** : le freinage est comparable à celui de ΛCDM, voire plus fort. L'objection d'Oehm & Kroupa contre le freinage de ΛCDM s'applique donc aussi à la GKR. Le Grand Nuage, en première chute, fusionnerait en ~1–2 Gyr.
- **Fusions** : la GKR est du côté de ΛCDM (halos qui freinent), pas de MOND (pas de halo).

## Verdict E
**OUI (prédiction nette)** : F_GKR/F_ΛCDM ≈ 1–2,3 à 50 kpc, ce qui place la GKR du côté de ΛCDM pour le freinage des satellites. Le freinage des barres est probablement plus faible, faute de pointe centrale. Le Grand Nuage et les satellites massifs fusionnent, les petits survivent.
