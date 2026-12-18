# 1200 — E : la loi de Gauss du soutien — qui compte, qui fixe le prix ?

18 décembre 2026. Code : e1200.py ; cellules du noyau (sorties ci-dessous). Cadre : v26 (charge soutenue).

## Q1 — Qui compte [D]
- La contrainte de l'Étage II, Δ_h φ_c = |Ψ|² − ρ̄ avec P_c = −Dφ_c, donne −D·P_c = |Ψ|² − ρ̄. Par le théorème de la divergence, pour toute surface fermée ∂Ω : −∮ P_c·dA = ∫_Ω (|Ψ|² − ρ̄) dV, **exactement, pour toute configuration**. Les états A et B de l'auteur (2 et 4 charges à l'intérieur) ont des flux qui diffèrent de deux masses de quantum (fond soustrait).
- Dans un domaine borné (n_vac ≡ 0), ∇²Φ = 4πG(ρ_b + ρ_c) ; la partie sourcée par la charge, Φ_c, vérifie ∇²Φ_c = 4πG(ρ_c − ρ̄) avec les mêmes conditions de bord : **4πG P_c = −∇Φ_c est le champ newtonien de la charge seule**. Le comptage est la loi de Gauss de la gravitation, restreinte à la source |Ψ|².
- **La non-localité est dans l'application ρ → q** (inversion du laplacien, comme le champ coulombien en jauge de Coulomb), pas dans l'énergie : U_u(|X|) et la cohésion κ|DX|² sont locales en q. L'Étage II est instantané sur les tranches (ΔT = 0, pas de courbe causale fermée, article).
- **Ce qui distingue la charge des baryons** : la source est |Ψ|², la densité du condensat, dont l'intégrale est le nombre de bosons, charge U(1) conservée et additive. Les baryons n'entrent pas dans P_c ; ils entrent par g_b (accélération de l'horloge), si bien que la loi n'est pas lue sur le champ total (ce qui donnerait un effet de champ extérieur, exclu dans la v26).

## Q2 — Le coût en 1/k² [D]
- Longitudinal : −ik·P_k = δρ_k ⇒ P_k = ik δρ_k/k², |P_k|² = |δρ_k|²/k². Donc, par Parseval, ∫ q²/8πG dV = 2πG ∫|P_c|² dV = 2πG Σ_k |δρ_k|²/k² : pour une onde de valeur quadratique moyenne x, le coût par volume est (4πG/k²) x²/2. **K_pol(k) = 4πG/k² en densité est exactement le coût local q²/8πG en champ.**
- Un milieu qui répond **localement au champ q** de la charge, avec une énergie ½q² par unité de 4πG (c'est le rotor bloqué : « contribue ½y², la réponse newtonienne »), réalise donc la croissance en 1/k² sans aucune portée longue : la longue portée est entièrement dans Gauss.
- **Situation de R57** : dans le modèle de l'auteur, les charges sont portées par les sites (Q_i, défauts de cycle), et le test porte sur le coût d'une modulation de densité de ces porteurs dans le gaz libre : il est borné (×1,15 de 24 à 336 cellules). C'est attendu : un milieu dont l'énergie est locale en densité ne peut pas donner 1/k². La v26 n'attribue pas les charges aux rotors : la charge est le condensat Ψ, les rotors sont le diélectrique qui répond à son champ. Le résultat de l'auteur ne contredit pas la v26 ; il montre que **les rotors ne doivent pas être les porteurs de la charge**.

## Q3 — δ = 0 : identité ou réglage ? [D, Ca]
**Contrôle.** La table de l'auteur est reproduite exactement : g/g_loi = 1,043 / 0,959 à y = 1e-2 ; 1,604 / 0,623 à 1e-4 ; 10,019 / 0,100 à 1e-6 (δ = ∓1 %).

**Trois propriétés structurelles donnent δ = 0, et chaque écart donne un δ calculable :**
1. **Tangence (rotor sans tension en champ nul) [D].** La réalisation à quatre états s'écrit H = ½(M + Δ)², carré parfait, avec M = y·Γ + ΔΓ₄ (vérifié : ½(M + Δ)² = ½y² + Δ² + ΔM) ; l'état fondamental est ½(√(y² + Δ²) − Δ)², nul avec une pente nulle en y = 0 (vérifié numériquement à 7e-15 sur 200 tirages). Si le décalage d'identité et le coefficient de Γ₄ diffèrent (Δ + ε), le rotor est sous tension en champ nul (énergie ε²/2) et l'énergie gagne un terme en y² : b ≈ δ p + p² avec δ ≈ 2c/(1 − c), c = ⟨ε/(Δ + ε)⟩ = 3ε ln(1 + 1/3ε) (ajustement numérique : δ = 0,003, 0,013, 0,031, 0,236 pour ε = 1e-4, 4e-4, 1e-3, 1e-2). Soustraire la constante ε²/2 ne supprime pas le terme en y² : c'est la tension, non l'énergie de repos, qui compte.
2. **Potentiel commun η = 1 [D sous les hypothèses de l'annexe (ii)].** Avec l'argument |P_vac + ηλP_c|, g_b = (η² − 1)p + η³p²/a0 + … : δ ≃ η² − 1.
3. **Rotors pleinement actifs λ = 1 [D].** Avec 𝒰_λ(λq) = λ𝒰₁(q) + λ(1 − λ)q²/2, le soutien vaut λ𝒰_λ′(λq) et l'équilibre g_b + q = λ𝒰₁′(q) + λ(1 − λ)q donne g_b = λ𝒱′(q) − (1 − λ)²q : **δ = −(1 − λ)²/λ ≤ 0** (après division par λ, qui renormalise a0).

**Bornes observationnelles [Ca].**
- (a) BTFR (dispersion intrinsèque 0,026 dex) dans la partie plate, g_b ≈ 1e-2 a0 : |δ| ≤ 0,014 ; à 3e-2 a0 : 0,028 ; à 0,1 a0 : 0,066. D'où **|δ| ≲ 1,4 %**, soit ε ≲ 4e-4 (0,1 % du rayon maximal de la couche), |η − 1| ≲ 0,7 %, λ ≳ 0,89.
- (b) Indicatif, lentilles de Mistele et al., tranche 4 (12 points de 34 à 994 kpc, loi pour une masse ponctuelle, sans gaz chaud ni épuisement de l'inventaire, M_b libre, log M_b ≈ 11,36) : χ² = 36,4 à δ = 0 ; minimum vers δ ≈ −1 % (χ² ≈ 26) ; δ = +0,5 % : +8,7 ; δ = −3 % : +15. Les données préfèrent une remontée légère au-delà de 300 kpc, dégénérée avec le gaz chaud circumgalactique : **|δ| ≲ 2 %, sans préférence robuste**.

## Q4 — Le test des quatre configurations [D, N]
- **Second ordre [D].** Pour deux groupes de charge d'un même domaine, l'énergie E₀ ne contient q²/2 qu'à travers 𝒰₁ − q²/2 = 𝒱 : le terme croisé du soutien (+G m_A m_B/12R dans la combinaison de l'auteur) annule exactement le terme croisé gravitationnel (−G m_A m_B/12R). **Deux groupes de charge d'un même domaine n'interagissent pas au second ordre.**
- **Résidu cubique [N].** Deux sphères de Plummer (grille cylindrique resserrée autour des centres, convergence en n et en L à 1e-3) : ΔE = +4,91e6, +4,94e9 et +2,45e13 M☉(km/s)² pour m = 1e9, 1e10, 1e11 M☉ (a = 2, 3, 5 kpc ; R = 50, 50, 30 kpc), soit ΔE/(G m²/12R) = 6,9e-4, 6,9e-3 et 0,21, c'est-à-dire **≈ 1,4 q(R)/a0 en régime profond**, de signe positif : une **répulsion faible** entre groupes de charge, qui disparaît en champ faible.
- **Charge et baryons [D]** : le terme −g_b·q de E₀ donne l'énergie mutuelle newtonienne −∫Φ_b ρ_c = −G m_b m_c/D. **Charge d'un autre domaine** (satellite non polarisable, « une seule polarisation par milieu ») : le soutien ne lit que la charge de son domaine, l'interaction est newtonienne [D, v26].

## Q5 — Le terme cubique vient des rotors [D, N]
Forme fermée 𝒰₁(p) = p²[4(2 + s)/(3(1 + s)²) − 1/2] : égale à p²/2 + p³/3 + 3p⁴/16 à 1e-10 près en p = 1e-3 ; 𝒰₁ − p²/2 − v = 0 à 1e-16 près sur [1e-3, 0,9] ; 𝒰₁(1) = 13/6. Énergie fondamentale du système à quatre états = e_Δ à 7e-15 près.

## Q6 — Ce qui reste posé [I, O]
- **Comment les rotors lisent le champ de la charge seule** : c'est le potentiel commun |P_vac + λP_c| (statut P). Gauss fournit le champ ; il faut que le rotor du domaine y soit couplé, et pas au champ des baryons.
- **Ce qu'un secteur des six rotors devrait réaliser** : non pas porter la charge, mais répondre localement à un champ vectoriel (le champ de la charge) par un hamiltonien carré parfait (tangence), avec λ = 1 dans le volume.
- Le modèle R57 reste utile comme modèle du **milieu** s'il admet un champ extérieur couplé aux six directions γ ; sa structure Z2 ne concerne alors que ses propres défauts, pas la charge du condensat.

## Verdict E
- **C1 : OUI [D].** Le comptage est exact et additif (Gauss pour |Ψ|²), et le coût en 1/k² est un coût local en champ.
- **C2 : OUI [D, Ca].** δ = 0 découle de trois propriétés structurelles (tangence = hamiltonien carré parfait ; η = 1 ; λ = 1) ; les observations imposent |δ| ≲ 1,4 % (BTFR) et |δ| ≲ 2 % (lentilles, indicatif).
- **C3 : OUI.** Interaction nulle au second ordre entre charges d'un même domaine, résidu cubique répulsif ≈ 1,4 q/a0, newtonienne avec les baryons et les autres domaines.
- **C4 : OUI.**

## Ce que le dossier ne doit pas affirmer
1. Que les rotors « comptent » la charge : c'est la contrainte de Gauss de l'Étage II (même équation que la gravité) qui compte.
2. Que le potentiel commun (lecture du champ de la charge seule) est dérivé : il reste posé.
3. Que R57 est réfuté comme modèle du milieu : seul son usage comme porteur de la charge est écarté.
4. Que la borne des lentilles est robuste (masse ponctuelle, sans gaz chaud ni épuisement).
5. Que le résidu cubique de Q4 est mesurable : il est d'ordre q/a0.
