# 1200 — BILAN : la loi de Gauss du soutien — qui compte, qui fixe le prix ?

18 décembre 2026. E : E/ANALYTIQUE.md, e1200.py, e1200_runs.py. V : V/V_1200.md (code indépendant, n'a pas lu E ; contexte : V/CONTEXTE_V.md). Cadre : v26 (charge soutenue), décidé par l'auteur le 18 décembre. Point de départ : la note de l'auteur « Les six rotors peuvent-ils mesurer la masse à travers une surface ? » (R57 : le bord ne lit que la parité ; coût de compression borné contre 4πG/k² exigé ; sensibilité à δ). Principe rappelé par l'auteur : « la polarisation n'affecte pas les baryons mais uniquement la charge temporelle ».

## Résultats

| Question | Retenu | Contenu |
|---|---|---|
| Q1 qui compte | **[D] (E = V), avec réserve** | Le flux de P_c à travers toute surface fermée vaut la charge enclose moins le fond, exactement et additivement (V sur réseau : +2 pour l'état A, +4 pour l'état B ; le même flux réduit modulo 2 donne 0 pour les deux : c'est la structure Z2 de l'auteur). Dans un domaine borné, 4πG P_c est le champ newtonien de la charge seule, à conditions aux limites et fond ρ̄ précisés (V) ; le flux n'en dépend pas. La non-localité est dans l'application ρ → q, l'énergie est locale en q. La source est |Ψ|², dont l'intégrale est le nombre de bosons (charge U(1)). **Réserve (V)** : le comptage vient de la contrainte de Gauss posée par multiplicateur à l'Étage II [P], non des rotors. |
| Q2 coût en 1/k² | **[D] (E = V)** | Par Parseval, K_pol(k) = 4πG/k² en densité est exactement le coût local q²/8πG en champ (vérifié sur réseau, V). Un milieu dont les charges sont portées par les sites, à couplages de portée finie, a un coût borné quand k → 0 (V) : ce n'est pas réparable sans contrainte de Gauss. **Les rotors ne doivent pas porter la charge** ; ils sont le milieu qui répond à son champ. La structure additive qui manque à R57 est un flux de liens à valeurs entières ou réelles, avec la loi de Gauss imposée à chaque site ; un site cubique a six liens, ce qui donne une lecture possible des « six rotors » [I, V]. |
| Q3 δ = 0 | **PARTIEL (V corrige E)** | Propriété structurelle : la **tangence** des sphères, 𝓕″(0) = 0 (V), équivalente à un hamiltonien à quatre états carré parfait, H = ½(M + Δ)², rotor sans tension en champ nul (E). Forme exacte de la loi fixée par 𝓕 : g_b = 2B𝓕′(y), g = B(y + 𝓕′(y)) (V). Mais δ = 0 demande en plus **trois éléments posés** : η = 1, λ = 1, et la normalisation 4πG·U₁ = 𝒰₁, qui identifie la raideur des rotors à G (V : « le vrai pont, non dérivé ») ; c'est la condition de coefficient g²_eff/4π = Gm²/ħc de la note de l'auteur (p. 9). L'identité (ii) de l'annexe n'a pas été reconstruite par V à partir des extraits : ouverte. Écarts : η ≠ 1 donne δ ≈ η² − 1 ; λ < 1, δ = −(1 − λ)² au second ordre (formule générale de V : δ = λ(2 − λ)η² − 1 ; E avait −(1 − λ)²/λ, même ordre) ; décentrage ε > 0 : δ ≈ 6ε ln(1/3ε) (E et V) ; ε < 0 : champ spontané sans baryons (V). |
| Q3 bornes | **[Ca] (V corrige E)** | E avait tiré |δ| ≲ 1,4 % de la dispersion de la BTFR en supposant g_b ≈ 1e-2 a0 ; V, sur les données : SPARC (2 696 points, 147 galaxies) |δ| ≲ 0,03 (1σ), 0,07 (2σ), fortement dégénéré avec Υ_disque ; la dispersion de la BTFR ne borne que |δ| ≲ 0,15. Lentilles de Mistele et al. (indicatif, sans covariances radiales, a0 fixé) : |δ| ≲ 0,005–0,015 (2σ) ; la préférence pour δ ≈ −1 % (E et V) vient des points R < 50 kpc et disparaît avec une coupure intérieure (V). La table δ = ±1 % de l'auteur est reproduite exactement (E et V). |
| Q4 quatre configurations | **[D, N] (E = V)** | Entre charges d'un même domaine, énergie mutuelle nulle au second ordre (gravité + soutien) ; résidu cubique positif (répulsif), de courte portée (≈ d⁻³), d'ordre q/a0 × G m²/d (E : ΔE/(Gm²/12R) ≈ 1,4 q(R)/a0 ; V : +2e-3 à +4e-3 pour un champ maximal de 0,01 a0). Cohésion : contact 4πGκ∫ρ_Aρ_B (V). Charge–baryons : exactement newtonien. Charge d'un autre domaine : newtonien si λ_s = 0, règle posée (« une seule polarisation par milieu »). |
| Q5 rotors | **[D, N] (E = V)** | Moyenne uniforme de e_Δ = y²/2 + G_2L ; point stationnaire y = d/√(1 − 6d) ; série 1/2, 1/3, 3/16, 1/8, 35/384… ; 𝒰₁(a0) = 13a0²/6 ; identité en λ ; fondamental à quatre états = e_Δ (doublement dégénéré). |
| Q6 lecture du champ de la charge seule | **réglé par le principe de l'auteur [P]** | La polarisation n'agit que sur la charge : X = P_vac + λP_c ne contient pas les baryons, et dans un domaine borné le vide n'ajoute aucune masse (∇²Φ = 4πG(ρ_b + ρ_c)). Les rotors n'ont pas à trier les champs ; les baryons ne voient que la métrique. Piste [I] : ce qui rend la charge saisissable par les rotors serait sa phase verrouillée sur l'horloge, que les baryons n'ont pas. |

## Verdict
- **C1 : OUI**, avec la réserve que le comptage vient de la contrainte de Gauss posée, non des rotors.
- **C2 : PARTIEL.** La tangence (rotor sans tension en champ nul) est la propriété structurelle des rotors ; η = 1, λ = 1 et la raideur égale à G restent posés. Les observations bornent |δ| à quelques pour cent (SPARC) et, à titre indicatif, au pour cent (lentilles).
- **C3 : OUI** au second ordre ; résidu cubique répulsif d'ordre q/a0.
- **C4 : OUI.**
- **Ce que cela dit de la note de l'auteur** : le Z2 de R57 et l'absence de coût en 1/k² viennent de ce que R57 met la charge sur les sites. Dans la v26, la charge est le condensat, comptée par sa loi de Gauss, et les rotors sont le milieu qui répond à son champ. Le seul pont non dérivé est un nombre : la raideur des rotors égale à G (g²/4π = Gm²/ħc).

## Points ouverts (V)
Groupe du flux (ℤ ou Z2) dans un modèle microscopique ; partie transverse d'un milieu de liens (non nulle à l'ordre q/a0 dans un disque) ; raideur égale à G ; en champ fort, g − g_b → a0 : dire où la charge existe (Système solaire : charge non en place autour du Soleil dans la v26, à confronter aux éphémérides).

## Ce que le dossier ne doit pas affirmer (fusion E et V)
1. Que les rotors comptent la charge (c'est la contrainte de Gauss posée).
2. Que δ = 0 est dérivé (tangence vérifiée ; η = 1, λ = 1, raideur = G posés).
3. Que R57 est réparé, ou réfuté comme modèle du milieu (seul son usage comme porteur de la charge est écarté).
4. Que 4πG P_c est le champ de la charge sans préciser les conditions aux limites et le fond.
5. Que le test des quatre configurations est nul exactement (nul au second ordre ; résidu cubique d'ordre q/a0).
6. Que SPARC fixe δ au pour cent (±0,07 à 2σ avec Υ libre).
7. Que les lentilles favorisent δ < 0.
8. Qu'un milieu de liens donne automatiquement un q irrotationnel.
9. Que la loi locale vaut en champ fort sans dire où la charge existe.
10. Que la piste « phase verrouillée sur l'horloge » est établie (interprétation).
