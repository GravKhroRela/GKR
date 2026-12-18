# 1212 — E : analyse (18 déc. 2026)

Calculs : cellule de calcul du 18 déc. (stabilité du fond, borne sur δλ, halos NFW après croisement) ; sortie recopiée en fin de fichier.

## Q0 — Sans pénalité, le fond se polarise ; sans chaleur latente, les galaxies se dépolarisent [D, N]
- Fond homogène : q = 0, donc A = Δ = −ρ_W σ*² < 0 : l'état non polarisé est instable. Mode uniforme de u (cinétique (K_u/2c²)u̇²) : γ² = π²c²ρσ*²/(2K_u). Avec K_u = 3,9e29 J/m : γ/H = 5,7e3 (z = 0), 1,0e4 (z = 10), 8,9e3 (z = 1100). Le fond basculerait en une fraction infime d'un temps de Hubble.
- Galaxie sans gain (σ* = 0) : A = 𝒰1/4πG + q²/8πG ≥ q²/4πG = 2B_q (car 𝒰1 ≥ q²/2) : l'état polarisé est instable à charge fixée.
- Conclusion : il faut un gain permanent (la chaleur latente) ET un coût propre au fond en expansion.

## Q1 — Le croisement des courants peut déclencher, pas entretenir [D]
Un gain qui lirait la dispersion locale (multi-flux) de la charge s'éteint quand la charge refroidit et se condense au repos ; or la loi exacte exige une charge froide (1138). Le croisement ne peut donc pas être le gain lui-même. Il peut en revanche marquer le moment où le coût du fond s'éteint (Q2).

## Q2 — Avec α = 0, l'horloge suit la charge et la pénalité lit « avant / après croisement » [D sous hypothèse, C]
- Avec α = λ_kh = 0 et α̂ → 0, le seul terme qui contient T (hors pénalité) est L_TΨ, qui verrouille la phase du condensat sur l'horloge. Sa variation impose ∂_μT ∥ ∂_μθ : les tranches sont orthogonales au flot du condensat (irrotationnel avant croisement). Hypothèse : la pénalité, petite (δλ ~ 1e-6), ne déplace pas ce verrouillage au premier ordre (à vérifier par V).
- Alors K = ∇_μ n^μ = θ (taux d'expansion du flot), et par continuité **K = −D ln ρ/Dt** le long du flot.
  - Fond : K = 3H.
  - Régime linéaire : K = 3H − δ̇/(1+δ) ≈ 3H(1 − f δ/3) : la pénalité reste presque entière.
  - Effondrement avant croisement : K < 0, |K| grand : la pénalité protège encore.
  - Après croisement et virialisation, halo stationnaire : K̄ lissé = −D ln ρ̄/Dt → 0 : **la pénalité s'éteint**.
- La pénalité ne lit ni la vitesse absolue ni la dispersion de la charge, mais la variation de sa densité le long du flot (scalaire invariant). Cela distingue ce critère de celui que 1075 a exclu (ρ/σ³, qui lit les vitesses).
- Fenêtre au retournement : à l'instant du retournement d'une coquille, D ln ρ/Dt = 0 momentanément (cf. 1057). Fenêtre brève, suivie d'un effondrement qui rallume la pénalité ; sans conséquence avant virialisation [C, à vérifier].

## Q3 — Pénalité à coefficient propre δλ [N]
(a) Fond : Π/(ρ̄_c σ*²) = (3/2)(δλ/Ω_c)(c/σ*)² E²(z)/[Ω_m(1+z)³]·Ω_m … chiffré numériquement. Pour δλ = 3e-6 : 25,3 (z = 0), 10,0 (z = 1), 8,1 (z = 3), **7,9 minimum vers z ≈ 10**, 8,1 (z = 100), 10,4 (z = 1100), 31 (z = 1e4). Stabilité marginale du fond à tout z pour δλ ≥ 3,8e-7. Ce sont exactement les anciens seuils de la v26 (25 aujourd'hui, 7,8 à grand décalage) : rien n'est perdu en remplaçant α par δλ.
(b) Après croisement (Π = 0), halos NFW (charge = 0,84 × NFW, c(M) de Dutton & Macciò 2014), Δ/(ρσ*²) à 0,1 / 0,5 / 1 R500 :

| M200 (M☉) | 0,1 R500 | 0,5 R500 | R500 | zone polarisable |
|---|---|---|---|---|
| 1e11 | −0,97 | −0,95 | −0,94 | tout le halo |
| 1e12 | −0,89 | −0,78 | −0,76 | tout le halo |
| 3,2e12 | −0,77 | −0,56 | −0,51 | tout le halo |
| 1e13 | −0,50 | −0,09 | +0,01 | jusqu'à ≈ R500 |
| 3,2e13 | +0,18 | +0,91 | +1,11 | cœur minuscule (0,03–0,06 R500) |
| ≥ 1e14 | > 0 | > 0 | > 0 | aucune |

**Bascule à M200 ≈ 1–2e13 M☉ (M500 ≈ 0,7–1,4e13)**, dans la fenêtre observée 1–2,5e13 : la séparation galaxies / groupes de la v26 survit, portée par σ* et le coût de la charge, sans la pénalité dans les halos virialisés. Au-delà du rayon où le flot cesse d'être stationnaire (chute), la pénalité se rallume : la taille des domaines est fixée par la zone virialisée.
(c) Effondrement : K < 0 ⇒ Π > 0 : pas de polarisation pendant la chute (sauf la fenêtre brève du retournement).

## Q4 — Compatibilités [D, C]
- G_cos = G : la pénalité porte le facteur λ ; sur le fond non polarisé (λ = 0) elle est nulle : G_cos = G exactement [D].
- Dans un domaine polarisé, la pénalité donne une cinétique locale à l'horloge ; comme dans la v26, le lissage ℓ_Ψ de K̄ est nécessaire pour la borne des pulsars (sans lissage α₂ ~ −δλ/4). À chiffrer par V.
- Principe d'équivalence : voir Q2 (divergence du flot, pas de vitesse absolue).

## Q5 — Chronologie [C]
Avec δλ ≥ 3,8e-7 (marge ×8 pour 3e-6), le fond linéaire reste strictement non polarisé à tout z : u = 0 est stable (E'(0) > 0) tant que δ ≲ 6–7 (seuil 7,9 à grand z), donc pendant toute la croissance linéaire, la recombinaison et la nucléosynthèse. Les premiers domaines naissent à la virialisation des premiers halos (z ~ 20–30).

## Critères (E)
- C1 : OUI (δλ ≥ 3,8e-7). C2 : OUI (tous les halos ≤ 1e13). C3 : OUI (bascule 1–2e13 M200). C4 : OUI pour G_cos = G ; pulsars à vérifier (lissage). C5 : δλ remplace α, aucune constante ajoutée en net.

## Sortie numérique (cellule du 18 déc.)
Fond, Π/(ρ_c σ*²) pour δλ = 3e-6 : z = 0 : 25,29 ; 0,5 : 13,02 ; 1 : 10,03 ; 2 : 8,49 ; 3 : 8,12 ; 10 : 7,88 ; 100 : 8,07 ; 1100 : 10,38 ; 1e4 : 30,9 ; 1e6 : 2309. δλ_min = 3,81e-7.
Instabilité sans pénalité : γ = 1,25e-14 s⁻¹ (z = 0, γ/H = 5,7e3) ; 4,57e-13 (z = 10, 1,0e4) ; 4,57e-10 (z = 1100, 8,9e3).
