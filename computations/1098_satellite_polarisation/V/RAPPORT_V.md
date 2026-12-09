# 1098 — Rapport du vérificateur V (calcul indépendant)

Code : `V/verif_1098.py` (python3 + numpy), sortie complète : `V/sortie_verif_1098.txt`. Aucun fichier de `E/` lu.
Constantes : a0 = 1,132e-10 m/s², σ* = 248 km/s, h = 0,674, ρ̄_c = 0,12 ρ_crit/h² = 2,25e-27 kg/m³ = 3,33e-8 M☉/pc³, D = 25,1 ρ̄_c σ*².
Contrôles : 4πG U1(a0)/a0² = 2,1667 = 13/6 ; U1/B_q → 1 pour q → 0 ; seuils 25,1 / 12,55 / 6,28 (rapports 1 : ½ : ¼).

## 0. Lecture de la règle (article v25 contre protocole)
- **Normalisation de U1 et B_q : correcte.** Le 𝒰1 de l'éq. (U1) est 4πG U1 ; la forme du protocole, (q²/4πG)[…], est la densité d'énergie U1, cohérente avec B_q = q²/8πG. On a bien E(λ) = Aλ − B_qλ², A = Δ + B_q. Remarque sur l'article : l'équation E(λ) du §« Énergie de sélection » mélange les unités (𝒰1 et q²/2 en champ², ρσ*² en densité d'énergie) ; il faut lire 𝒰1/4πG et q²/8πG.
- **Pénalité : correcte pour la bascule, à corriger pour le retour.** Avec Π(λ) = Dλ/(1+λ), on a E'(0) = U1 + B_q + D − ρσ*² (donc D dans une poche non polarisable, comme dans le protocole), mais E'(1) = U1 − B_q + D/4 − ρσ*² (K̄ = 3H/2). Le critère « A > 2B_q » doit donc être pris avec D/4. Effet nul ici : D/ρσ*² vaut ~1e-5 pour les sphéroïdes et ≤ 2e-3 pour le Grand Nuage.
- **Deux écarts conservateurs du protocole.** (i) Dans l'article, q est le champ de la *charge* (4πG|P_c|). Le protocole prend le champ total (Wolf + V_c²/r), ce qui donne une borne haute du coût. (ii) ρ_W est la densité *locale* lissée (ℓ_Ψ = 0,5 pc), alors que le protocole prend la moyenne dans r_1/2. En profil isotherme, la densité locale vaut 1/3 de la moyenne, et je donne les deux marges (M_moy, M_loc).
- **Hors domaine de U1.** Pour q > a0, U1 = ∞ : la phase polarisable y est interdite. La marge M n'est alors pas définie et l'état est forcé non polarisable.

## Q1 — Domaine de l'hôte sur les orbites
Densité de charge de l'hôte en unités de ρ̄_c (sortie, bloc Q1) :
- Halo isotherme (V_c = 150/200/250 km/s) : 77 / 138 / 215 à r = 402 kpc (apocentre de Leo I, le plus lointain). Il vaut des milliers aux péricentres (45–82 kpc). Il franchit 12,55 au-delà de 1 Mpc.
- NFW hérité (c = 10, part de charge Ω_c/Ω_m = 0,84), M200 = 0,8 / 1,0 / 1,5e12 M☉ : 15 / 19 / 28 à 402 kpc, et 52–95 à 262 kpc (Leo I aujourd'hui).
- En ajoutant le coût de la charge de l'hôte (q = champ de la charge NFW), les parois sont à : coexistence 398 / 423 / 468 kpc, retour 544 / 585 / 670 kpc, naissance 280–288 kpc. Le coût réduit le gain de 22–34 % à 100 kpc. L'article donne R ≈ 0,05–0,1, plus faible : à revoir.

Toutes les orbites (péricentre et apocentre) restent sous le seuil de retour, donc dans le domaine polarisable par hystérésis. Seul l'apocentre de Leo I (401 kpc) touche la paroi de coexistence pour un hôte léger : il resterait polarisable par hystérésis, sauf si Leo I arrive pour la première fois. **Q1 : OUI** (Leo I est marginal vis-à-vis de la coexistence, mais pas du retour).

## Q2 — Marge de bascule spontanée M = ρ_W σ*²/(U1 + B_q + D)
Wolf à r_1/2 = 4/3 r_h, q = q_int + V_c²/R aligné, pour R = dGC, r_péri et r_apo, et V_c = 150, 200, 250 km/s :
- q/a0 vaut 0,16–0,64 : il reste partout sous a0.
- Minimum par objet (péricentre, V_c = 250) pour M_moy / M_loc : Draco 125/42, UMi 93/31, Carina 134/45, Sextans 67/22, Leo I 82/27, Leo II 180/60, Sculptor 77/26, Fornax 49/16. Le maximum atteint ~670 (Leo II à l'apocentre).
- Ordre de grandeur sans hôte : M ≈ 2(σ*/σ)²/f, avec f = (U1+B_q)/B_q ≈ 2–2,6, soit ~10³/f pour σ ≈ 9 km/s.

**Grand Nuage** (mes valeurs, tirées de la littérature) : V_c ≈ 92 km/s plat à 8,7 kpc (van der Marel & Kallivayalil 2014), d ≈ 50 kpc, r_péri ≈ 48 kpc (premier passage, Kallivayalil+ 2013), masse totale ~1–2e11 M☉ (Erkal+ 2019). Au péricentre, avec un halo isotherme interne :
| r (kpc) | V_c=150 : M_moy/M_loc | 200 | 250 |
|---|---|---|---|
| 4,5 | 10,1 / 3,4 | 6,9 / 2,3 | 4,2 / 1,4 |
| 8,7 | 8,4 / 2,8 | 5,1 / 1,7 | 2,9 / 0,97 |
| 15 | 5,8 / 1,9 | 3,0 / 1,0 | 1,6 / 0,53 |
| 30 | 2,8 / 0,94 | 1,2 / 0,41 | 0,57 / 0,19 |

À 8,7 kpc, selon l'estimateur du protocole, on a M > 1 mais M < 10 pour les trois V_c. Les marges M < 1 n'apparaissent que dans le halo externe et avec la borne haute alignée. Dans la phase polarisable, l'article ne fait garder au Grand Nuage sa charge que dans 4–5 kpc.

**Q2 : sphéroïdes OUI** (M ≥ 49 selon le protocole, ≥ 16 même en densité locale). **Grand Nuage : M > 1 mais < 10.**

## Q3 — Hystérésis
- Fenêtre de non-polarisation métastable, U1 + D < ρσ*² < U1 + B_q + D : jamais atteinte pour les 8 sphéroïdes (A/B_q ≈ −(M−1)f, soit −100 à −1700). Un sphéroïde né ou entré non polarisable bascule spontanément.
- Retour (E'(1) > 0) : jamais. Un sphéroïde polarisable le reste.
- Grand Nuage : la fenêtre n'est atteinte que dans la borne haute, en densité locale et au-delà de ~8 kpc (8,7 kpc à V_c = 250 ; 20 kpc à V_c = 200). Sa partie externe pourrait donc garder la phase d'entrée (dépendance à l'histoire), mais pas son corps.

## Q4 — Où un satellite n'est-il pas polarisé ?
- Seulement où q ≥ a0 (U1 infini). Le champ de l'hôte seul atteint a0 à r = 72 kpc pour V_c = 500 km/s et à 286 kpc pour 1000 km/s (champ total, borne haute). L'article donne, pour le champ de la charge, 65 kpc à 1e14 M☉ et 455 kpc à 1e15 M☉.
- Exemple : un analogue de Draco reste à M = 88 dans un champ d'hôte de 0,4 a0 et à M = 42 à 0,6 a0. Il ne devient non polarisable (q > a0) qu'au-delà de ~0,7 a0, côté aligné. Au centre du satellite, q_int → 0 et c'est le seul champ de l'hôte qui compte.
- Un satellite massif devient marginal par sa propre dispersion : M ≈ 1,2 pour σ = 200 km/s et 0,8 pour 250 km/s (à q_int = 0,5 a0). C'est le basculement des groupes (σ*), pas celui des naines.
- Effet sur les collisions : là où λ = 0, le contact g ∝ λ³ s'annule. Il n'y a de collision ni dans la charge du satellite ni avec celle de l'hôte : dans les cœurs d'amas, les deux charges sont des matières froides sans collision.

## Q5 — Même λ, contact entre les deux charges
**Oui.** Le champ d'état u(x) est unique en un point, et la charge est un seul condensat (ρ = |Ψ|²). La sélection lit la densité totale lissée ρ_W, donc le satellite et l'hôte ont le même λ en un même point. Le terme de cohésion, −(κ/2)4πGλ³∫(ρ − ρ̄)², avec ρ = ρ_sat + ρ_hôte, contient le terme croisé 2ρ_sat ρ_hôte : le contact agit entre les deux flots. Dans l'hôte polarisable, λ = 1 partout sur les orbites (Q1–Q3), ce qui satisfait la condition de la suite (b) de 1096 pour les huit sphéroïdes.

Conséquence pour Draco, UMi, Sextans et Leo II : la règle ne laisse pas seulement leur état non polarisable sans mécanisme, elle l'interdit. Leurs marges sont M_moy = 67–670 (M_loc ≥ 22), il n'y a aucune fenêtre métastable, et q/a0 ≤ 0,52. Pour les décrire en phase non polarisable, il faudrait un ingrédient extérieur à la règle de l'annexe C. La question ouverte est donc aggravée.

## Verdict
- 8 sphéroïdes seuls : **OUI** (M ≥ 49 aux deux rayons et pour les trois V_c ; orbites dans le domaine).
- Avec le Grand Nuage, comme le demande le protocole : **PARTIEL**. M > 1 pour tous, mais le Grand Nuage a une marge de 3 à 8 au corps (8,7 kpc) selon l'estimateur du protocole, et sa marge passe sous 1 dans son halo externe en densité locale avec la borne haute.
