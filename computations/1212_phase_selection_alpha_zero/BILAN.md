# 1212 — BILAN : sélection de phase avec α = 0 — NON ; la sélection exige une horloge raide (α ≳ 4e-7), donc G_cos ≠ G (accepté par l'auteur)

18 décembre 2026. E : E/ANALYTIQUE.md (+ cellule de calcul). V : V/V_1212.md et cinq scripts (code propre, n'a pas lu E). **V réfute la conclusion de E sur le point central (Q2).** Verdict retenu : celui de V.

## Image
Avec α = 0, l'horloge suit bien le flot de la charge, mais c'est une feuille de papier sans raideur : rien ne l'empêche de s'incliner. Dès qu'une galaxie se polarise, l'horloge s'y détend, rejette l'expansion vers le voisinage, et la phase polarisée gagne de proche en proche. Pour que le fond tienne, il faut une feuille un peu rigide : c'est α.

## Résultats
- **Q0 [D, N] (E = V)** : sans pénalité, le mode uniforme de u croît 5,6e3 (z = 0) à 1e4 (ère de la matière) fois plus vite que l'expansion ; un germe quantique (δu ~ 1e-47) suffit en ~108 e-folds : « le zéro exact persiste » ne protège pas. Sans chaleur latente, l'état polarisé d'une galaxie est instable (𝒰1 > q²/2) en 0,07–1 Myr. Il faut un gain permanent et un coût propre au fond.
- **Q1 [D] (E = V)** : un gain lu sur la dispersion des courants peut déclencher, pas entretenir (la loi exige une charge froide).
- **Q2 (V corrige E)** :
  - [D] Avec α = 0, là où λ = 0, L_TΨ est une équation de Hamilton–Jacobi dont les caractéristiques sont les lignes de flot : des tranches alignées au départ restent comobiles jusqu'au croisement, K = θ = −D ln ρ/Dt (E avait raison sur ce point ; l'alignement initial est [P]).
  - [D] **Mais L_TΨ ne donne aucune raideur à l'inclinaison des tranches** (coût d'ordre 4 seulement ; < 1,8 % du gain même près de c). Partout où λ > 0, l'horloge se relâche (K̄ → 0) et rejette l'expansion dans la phase non polarisée voisine. Avec une raideur de base α_b, le coefficient net de la pénalité d'un domaine fini vaut α_b δλ/(α_b + δλ) (vérifié ; redonne la « moitié » de la v26 pour α_b = δλ) ; pour α_b = 0 il est nul.
  - Conséquence [C] : la pénalité ne protège que le mode exactement uniforme ; le premier domaine polarisé envahit le fond.
  - Après croisement, K̄ ≈ 0 n'est que [C] ; dans la zone de chute K̄ ≈ −20H.
  - Avec α = 0 exactement, la régularité de l'horloge aux zéros du condensat est perdue (l'article demandait α ≳ 2,6e-68) [O].
- **Q3 [N]** : (a) fond stable pour δλ > 3,8e-7 (7,6e-7 avec marge ×2 ; 1,7e-6 pour couvrir les régions linéaires jusqu'à δ = 1) ; minimum de E²/(1+z)³ = 0,3115 vers z ≈ 11 (E = V). (b) Après croisement (Π = 0) : naissance spontanée à R500 pour M500 ≈ 2,6e12, coexistence 7,3e12 (6,2–8,5e12 pour σ* = 235–260), aucune zone polarisable au-delà de 2,5e13 (1,1–6,9e13 selon c) : compatible avec 1–2,5e13 à un facteur 3 près, **mais identique à 1124** : la bascule ne doit rien à Π → 0 (correction de V à E). (c) Avec une horloge comobile, la fenêtre au retournement est inévitable : Π/(f_cρσ*²) = (3/4)(δλ/f_c)(c/σ*)²(1 + cos η) ; pour δλ = 1e-6 elle s'ouvre dès δ_lin = 0,44 et dure de 0,26 à 1,74 t_ta ; avec le gradient K_u, les halos de V_vir ≳ 75–93 km/s, groupes et amas compris, se polariseraient avant croisement.
- **Q4** : G_cos = G exact sur le fond [D] ; localement (α, β, λ) = (0, 0, δλ) donne α1 = α2 = 0, mais le mode d'horloge local est très supraluminique sans complétion, et la complétion réintroduit α̂ ≈ δλ (α1 = −4δλ), atténué par le lissage (pulsars insensibles pour δλ ≲ 0,1) ; la pénalité lit θ, invariant : le principe d'équivalence tient [D].
- **Q5** : rien avant la recombinaison ni pendant la croissance linéaire au sens linéaire ; mais C1 échoue au sens non linéaire (invasion, fenêtre du retournement).

## Critères
- C1 : OUI linéaire, **NON non linéaire**. C2 : OUI si Π = 0 après croisement (repose sur Q2, [C]). C3 : OUI à un facteur 3 avec parois ; NON si les groupes se polarisent au retournement. C4 : OUI avec complétion ; zéros du condensat [O]. C5 : **non acceptable** : α revient par la complétion ou par la raideur de base α_b ≥ 3,8e-7.

## Verdict
**α = 0 ne résout pas l'étape 1.** « G_cos = G exactement » et « une pénalité lue sur l'horloge protège le fond » sont incompatibles dans cette famille. La sélection de phase exige une horloge raide, α_b ≳ 4e-7, ce qui ramène à la v26 (α ∈ [3 ; 5]e-6, pénalité de coefficient λ_kh). L'auteur a accepté d'abandonner G_cos = G (18 déc.) : G_cos/G = 1 − 2α ≈ 0,99999, écart invisible pour la nucléosynthèse et le fond diffus (bornes de l'ordre du pour cent, de mémoire, à vérifier). **La voie retenue pour l'étape 1 est donc la sélection v26** : seuils de densité (naissance, coexistence, retour : 25,1 / 12,6 / 6,3 fois la densité moyenne aujourd'hui, 7,8 à grand décalage), fond stable vis-à-vis des grandes bulles pour α ≳ 7,6e-7, non-percolation pour α ≳ 3e-6.

Le croisement des courants n'est pas le mécanisme : il coïncide à peu près avec le passage du seuil de densité (virialisation), mais la protection du fond vient de la raideur de l'horloge.

## Erreurs du protocole (V)
Facteur Ω_m dans la formule de Q3(a) (les calculs E et V sont justes) ; raideur d'inclinaison oubliée dans Q2 ; λ compté deux fois dans Π ; premiers croisements à z ≳ 50 ; « zéro exact » non protecteur ; bascule de Q3(b) indépendante de Π ; cinétique locale de l'horloge venant de L_TΨ.

## Suites
1. Étape 1 : reprendre la sélection v26 avec α ≠ 0 dans l'architecture actuelle (charge soutenue, postulat 4πG) et vérifier les points restés ouverts : fenêtre [3 ; 5]e-6 (percolation contre α1 = −4α), parois (K_u), et la bascule à 1–2,5e13.
2. Vérifier les bornes cosmologiques sur G_cos/G (recherche bibliographique).
3. Étape 2 ensuite.
