# 1100 — Rapport du vérificateur V (calcul indépendant)

Rien lu dans E/. Code : `V/v1100_core.py` (fonctions), `V/v1100_checks_q1.py` (contrôles, Q1), `V/v1100_q2q4.py` (Q2–Q4, balayage), `V/v1100_extra.py` (co-mouvement, baryons seuls) ; sorties `V/sortie_q1.txt`, `V/sortie_q2q4.txt`, `V/sortie_extra.txt` (python3 -I, numpy/scipy).
Données : `dsph_847.csv` (M* = 10^logMs × Υ_V/2, étoiles en Plummer a = rh_sph, r_1/2 = 4a/3, σ_pred = (g_int r_1/2/3)^½). Hôte : M_b,MW ponctuelle à d_GC, charge de l'hôte à la loi, p_h = 𝒱'⁻¹(g_b,h). a0 = 1,132e-10 m/s² = 3493 (km/s)²/kpc.
Contrôles : 𝒰1'(p) − p = 𝒱'(p) à 1e-7 près (p/a0 = 0,01–0,9) ; g_b + 𝒱'⁻¹(g_b) reproduit la forme paramétrique eq:loi (B = 6a0) à 1e-7 près ; la solution de Fourier de Q2 redonne exactement le champ newtonien de Plummer pour ν = 1 (contrôle `sortie_q2q4.txt`).

## Q1 — Force sur la charge du satellite, rétention

**Force.** eq:gp : potentiel m[c²Φ_T − Λ_ρ̄ − …], Δ_hΛ_ρ̄ = −D·S. Donc Λ = −Δ⁻¹∇·S et la force par unité de masse est
f = g − 𝓛[S], 𝓛 = ∇Δ⁻¹∇· (projection longitudinale) ; seule la partie longitudinale de S agit.
Avec X = P_c, p = 4πG P_c = champ propre de la charge (vecteur), λ = 1 : S = 𝒰1'(|p|)p̂ − κΔp, g = g_b + p. Comme 𝒰1'(p) = p + 𝒱'(p) et p est longitudinal :
**f = g_b − 𝓛[𝒱'(|p|)p̂] + κΔp** : l'autogravité de la charge disparaît exactement.

**Linéarisation autour de l'hôte** (p = p_h ẑ + δp, δp = −∇ψ ; l'équilibre de l'hôte annule son champ uniforme) :
f = g_b,s − 𝓛[A δp] + κΔδp, A = ν∥ ẑẑ + ν⊥(I − ẑẑ), ν∥ = 𝒱''(p_h), ν⊥ = 𝒱'(p_h)/p_h.
- **Équilibre** (f = 0) : ν∥ ∂_z²ψ + ν⊥ ∇⊥²ψ − κΔ²ψ = 4πG ρ_b,s (Poisson anisotrope avec cohésion ; la charge du satellite est Δψ/4πG). Non linéaire : 𝓛[𝒱'(|p_h + δp|)p̂] − κΔδp = g_b,h + g_b,s.
- Valeurs à d_GC (M_MW = 6e10) : p_h/a0 = 0,03 (Leo I) à 0,11 (UMi) ; ν∥ = 0,07–0,26, ν⊥ = 0,03–0,13 (`sortie_q1.txt`).
- **Le champ uniforme de l'hôte n'exerce aucune force nette sur la charge du satellite** (il est compensé par le soutien ; la force propre ∫ρ_s 𝓛[Aδp] est nulle, intégrande impair en k), alors qu'il accélère les étoiles de g_h = g_b,h + p_h. C'est la lecture de 1099, confirmée par les équations.
- Pour un uniforme de fond ρ0, la même équation donne ∂_t²δρ = −4πGρ0 ν δρ : oscillateurs locaux sans propagation, comme l'annexe F (« Satellites et réponse de l'hôte ») ; cohérent avec ω² = 4πGρ0(𝒰1'' − 1) de l'article.

**Sort d'un excès de charge héritée.** Au-delà de l'équilibre, l'excès ne sent plus son autogravité mais une répulsion ν·g_propre (le terme 𝒱') : il est **expulsé** (explosion de type coulombien), pas retenu. Modèle de coquilles lagrangiennes (halo hérité isotherme à cœur r_c = r_1/2/2, normalisé à la masse de Wolf ; soutien moyenné sur l'orientation, hôte inclus ; κ = 0, la cohésion ne ferait qu'ajouter une pression) :

| | Dra | UMi | Car | Sex | Leo I | Leo II | Scl | For |
|---|---|---|---|---|---|---|---|---|
| M_c(<r_1/2) hérité (1e6 M☉) | 16,1 | 18,0 | 9,5 | 27,9 | 13,7 | 7,2 | 15,8 | 75 |
| M_c d'équilibre (%) | 12 | 10 | 45 | 7 | 124 | 53 | 56 | 140 |
| t_½ de l'expulsion (Myr) | 20 | 35 | 60 | 100 | — | 20 | 25 | — |

t ≈ (4πGρ_c ν_eff)^-½ = 13–75 Myr (ν_eff = 0,14–0,43). L'action ne dissipe pas : la charge expulsée oscille et rejoint la mer de l'hôte ; avec les collisions, elle s'y thermalise. Seuls Leo I et Fornax n'ont pas d'excès (leur équilibre dépasse déjà le σ observé).

**Co-mouvement (plus grave).** Même la charge d'équilibre doit être accélérée sur l'orbite ; seule g_b,s la rappelle. Max g_b,s / g_h (`sortie_extra.txt`) : 0,010 (Sex) – 0,62 (For) à d_GC, sauf Leo I 2,46 ; au péricentre 0,009–0,41 pour les huit. Étoiles et charge se séparent de r_1/2 en 37–147 Myr à d_GC (`sortie_q1.txt`). Si elles restaient liées, le système ne recevrait de l'hôte que la fraction M*(<r_1/2)/M(<r_1/2) = 0,01–0,25 de g_h (masse de Wolf) : il ne suivrait pas une orbite liée. Un satellite en mouvement ne garde donc que ses étoiles. La mer de l'hôte qui le traverse n'y répond qu'à (ωr/V)² ≪ 1. **Les étoiles restent alors newtoniennes : σ = 0,8–5,5 km/s (Υ_V = 2), 0,9–6,8 (Υ_V = 3), contre 6,6–12,1 observés : 0/8.**
Réserve : le bilan d'impulsion de l'Étage II (où va la réaction du soutien) n'est pas écrit dans l'article (annexe G, \st{O}) ; X = P_c suppose P_vac = 0. Une P_vac transverse ne changerait que la partie transverse de S, sans effet sur f.

**Verdict Q1 : NON (excès expulsé en 20–100 Myr ; charge non entraînée sur l'orbite).**

## Q2 — Champ interne de la charge d'équilibre (satellite au repos, cas le plus favorable)
Trois méthodes, Υ_V = 2, M_MW = 6e10 (`sortie_q2q4.txt`) :
- M1 = « EFE 1D » du protocole (moyenne aligné/perpendiculaire ; raideur κ/r_1/2²) ;
- M2 = Poisson anisotrope linéaire avec κk⁴, résolu en Fourier pour Plummer, composante radiale moyennée sur la sphère r_1/2 (non local, inclut 𝓛). Valable si δp ≪ p_h : vrai pour Dra, UMi, Sex (δp/p_h = 0,07–0,40), limite pour Car (0,71), faux pour Leo I, Leo II, Scl et For (1,8–45) ;
- M3 = EFE vectoriel non linéaire local, 𝒱'(|P|)P̂ = g_b,h ẑ + g_b,s r̂, moyenné sur l'orientation (κ = 0). Il rejoint M2 à 3 % là où M2 vaut, et le cas isolé quand l'hôte est faible. **C'est la méthode retenue par V.**

σ_pred (km/s), κ = 0 :

| | Dra | UMi | Car | Sex | Leo I | Leo II | Scl | For |
|---|---|---|---|---|---|---|---|---|
| σ_obs | 9,55 | 8,86 | 6,60 | 7,90 | 9,29 | 7,53 | 9,20 | 12,10 |
| M1 | 2,44 | 2,00 | 3,19 | 1,43 | 9,54 | 4,93 | 5,60 | 12,01 |
| M2 | 3,72 | 3,09 | 4,86 | 2,28 | (23,2) | (8,9) | (8,4) | (20,6) |
| M3 | 3,82 | 3,17 | 4,94 | 2,34 | 10,11 | 5,72 | 7,60 | 14,19 |
| isolé (eq:coh) | 4,88 | 4,85 | 5,57 | 4,64 | 10,11 | 5,73 | 7,74 | 14,21 |

**Avec κ = 0,1 kpc²**, la cohésion aplatit la charge sur ℓ_c ≈ (κa0/2q)^½ ≈ 0,8 kpc ≫ r_1/2 : σ_pred tombe à 1,1–2,3 km/s (Dra, UMi, Car, Sex, Leo II), 3,4–3,8 (Scl), 5,7–6,3 (Leo I), 10,4–10,8 (For), aussi bien avec M1 qu'avec M2 ou eq:coh isolée.

## Q3 — Comparaison (d_GC actuelle)
- Polarisable avec hôte, κ = 0 : Dra, UMi, Sex à −0,4 à −0,5 dex (M3) ; Car −0,13 ; Scl −0,08 ; Leo II −0,12 ; Leo I +0,04 ; For +0,07.
- Isolé : Dra, UMi, Sex encore à −0,2 à −0,3 dex.
- Non polarisable (newtonien + NFW hérité, Dutton–Macciò) : M200 = 1e9–3e9 M☉ donne 7,7–13 km/s pour tous (Car et Sex demandent ≲ 1e9). Compatible, mais M200 est libre par objet : ce n'est pas une prédiction au niveau de 0,1 dex.

## Q4 — Balayage global (Υ_V 1–3, 9 valeurs ; M_MW 5, 6, 7e10 ; κ = 0 ; 0,05 ; 0,1)
Meilleur jeu (nombre de passages, puis rms), critère |Δlog σ| ≤ max(0,1 ; 2 erreurs) :
- M1 (protocole) : Υ = 3, M_MW = 5e10, κ = 0 → **2/8** (Leo I, For).
- M2 (linéaire) : Υ = 2,25, 6e10, κ = 0 → 3/8 (Car, Leo II, Scl ; hors validité pour Leo II et Scl).
- **M3 (retenue) : Υ = 2,5, M_MW = 5e10, κ = 0 → 5/8** (Car, Leo I, Leo II, Scl, For ; Fornax à +0,096 pour une tolérance de 0,10). Dra, UMi et Sex manquent toujours de −0,33 à −0,46 dex.
- Isolé (eq:coh) : Υ = 2,5, κ = 0 → 5/8 (mêmes objets).
- κ = 0 est toujours le meilleur ; κ > 0 ne fait que baisser σ_pred. M_MW ne joue qu'à quelques centièmes de dex.
- m n'intervient pas : la longueur de Jeans quantique vaut 0,07 kpc à 2e-20 eV et ~1e-10 kpc dans la fenêtre des collisions (≥ 4e-3 eV), toujours ≪ r_1/2 (`sortie_q1.txt`).
- Avec la dynamique de Q1 (charge non entraînée), toutes les méthodes donnent **0/8**.

## Q5 — Paramètres qui pourraient changer la conclusion
- Υ_V : il faudrait Υ_V ≈ 13 (Dra), 17 (UMi), 24 (Sex) avec hôte (M2), 16–24 en isolé, hors de la plage 1–3 des populations stellaires : ce serait de la masse cachée.
- κ : il ne peut que nuire. κ = 0 coûte à l'article son gain sur SPARC (Δχ² ≈ 1 500–1 850, cœurs des naines).
- a0 : fixé par la cosmologie. M_MW : effet négligeable. λ4 : κ_eq ≤ 2e-9 kpc², sans effet. m : sans effet. Lissage de P_c : il ne touche que les collisions.
- Phase des sphéroïdes : en phase non polarisable, Q3 passe avec un halo hérité. Mais la sélection donne la phase polarisable avec une marge ≳ 50 (annexe D). Il faudrait déplacer σ* ou la pénalité (α) d'un facteur ~50, ce qui casse la bascule groupes/galaxies (σ* = 235–260 km/s) et la stabilité du fond (α ∈ [3, 6]e-6).
- La cause de l'échec est structurelle : le soutien compense l'attraction de l'hôte sur toute charge (principe d'équivalence de la charge). Le changer demanderait de lire les vitesses (front au-dessus de c selon l'article), un couplage à g_T (compte double, exclu), ou un poids η ≠ 1 (exclu par SPARC à 1–3 %). **Aucun paramètre admis ne change la conclusion.**

## Verdict
- Équilibre statique, meilleur jeu global (Υ_V = 2,5, κ = 0, M_MW = 5e10), méthode de V (M3) : 5/8, soit PARTIEL. Méthode du protocole (M1) : 2/8, soit NON. Dra, UMi et Sex échouent toujours de 0,3–0,5 dex.
- Dynamique de l'article (Q1) : l'excès hérité est expulsé en 20–100 Myr, et même la charge d'équilibre n'est pas entraînée sur l'orbite (max g_b,s/g_h ≤ 0,41 au péricentre pour les huit) : étoiles newtoniennes seules, 0/8.
- **Verdict : NON.**
