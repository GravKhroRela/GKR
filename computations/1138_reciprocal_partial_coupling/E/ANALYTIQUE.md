# 1138 — E : analyse (statique, champ faible, symétrie sphérique, λ = 1)

Notations : q_c = 4πG|P_c| (champ propre de la charge), q_v = 4πG|P_vac|, ψ_ph(g) fantôme de la loi (g = g_b + ψ_ph(g)), 𝒰1'(ψ_ph(g)) = g.

## T1 — Charge seule source du fantôme : la loi exacte n'admet qu'un seul profil thermique (D)
- Soit une énergie U(q_c) du champ de la charge (le vide est éteint, n_vac = 0).
- Variation par rapport à la densité : P_c = −Dφ_c et Δφ_c = ρ − ρ̄ donnent un potentiel de soutien Φ_s, avec ∇Φ_s = U'(q_c) r̂. La force de soutien par unité de masse est donc U'(q_c), vers l'extérieur.
- Jeans isotrope : (1/ρ) dP/dr = −g + U'(q_c), avec g = g_b + q_c.
- Si la loi est exacte (q_c = ψ_ph(g)), alors dP/dr = ρ [U'(ψ_ph(g)) − g]. Le second membre ne dépend que de g_b(r) : P(r) est entièrement fixé.
  - Pour U = 𝒰1 (la v26), U'(ψ_ph(g)) = g, d'où P = cste = 0 : la charge est froide. Avec la cohésion, on trouve P = −2πGκρ² < 0 (note de l'auteur).
  - Pour tout autre U, il existe au plus un profil σ(r) compatible avec la loi, propre à chaque galaxie et fixé par g_b(r). Toute autre agitation déplace q_c, et la loi n'est plus exacte.
- **Théorème T1.** Quand la charge est seule source du fantôme et que son soutien dérive d'une énergie de son propre champ, la loi exacte et une charge tiède d'agitation libre s'excluent. Il faudrait un thermostat qui impose ce σ(r), et l'action n'en a pas (Liouville, 1116).

## T2 — Couplage mutuel X = P_vac + k P_c, vide libre (D)
- **Vide.** La stationnarité en P_vac (μ_vac = 0, n_vac > 0 permis) donne U'(|X|) = g, soit q_v + k q_c = ψ_ph(g).
- **Champ.** Le vide et la charge sont tous deux sources : g = g_b + q_c + q_v = g_b + ψ_ph(g) + (1 − k) q_c.
- **Soutien de la charge.** Le même calcul qu'en T1 donne k U'(|X|) = k g. Le poids net est (1 − k) g : la charge est liée, avec la gravité réduite d'un facteur (1 − k). Une sphère isotherme dans ce champ a σ² ≃ (1 − k) V²/2.
- **Un seul comptage.** Il est automatique : une seule énergie U(|X|), un seul terme croisé.

Conditions simultanées (f = q_c/ψ_ph, fraction du fantôme portée par la charge ; en régime profond ψ_ph ≈ g) :
- loi à la précision de la RAR : (1 − k) f ≤ 0,01–0,03 ;
- charge tiède liée (σ²/V² ≳ 0,1) : 1 − k ≳ 0,2 ;
- donc f ≲ 0,05–0,15. La charge ne peut porter que 5 à 15 % du fantôme ; le vide porte le reste.

Sans vide porteur (f = 1) : 1 − k ≤ 0,01–0,03, soit σ²/V² ≤ 0,005–0,015, la même borne que τ < 0,03 de la v26. **Le couplage partiel seul n'apporte rien : la tiédeur permise par la RAR est celle que la v26 tolère déjà.**

## T3 — Neutralité : le vide porteur est interdit dans un domaine borné (D)
- Hors du domaine, les rotors sont bloqués et P_vac = 0. Par la divergence, ∫_domaine n_vac dV = −∮ P_vac·dA = 0.
- Avec n_vac ≥ 0 (μ_vac), on obtient n_vac ≡ 0 : c'est la proposition de l'article. Le vide ne peut porter aucune part du fantôme, donc f = 1, et l'on retombe sur T2 sans vide.
- Modifications possibles :
  - (a) **Charge de vide négative à la paroi.** Elle demande de lever n_vac ≥ 0 sur la paroi seulement. Le domaine reste neutre vu de l'extérieur (M_b + M_c), et la loi tient à l'intérieur. Mais ce serait une couche de masse négative de M_v ≈ (1 − f) M_ph(R_paroi), soit ~10¹² M☉ pour une Voie lactée. Une signature forte en lentilles près de la paroi serait attendue. Une contrainte qui ne serait levée que sur la paroi, sans raison physique, n'est pas admissible selon la règle de l'auteur.
  - (b) **Domaine non borné.** Le fantôme de vide s'étend sans fin et la galaxie pèse M_b + M_c + M_v vu de loin. C'est incompatible avec la structure de phases de la v26 (fond cosmique non polarisable).
  - (c) **Supprimer n_vac ≥ 0 partout.** Le vide peut alors porter des charges des deux signes. Il faut vérifier la stabilité de U(|X|) et la cosmologie (A_pol c_d fixe a0 par le vide). C'est une modification de fond.

## T4 — Si le vide porte le fantôme (f ≲ 0,15) : conséquences (C, ordres de grandeur)
- **Barres.** Le fantôme de vide n'a pas d'inertie et ne freine pas. Seule la charge massive freine (densité f × celle d'un halo).
  - Avec 1119 (halo de même densité : −2,4 ± 0,3 ; charge tiède : −1,3 à −4,2), on obtient Ω̇ ≈ f × (−2,4 à −4,2) ≈ −0,1 à −0,6 km s⁻¹ kpc⁻¹ Gyr⁻¹.
  - Chiba 2021 mesure −4,5 ± 1,4 : écart de 2,8–3,1σ dans l'autre sens (barres trop peu freinées).
- **Force verticale.** C'est une propriété de la loi (fantôme dans le plan), donc inchangée (82–100 contre 68 ± 4).
- **Lentilles.**
  - Option (a) : coquille négative à la paroi, puis Newton avec M_b + M_c au-delà. Le profil de lentille chute brutalement à la paroi.
  - Option (b) : loi jusqu'à l'infini.
- **Cœurs d'amas.** Inchangés (phase non polarisable).

## Conclusion E
- **C1 OUI** (T1 démontré).
- **C2 NON sans vide porteur.** Le couplage partiel ne permet qu'une tiédeur σ²/V² ≲ 0,01, déjà permise.
- **C3 NON en l'état.** Le vide porteur est interdit par n_vac ≥ 0 dans un domaine borné. Les modifications (a), (b) et (c) sont de fond, et (a) est suspecte au regard de la règle des phases.
- **C4.** Avec le vide porteur, les barres sont trop peu freinées (≈ 3σ face à Chiba), la force verticale est inchangée et la signature de lentille à la paroi est forte.
- **L'image de l'inductance mutuelle est juste pour la réciprocité.** Mais un couplage k < 1 ne libère la charge que si quelqu'un d'autre porte le fantôme, et dans un domaine borné ce « quelqu'un » ne peut pas exister.
