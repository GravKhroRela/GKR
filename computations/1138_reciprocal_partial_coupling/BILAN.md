# Bilan 1138 — Action réciproque à couplage partiel (« inductance mutuelle »)

11 déc. 2026. Le protocole a été écrit avant toute analyse. Le dossier est entièrement analytique (contrôles numériques légers). E : E/ANALYTIQUE.md. V : V/RAPPORT_V.md (scripts v_*.py). V n'a pas lu E.

## Verdicts (E = V)
- **C1 OUI (théorème).** Quand la charge est seule source du fantôme et que son soutien dérive d'une énergie U(q) :
  - la loi est l'équilibre froid pour toute distribution de baryons si et seulement si U' = 𝒰1'. La pression est alors nulle (−2πGκρ² avec la cohésion) : la charge est froide ;
  - pour tout autre U, la loi exacte ne tient que pour un seul profil σ(r), fixé galaxie par galaxie par g_b(r), et à ~1 % près (V : un σ² constant donne un écart de 5 à 30 %).
- **C2 NON.** Avec un couplage mutuel X = P_vac + k P_c et un vide libre :
  - la loi devient g = g_b + ψ_ph(g) + (1 − k) q_c, et le poids de la charge vaut (1 − k) g : l'écart à la loi et la tiédeur portent le même facteur ;
  - RAR à 1–3 % : σ²/V² ≲ 0,002–0,015. C'est la tiédeur que la v26 tolère déjà ; il en faudrait ≳ 0,1 ;
  - V, forme réciproque générale : la loi exacte pour tout contenu de charge impose 𝒰1(P_vac + P_c) + F(q), donc k = 1. Un couplage passif (≤ 1) ne lie pas la charge ; au-delà, la charge ne sent plus les baryons, ce qui violerait le principe d'équivalence.
- **C3 NON.** La proposition « n_vac ≡ 0 dans un domaine borné » tient : un vide porteur est interdit. Les modifications possibles sont toutes de fond :
  - (a) charge de vide négative à la paroi : coquille de masse négative, lentilles qui chutent d'un facteur ~30 au-delà de la paroi, et règle « une seule phase » suspecte ;
  - (b) domaine non borné ;
  - (c) suppression de n_vac ≥ 0.
- **C4 sans objet.** Ordres de grandeur pour départager les options :
  - vide porteur : barres presque pas freinées (Ω̇ ≈ 0 contre −4,5 ± 1,4, ~3σ) ;
  - option X = k P_c avec k ≈ 0,89 (V) : barres freinées de −1,5 à −5, force verticale 62–67 contre 68 ± 4. Mais la loi n'y tient que par un σ(r) réglé ; il n'y a plus d'équilibre froid, plus de convexité, et Tully–Fisher ne découle plus de l'action.

## Lecture
- L'image de l'inductance mutuelle est juste pour la réciprocité et le comptage unique. Mais un couplage k < 1 ne libère la charge que si quelqu'un d'autre porte le fantôme, et dans un domaine borné le vide ne le peut pas.
- La charge tiède qui résoudrait barres, force verticale et cœurs revient toujours au même portrait-robot (1116) : la statique de la loi, une dynamique tiède et un thermostat qui fixe σ(r). Aucune action réciproque statique ne le fournit.
- Décisions qui reviendraient à l'auteur, si l'on voulait aller plus loin :
  - un thermostat physique (une dynamique dissipative des rotors ou de la paroi, comme le suggère sa note) ;
  - ou une modification de fond de la neutralité du vide.
