# 1144 — E : vérifications courtes

## C. SPARC — COHÉRENT, avec une mise à jour
- Avec l'inventaire de Kravtsov ×1 (paroi à 12,55 ρ̄), la charge du domaine couvre la masse fantôme au dernier point mesuré pour **175/175** galaxies (e1144_sparc.py). Médiane de r_ex/R_last : 10,8, et jamais r_ex < R_last. L'article dit 169/175 (calcul plus ancien) : on écrit plutôt « toutes (175/175) avec l'inventaire de Kravtsov ».
- Les statistiques de la RAR ne dépendent que de la loi, inchangée depuis la v21. La loi de champ (1121) donne le même χ². Elles restent valables.

## D. Champ faible — COHÉRENT
- **α1 = −4α** : −1,2e-5 à −2,4e-5 pour α ∈ [3, 6]e-6. La borne de Shao & Wex 2012 (PSR J1738+0333) donne α̂1 = −0,4 (+3,7/−3,1) e-5 à 95 %, soit −3,5e-5 < α̂1 < 3,3e-5 : c'est compatible. Cette référence est à ajouter ou à vérifier dans le tableau de la fenêtre de α.
- **Système solaire.** Densité locale de charge prédite : ~0,01–0,03 M☉/pc³ (halo de la loi et couche du disque, 1113). Les éphémérides planétaires bornent une matière sombre diffuse à ~10²–10³ M☉/pc³ : marge de 4 ordres de grandeur. Le Soleil traverse la charge au repos à ~230 km/s, et la réponse d'un système plus petit que 0,5 pc est d'au plus 1e-7 (lissage et oscillateurs) : la dynamique est newtonienne. Le « double filtrage » de la v0.6x est remplacé par le lissage ℓ_Ψ et la réponse des oscillateurs (paragraphe de l'annexe F) ; rien à changer.
- **Binaires larges.** La théorie prédit une réponse newtonienne. Les observations sont débattues : Banik et al. 2024 et Cookson et al. 2026 ne trouvent aucun excès, Chae et Hernandez et al. trouvent un excès de ~20 %. À écrire tel quel : la prédiction est newtonienne, compatible avec les premiers, en contradiction avec les seconds.

## E. Fenêtre de α — COHÉRENT
- u et K_u propres aux domaines ajoutent un coût de gradient positif à toute bulle polarisable. La stabilité du fond (α ≳ 7,6e-7) n'est que renforcée.
- La non-percolation porte sur la densité des filaments. Le seuil V_∞ ≈ 16,5 km/s rend les structures diffuses de faible vitesse encore moins polarisables. La borne inférieure tirée de 1065 reste suffisante.

## F. Fenêtre de m — À CORRIGER dans le texte
| Borne | Valeur | Origine |
|---|---|---|
| Thermalisation par contact (naine) | mc² ≳ 4e-3 eV | 1096 |
| Cœur collisionnel pour l'évaporation | ≳ 6e-3 eV | 1111 |
| Fuite de la chaleur en moins que l'âge | ≲ 1,2e-2 eV | 1111 |
| Poussée de la chaleur injectée par les baryons | fenêtre presque fermée vers 6e-3 eV | 1117 |
| Le condensat porte la loi aux rayons des lentilles | ≲ 3,4–4,5 eV | 1136 |
| Construction (charge condensée) | ≲ 1,8 eV | annexe D |

- **Fenêtre retenue : mc² ≈ 6e-3 – 1,2e-2 eV** (à un facteur ~1,3 près), sous tension avec 1117.
- Le résumé (« condensation pour mc² ≳ 4e-3 eV ») est à corriger en « ≈ 6×10⁻³–1,2×10⁻² eV ». La phrase sur 10–300 eV est déjà requalifiée par 1136.

## G. Affleck–Dine — INCOHÉRENT avec la fenêtre de m (point de fond)
- **Loi d'échelle**, avec l'opérateur |Ψ|¹⁰/M⁶ et le terme A en Ψ⁶, oscillation en domination de rayonnement :
  - φ_osc ~ (m M³)^{1/4} ;
  - n_c ~ ε m φ_osc² = ε m^{3/2} M^{3/2} ;
  - s ~ (m M_P)^{3/2} ;
  - d'où **n_c/s ~ ε (M/M_P)^{3/2}, indépendant de m**.
- L'abondance exige n_c/s ≃ 0,44 (1 eV/mc²).
  - À 1 eV, avec ε = 0,1–0,3 : M ≈ 1,3–2,7 M_P. C'est le « M_UV voisin de la masse de Planck réduite » de l'annexe.
  - **À mc² ≈ 1e-2 eV** : n_c/s ≈ 44, donc M ≈ (44/ε)^{2/3} M_P ≈ 28–58 M_P, très au-delà de la masse de Planck.
- Les autres opérateurs font pire ou à peine mieux : M ∝ m^{−3/2} pour n = 4, M ∝ m^{−1/2} pour n = 8, soit ~10 M_P.
- **Conclusion.** Sous sa forme actuelle, le secteur primordial ne produit l'abondance que pour mc² ~ eV, hors de la fenêtre de convergence. Il faut le signaler (Ca → question ouverte) : soit une autre production hors équilibre, soit une dilution différente (domination par l'inflaton, réchauffement tardif) qui changerait la loi d'échelle.
