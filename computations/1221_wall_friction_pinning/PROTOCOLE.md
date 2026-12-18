# 1221 — PROTOCOLE (temps limité) : l'ancrage ou le frottement des parois, comme dans un aimant

Écrit le 18 décembre 2026, avant tout calcul. Demande de l'auteur : « explore l'ancrage ou le frottement des parois, comme dans un aimant ». **Analytique d'abord ; le numérique ne sert qu'à vérifier.**

## Point de départ
- 1215–1220 (V) : la paroi d'un domaine est tirée vers l'intérieur par une force nette F > 0 au-delà de r_ex ; F ≥ 1,6–1,8 Π₀ en paroi large (R_h ≈ 480–550 kpc), 13–17 Π₀ à R_h ≈ 230–300 kpc, 55–76 Π₀ en paroi mince à r_ex (Voie lactée) ; Π₀ = 3,45e-15 J/m³. Sans frein, recul à 74–370 km/s, bosse de 5 % en 0,07–0,26 Gyr, loi d'aire (≈ 39 kpc) en 0,5–2,3 Gyr ; état final exclu par SPARC et les lentilles. L'action actuelle est hamiltonienne : aucun frottement de paroi.
- 1220 : dans une région instable (Δ_sel < −B_q), la polarisation naît sur place en moins de 1 Myr, sans front ; mais avec le coût du champ hôte, les seuils près du bord sont élevés (à 180 kpc : naissance 266 ρ̄, coexistence 135 ρ̄, retour 10 ρ̄).
- Article v26/v27 (question ouverte « paroi ») : « le frein le plus direct, une relaxation dissipative du champ d'état, demanderait un temps de 3 à 10 Gyr ».
- Analogie : dans un ferromagnétique, les parois de domaines sont freinées (amortissement de Gilbert, mobilité de paroi) et accrochées aux défauts (champ de coercition) ; elles ne bougent qu'au-delà d'un seuil de poussée.

## Questions
- **Q1 (D) — frottement.** Ajouter au champ d'état un terme dissipatif minimal (amortissement de type Rayleigh/Gilbert, taux Γ_u, ou relaxation vers l'équilibre en un temps τ_u), en restant compatible avec la causalité (vitesse ≤ c). Écrire la vitesse d'une paroi amortie sous la force F (régime sur-amorti : v = F/η_w, η_w lié à Γ_u, K_u et l'épaisseur de paroi). Quel amortissement faut-il pour que la paroi recule de moins de ~0,1 r_ex en 10 Gyr ? Le même amortissement ralentit-il la naissance locale (instabilité) et l'avancée vers l'extérieur ? Un domaine né dans un halo qui grandit atteint-il r_ex avant d'être figé ?
- **Q2 (D, Ca) — ancrage.** Accrochage de la paroi aux inhomogénéités de la charge (sous-halos, grumeaux, filaments) : fluctuations du gain de chaleur latente σ*²δρ et du coût de champ ; pression de coercition par la théorie de l'accrochage collectif ou individuel (Larkin, Labusch) ; comparer à F. Quelles inhomogénéités faudrait-il (contraste, taille, densité en nombre) ? Existent-elles dans un halo réaliste ?
- **Q3 (D) — origine.** Quelle source physique de frottement ou d'ancrage existe dans la GKR ou dans un prolongement naturel : collisions de la fraction normale sur la paroi, émission d'ondes du champ d'état, couplage à l'horloge, inertie et mémoire des liens des rotors (question ouverte « rotors dynamiques »), défauts du réseau des rotors ? Ordre de grandeur de chaque source.
- **Q4 (contrôles)** : sélection (naissance des naines, frontière des groupes), fond cosmique, hystérésis, absence de bosse, position finale de la paroi par rapport à r_ex, principe d'équivalence.

## Critères (fixés maintenant)
- C1 : frottement et ancrage requis écrits analytiquement et comparés à F (OUI/NON).
- C2 : une source physique plausible fige la paroi au-delà de r_ex pendant 10 Gyr tout en laissant naître et grandir le domaine jusqu'à cette taille (OUI/NON).
- C3 : contrôles de Q4 satisfaits (OUI/NON).
- Verdict favorable seulement si C2 et C3 sont OUI.

## V
Agent indépendant, code propre, ne lit jamais E/. Pas d'E séparé (temps limité) : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
