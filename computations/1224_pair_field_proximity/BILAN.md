# 1224 — BILAN : un champ de paires (effet de proximité) pour tenir la paroi ?

19 décembre 2026. Dossier à temps limité : V seul (V/V_1224.md, scripts et sorties dans V/), relu par E. Analytique d'abord, avec contrôles numériques. Complément demandé par E en cours de route (après la remarque de l'auteur sur les naines) : naine isolée et satellite dans le domaine de l'hôte.

## Verdict : NON (C1 OUI, C2 NON, C3 NON, C4 NON)

## Résultats
- **Interdiction structurelle [D].** L'action ne lit u qu'à travers λ, y compris le terme K_u u′²/2, qui est la métrique de Fisher–Rao d'une variable de Bernoulli de probabilité λ. Le passage u → −u (et u → 2 − u) est donc une redondance de paramétrage, une jauge discrète par étiquette. L'amplitude de paire A = sin(πu)/2 est impaire sous cette redondance : **aucun terme de l'action existante ne peut la produire.** C'est la forme forte du théorème des pôles de 1223.
- **Les quatre candidats.**
  - P1 (condensat de charge) : Re(Ψ*Φ) violerait la conservation du nombre de bosons de Ψ, et sa moyenne est nulle avec la phase verrouillée sur l'horloge.
  - P2 (horloge) : elle n'entre que par λ_tot (1218).
  - P3 (couplage Josephson entre domaines) : nul, car le milieu a A = 0 et un seul λ_k est non nul en chaque point.
  - P4 (appariement auto-cohérent) : le seul terme bilinéaire en A est +A²q²/8πG, **répulsif**. Le « −g|A|² » de BCS existe donc dans la GKR, mais avec le mauvais signe.
- **Même posé, un champ de paires ne pousse que par sa pente [D, N].** L'identité de 1216 étendue donne ΔF = −∫h′|A| dr ; un champ uniforme n'exerce aucune pression.
  - Tous les champs issus de la GKR tirent vers l'intérieur ou ne font rien.
  - Un anneau posé à la main voit sa poussée saturer vers 0,5 Π₀ : il fige λ ≈ ½ (l'analogue de u = v en BCS), au lieu d'étendre le domaine. F reste ≥ 2,4 Π₀, et le cœur λ = 1 ne dépasse pas r_ex.
  - Le signe qui pousserait (un coût de paire décroissant vers l'extérieur, donc une anti-proximité) supprime la naissance des domaines.
- **Naines [D, N].**
  - (a) Naine isolée : un champ de proximité y est négligeable (λ ≲ 1e-12). Mais un champ sourcé par la charge supprime le seuil de Hardy et casse le tri.
  - (b) Satellite dans le domaine de la Voie lactée : il reste non polarisé, avec λ_s < 2e-3 par les règles d'étiquetage, et ≤ 3e-9 par la barrière de gradient.
- **Autres contrôles.**
  - Postulat 4πG intact.
  - Un terme en A² ne déplace pas la coexistence, mais il casse le triplet 1 : 2 : 4.
  - Principe d'équivalence : violé si h est tiré de l'horloge par le lapse.
  - Un noyau non local doit passer par un champ médiateur.

## Pépites
1. **Interdiction par la redondance [D].** L'ingrédient de paroi n'est pas seulement absent de l'action ; il y est interdit sans degré de liberté nouveau.
2. **K_u est une métrique de Fisher–Rao [D].** C'est celle d'une variable de Bernoulli de probabilité λ. Avec 1222 (Fubini–Study à azimut figé), la raideur du champ d'état est la métrique naturelle de l'information sur λ.
3. **L'énergie de sélection contient le terme de paires de BCS, mais répulsif [D, N] :** E = Π − λσ*²ρ + λ𝒰1/4πG + A²q²/8πG.
4. **« Ce qui épargne l'intérieur annule la poussée » [D].** Un champ ne pousse une paroi que par la différence entre ses effets sur les deux phases, et elle est nulle pour un terme en |A|.
5. **La proximité est inversée dans la GKR [D].** Le domaine pleinement polarisé n'a pas d'amplitude de paire ; seule la paroi en porte. L'effet de proximité au sens de Ginzburg–Landau est déjà la queue de paroi, de longueur ℓ_A (1220).
6. **Toute fonction σ*²ρ g(λ) de la charge étiquetée s'élimine du bilan de paroi [D].**

## Erreurs du protocole
- La prémisse de la proximité était inversée : le domaine n'a pas d'amplitude de paire.
- Q2 comparait l'amplitude du champ au déficit, alors que seule sa pente agit.
- P1 viole la conservation du nombre de bosons de Ψ.
- P2 était déjà réglé par 1218.
- Facteur ½ dans la remarque (2) d'E : la dérivée vaut πh/2.

## Conséquences
- **Avec 1215–1224, le constat devient un théorème de structure :** dans l'action actuelle, aucun terme ne peut tenir la paroi au-delà de r_ex. La raison est démontrée : l'action ne voit u qu'à travers λ, et toute poussée doit venir d'un terme impair en A, que cette redondance interdit.
- **Ce qu'il faudrait ajouter :** un degré de liberté nouveau. Ce serait un azimut physique du pseudo-spin, avec un champ transverse, c'est-à-dire une bascule cohérente « bloqué ↔ libre » des rotors. Il faudrait en plus un profil de h en anneau hors du domaine, qu'aucune source connue ne produit. C'est un changement d'architecture, à décider par l'auteur.
- Recommandation d'E : écrire la v27 avec la paroi comme question ouverte n° 1, en y portant cette forme exacte du problème.

Limites : symétrie sphérique, régime statique ; relaxation ancrée en r_ex (choix favorable) ; la saturation vers 0,5 Π₀ est numérique (anneaux en tanh) ; la physique de la proximité est citée de mémoire.
