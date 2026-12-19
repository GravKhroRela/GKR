# 1225 — BILAN : le terme croisé. Le signe du terme d'appariement est-il juste ?

19 décembre 2026. Dossier à temps limité : V seul (V/V_1225.md, scripts et sorties dans V/), relu par E. Analytique d'abord, avec contrôles numériques.

## Verdict : PAS DE DÉFAUT (C1 OUI, C2 OUI, C3 sans objet)

Le terme +λ(1−λ)q²/8πG est confirmé : il est bien répulsif, et il découle de l'action.

## Résultats [D, N]
- **Origine dans l'action.**
  - La métrique donne −|g_b + q|²/8πG : elle lit toute la masse, avec tous les termes croisés.
  - Les rotors donnent 𝒰_λ(X) = λR(X/λ) − X²/2, avec R = 𝒰₁ + p²/2. Cette forme est vérifiée par trois voies à 1e-9 près, dont l'identité 𝒰_λ(λq) = λ𝒰₁(q) + λ(1−λ)q²/2.
  - L'énergie obtenue redonne exactement celle de 1216 (à 8e-16 près). À charge donnée, la gravité ne dépend pas de λ : tout le terme de paires vient du terme −X²/2 des rotors.
- **Le terme croisé n'est pas absent : il est compté par la gravité et compensé par le soutien.**
  - En partageant fictivement une même étiquette en S = λq et D = (1−λ)q, la gravité donne −S·D et les rotors +S·D : le net est nul.
  - Il reste −|q − X|²/2 = −(1−λ)²q²/2.
  - Le soutien n'est pas une masse retirée : c'est un champ, la polarisation X, retranché du champ propre de la charge. Retrancher un champ supprime à la fois son carré et son produit croisé avec le reste.
  - À activité λ, toute la charge de l'étiquette reçoit le même soutien linéaire par unité de masse, λ(2−λ)q.
- **Énergie, forces et métrique sont distinctes.** La charge soutenue ne sent que (1−λ)²q_k de son propre champ. La poussière d'une autre étiquette et les baryons sentent la gravité complète (coefficient −1, vérifié en champ fini et sur une tranche 1D). La métrique lit toujours ρ_b + ρ_c.
- **Contrôles.** Le principe d'équivalence, l'action–réaction entre populations (somme nulle à 2e-18 près), la conservation et le comptage unique sont tous vérifiés. Dans le domaine de l'hôte, la poussière d'un satellite sent la gravité complète.
- **Pour mémoire, si l'on inversait le signe :**
  - la coexistence, les groupes, le fond et la loi intérieure seraient inchangés ;
  - l'hystérésis se fermerait vers q = 0,013 a₀, et la transition deviendrait continue dans tous les halos galactiques ;
  - les naines ne bougeraient que de 0,4 à 1,5 % ;
  - le déficit de paroi resterait dominé par K_u et Π.

## Réponse à la question de l'auteur (pépite 3)
À fraction soutenue égale, une **activité partielle** (tous les grains de la charge à moitié soutenus) et un **mélange de deux étiquettes** (une moitié soutenue, l'autre pas) diffèrent exactement du terme croisé 2λ(1−λ)q²/8πG. Le terme de paires est répulsif dans le premier cas et attractif dans le second. Le signe répulsif est donc la signature d'un soutien par activité, et non par appartenance : ce n'est pas un défaut, c'est un choix de construction cohérent.

## Pépites
1. **Structure diélectrique [D, N].** Pour P_v = 0, e = −|q − X|²/8πG + λ𝒱(q)/4πG − g_b·q/4πG : le champ libre moins la polarisation.
2. **Un seul nombre [D].** λ(2−λ) = 1 − (1−λ)² est à la fois la raideur linéaire du soutien et le δ de 1200. Le terme de paires ne dépend d'aucun détail des rotors. Lire (1−λ)² comme le produit des fractions non soutenues des deux partenaires d'une paire est une interprétation [I].
3. **Activité contre appartenance [D, N]** (ci-dessus).
4. **Domaine du triplet [D].** Le terme de paires s'annule aux pôles : la coexistence et la frontière des groupes ne dépendent pas de son signe. Mais le triplet 1 : ½ : ¼ et la moyenne géométrique ne valent qu'à champ propre nul (q = 0), ce qui est le cas du fond. L'énoncé ajouté à la v27 doit le préciser (fait le 19 déc.).
5. V_∞ néglige le coût de la charge (+0,2 %), ce qui est négligeable.

## Erreurs du protocole
1. Le terme croisé n'est pas « absent » : la forme −[λ + (1−λ)²] n'est qu'un regroupement.
2. La formule de L2 est celle d'un mélange de deux étiquettes, que l'action ne peut pas produire comme fonction de λ.
3. λ(1−λ) est une variance ; la métrique de Fisher–Rao en est l'inverse. Le texte de la v27, qui écrit la métrique sous la forme (∂λ)²/(λ(1−λ)), est correct.
4. Dans L1, l'activité ne partage pas la masse : toute la charge de l'étiquette reçoit le même soutien.

## Point nouveau, hors question [D, C, O]
L_sel = λ_tot ρ σ*² lit toute la charge, poussière comprise. Quand un satellite traverse la paroi de l'hôte, sa charge reçoit une force non gravitationnelle σ*²∇λ, et ses étoiles non.
- Ordre de grandeur (profil plan, ℓ = 111 kpc) : ~1,1e2 (km/s)²/kpc, soit environ sept fois la gravité de l'hôte à 500 kpc, et autant que la gravité interne d'une naine de 15 à 20 km/s vers 2 à 3 kpc.
- La charge et les étoiles d'un satellite pourraient donc se décaler à la traversée.
- C'est à examiner dans un dossier dédié : décalage, tenue des satellites, et lien avec la règle d'étiquetage (une poussière d'une autre étiquette devrait-elle lire λ de l'hôte ?).

## Conséquences
- Le modèle est cohérent sur ce point ; aucune correction de l'action.
- Justifications à écrire (la v27 ne les donne pas) : l'annulation de S·D pour λ < 1, la forme −|q − X|², et la distinction entre activité et appartenance.
- v27 : précision « à champ propre nul » ajoutée à l'énoncé du triplet (correction d'un ajout de Claude).
