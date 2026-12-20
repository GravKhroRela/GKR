# 1250 — PROTOCOLE : la charge piégée comme « flux piégé » — une mémoire de l'activation qui tient la paroi ?

Écrit le 20 décembre 2026, avant tout calcul. Accord de l'auteur : « tu lances le plus probable, mais avant cela tu vas chercher si ce type de mécanisme n'est pas déjà existant dans les théories BCS ».

## Ce que la supraconductivité connaît déjà (recherche de E, à vérifier par V)
1. **État intermédiaire de Landau** (supraconducteur de type I en champ) : des domaines normaux et supraconducteurs coexistent en **équilibre** ; leur structure vient de la compétition entre l'énergie du champ magnétique, l'énergie de condensation et l'énergie d'interface. Le flux total qui doit traverser l'échantillon est imposé : les domaines normaux qui le portent ne peuvent pas disparaître.
2. **Flux piégé par refroidissement sous champ** (« field cooling ») : quand un supraconducteur devient multiplement connexe à la transition, le flux des régions normales ne peut plus s'échapper quand elles rétrécissent ; il reste piégé (mémoire du champ présent au moment de la transition). Utilisé comme mémoire (« trapped-flux memory »).
3. **Surfusion et surchauffe** (transition du premier ordre en champ, avec chaleur latente) : métastabilité et hystérésis ; la phase formée persiste au-delà de son domaine de stabilité.

## Transposition à la GKR (lecture de E, [I])
Dans la v27, chaque domaine polarisé a son **étiquette** : la charge porte un nombre conservé par domaine, N_k (U(1)^{N_ét+1}, décision de l'auteur). C'est l'analogue du **flux piégé** : un nombre fixé à la naissance du domaine, qui ne peut pas s'échapper. Si la paroi recule, la charge étiquetée reste dans le domaine (elle ne peut pas devenir charge du fond ou d'un autre domaine sans changer d'étiquette) : elle est comprimée, sa densité monte, et le gain de chaleur latente σ*²ρλ du vide actif monte avec elle. Comme σ*²ρ_nais = Π₀ par définition, la « pression » de cette charge piégée est de la bonne taille à la paroi pour toutes les masses (1249 : il faut ≈ 1 Π₀ en paroi large, pour toute masse). Le mécanisme candidat est donc une **pression de charge piégée**, l'analogue de la pression magnétique du flux piégé qui tient les domaines normaux de Landau.

Différence avec la voie C de 1240 (activité conservée) : ici, ce qui est conservé est la **charge étiquetée** (déjà dans la v27), non l'activité.

Vocabulaire : « charge temporelle » / « la charge » ; jamais « matière noire/sombre », « énergie sombre », « écrantage » ; **jamais « poser la paroi »** (position = résultat).

## Questions
0. **Vérification des précédents [références].** Confirmer en ligne (Landau 1937/1938 ; revues de l'état intermédiaire ; flux piégé par refroidissement sous champ ; surfusion/surchauffe en type I) et dire précisément ce qui est transposable (flux conservé ↔ charge étiquetée conservée ; pression magnétique ↔ ?).
1. **La charge étiquetée est-elle vraiment piégée dans la v27 ? [D]** Ce que dit l'action : la charge d'étiquette k peut-elle traverser la paroi ? Hors du domaine, que devient-elle (poussière d'étiquette k, ou conversion) ? Une paroi qui recule comprime-t-elle la charge étiquetée, ou la laisse-t-elle derrière elle ?
2. **Le bilan de paroi avec charge piégée [D, N].** Écrire le bilan de sphère stationnaire (v27 ; 1248) en imposant N_k fixé dans le domaine (contrainte globale, multiplicateur = potentiel chimique d'étiquette). La pression de la charge piégée (via σ*²ρλ, le soutien et la loi) ferme-t-elle le déficit (≥ Π₀/2 ; ≈ 1 Π₀ en paroi large ; 1248–1249) ? La position de la paroi sort-elle du calcul ? Stabilité.
3. **Tous les objets [N].** Voie lactée (410–460 kpc ; Leo I/II ; Phoenix 409 ± 23 kpc), Grand Nuage, M33, naines isolées (existence et loi), fond (non polarisable), groupes et amas. K_u dans la fenêtre de 1247 (k ∈ [0,125 ; 0,42]).
4. **Le temps.** La charge étiquetée est fixée à la naissance : que devient l'équilibre quand Π₀ ∝ H²(z) diminue ? Accrétion de charge du fond (changement d'étiquette ?) ; prédiction en z.
5. **Synthèse franche.** La pression de charge piégée tient-elle la paroi, sans constante ajoutée ? Sinon, pourquoi, et ce qui manque, chiffré.

## Critères
Statuts [D]/[N]/[C]/[Ca]/[I]/[O]/[P]/[A] ; chiffres vérifiés numériquement (réutiliser le code de 1240, 1247, 1248, 1249) ; références vérifiées en ligne sinon « de mémoire, non vérifié ». Ne rien forcer.

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité : le rapport de V tient lieu d'analyse, relu par E.
