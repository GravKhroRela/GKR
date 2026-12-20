# 1249 — PROTOCOLE : le gain de condensation des rotors actifs (l'« air dans le ballon »)

Écrit le 20 décembre 2026, avant tout calcul. Accord de l'auteur (« va y »). Question de l'auteur : « que faudrait-il dans les rotors pour résoudre le problème [de la paroi] ? ». Diagnostic de E (à vérifier, non à croire) : la paroi ne tient pas parce que le vide actif n'a pas d'**énergie de condensation** : la loi place les rotors exactement au point critique (λ = 1, 𝓕''(0) = 1 − λ = 0, postulat U''_pol(0) = 4πG), où l'énergie de condensation est nulle (reste le terme cubique). Analogue BCS : l'interface normal/supraconducteur tient par H_c²/8π. 1248 : K_u n'entre que comme tension ; plancher Π₀/2 indépendant de K_u ; déficit 0,87–0,95 Π₀ (paroi large, Voie lactée, k = 0,3), 1,6–1,8 Π₀ (k = 1). Vocabulaire : « charge temporelle » / « la charge » ; jamais « matière noire/sombre », « énergie sombre », « écrantage » ; **jamais « poser la paroi »** (position = résultat du calcul).

## Partie A — ce que les données exigent d'un gain de volume g du vide actif
On ajoute à l'énergie du vide actif un gain −g (par unité de volume, g ≥ 0), fonction du champ de soutien q (et/ou de la densité), à déterminer.
1. **Bornes [D, N].** (a) Fond cosmique non polarisable : écrire l'inégalité exacte (avec chaleur latente au fond, Π(λ) = Π₀λ/(1+λ)) ; E estime g(0) ≲ 0,45 Π₀ (1240 donnait 0,46). (b) Paroi stationnaire : g requis à la paroi pour annuler le déficit (Voie lactée, k = 0,3 et k = 1 ; paroi fine et large ; Grand Nuage, M33, naines isolées). Un g uniforme est-il exclu ? Quelle croissance minimale de g(q) entre q = 0 et q_paroi ?
2. **Forme minimale et position de la paroi.** Pour des familles simples (g = γ q²/8πG ; g = γ q²/8πG · f(q/q_*) qui s'éteint en champ fort ; g ∝ |q|^n), trouver le domaine de paramètres qui tient la paroi **comme résultat** (sphère stationnaire, équation locale satisfaite), et la position de paroi obtenue pour la Voie lactée, comparée aux 410–460 kpc (Leo I/II, Phoenix à 409 ± 23 kpc).
3. **Prix observationnel [C].** Un gain ∝ q² équivaut à un léger dépassement du point critique en champ faible (ε_G < 0 effectif). Chiffrer l'effet sur : la loi en champ faible (courbes SPARC, tolérance |ε_G| ≲ 0,05–0,1), les lentilles faibles KiDS (100–300 kpc ; Brouwer et al. 2021), le Système solaire (champ fort : doit être nul), le fond et la croissance des structures, Tully–Fisher. Vérifier en ligne les données utilisées.

## Partie B — les rotors peuvent-ils fournir ce gain ?
4. **Mécanismes [D, N, I].** (a) Couplage effectif des couches qui dépasse légèrement le point critique en présence d'un champ faible et y revient à champ nul (dépendance de λ_eff en q) : est-ce compatible avec l'équation de gap (N(ξ) = 3ξ, coupure 1/3) et la criticité exacte à champ nul ? (b) Second canal : abaissement de l'énergie interne de la cellule (gap Δ des couches ; hamiltonien de cellule de l'auteur, `V/H_cell_auteur.tex`, 4096 états) lié à l'activation et au champ. Ordre de grandeur requis : g ~ 0,1–0,2 × q²/8πG à q ≈ 0,05 a₀, soit ~Π₀ ≈ 2,3×10⁻⁴ a₀²/4πG. (c) Tout autre mécanisme suggéré par la structure.
5. **Synthèse franche.** Le gain requis est-il permis par les données ? Si oui, quelle forme, et les rotors peuvent-ils le produire sans constante ajoutée ? Sinon, pourquoi.

## Critères
Statuts [D]/[N]/[C]/[Ca]/[I]/[O]/[P]/[A] ; chiffres vérifiés numériquement (réutiliser le code de 1240, 1247, 1248) ; références et données vérifiées en ligne sinon « de mémoire, non vérifié ». Aucune coïncidence présentée comme dérivation.

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité : le rapport de V tient lieu d'analyse, relu par E.
