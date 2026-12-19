# 1243 — BILAN : la dynamique microscopique du blocage

19 décembre 2026. Mode temps limité : le rapport de V (`V/V_1243.md`) tient lieu d'analyse, relu par E. E a vérifié une donnée dans le Projet : la v27 donne bien L_q ≃ 5,2×10⁴ (km/s)², « distincte de σ*² », comme marche d'énergie par unité de masse de la réduction de la synthèse.

## Verdicts
| Question | Verdict | Statut |
|---|---|---|
| Q1 Inventaire | Le rotor bloqué n'est défini que par sa réponse (𝐝 = 0, terme de paires supprimé), sans hamiltonien. λ est une occupation. Π₀ a une forme dérivée (terme K² de l'horloge, ∝ H²), mais a = 1 et α restent posés. σ* et K_u sont ajustés. ℓ ∝ 1/H. La question « Origines » oublie K_u. | [D, P, A] |
| Q2 Mécanismes | **L'horloge** donne Π₀ mais aucune raideur : sa relaxation est locale, et le lissage ajoute ≤ 10⁻¹¹ K_u. **Le terme de paires et la saturation** ne sont que des étiquettes ; leur raideur, ∝ q², est nulle sur le fond. **Un échange entre voisins** ne marche que si on le pose. **La charge poussée par la chaleur latente** a la bonne échelle (σ*⁴/G ≈ 11 K_u), mais une raideur négative (−287 K_u à la paroi de la Voie lactée). | [D, N] |
| Verrous | (1) À champ nul, actif = bloqué. (2) Toute raideur obtenue en intégrant un champ que l'on minimise est ≤ 0 (complément de Schur). (3) Toute raideur induite s'annule au pôle λ = 0, ce qui supprime le seuil de Hardy des naines. (4) Il n'y a pas de réservoir : rotors immobiles (v = 0) au point de Dirac (N(0) = 0), donc BCS donne zéro deux fois. | [D, N] |
| Q3 Test BCS | ℓH₀/σ* = 0,0948. Le « 10 » est une identité, σ*/(ℓH) = √(3ρ_nais/2ρ_crit)·√N avec N = σ*⁴/(4πGK_u) = 11,3, le nombre du tri des naines : c'est K_u ajusté, réécrit. Un accord à 10 % près était attendu dans 96 % des tirages au hasard. Autre coïncidence fortuite : ρ_nais/ρ_crit ≈ 2π²/3. | [D, N] |
| Q4 Synthèse | Aucun mécanisme ne donne σ*, Π₀ et K_u ensemble. | [D, N] |

## Lecture de E
- **Ma piste ℓ ≈ σ*/(10H) était illusoire.** Ce n'est pas une relation nouvelle, mais K_u réécrit. Il faut le dire à l'auteur.
- **La réponse à « pourquoi K_u ne se dérive pas » est structurelle, pas un défaut de calcul.** Une raideur positive se paie : il faut un réservoir d'énergie, présent des deux côtés de la paroi, qui résiste quand on plie l'activité. Chez BCS, c'est la mer de Fermi. Dans la GKR, il n'y en a pas :
  - les rotors sont immobiles au point de Dirac ;
  - la charge est 10⁴⁴ fois trop pauvre ;
  - l'horloge ne transmet rien ;
  - tout ce qui répond au champ abaisse l'énergie.
- **Dériver K_u exige un ingrédient nouveau** : une activité qui soit l'amplitude d'un milieu en mouvement, avec sa propre énergie cinétique. C'est la branche « milieu nouveau » de 1240. Tous les porteurs disponibles ont été essayés (1233–1235, 1241–1242).

## Propositions pour la v27, en attente de l'accord de l'auteur
1. « Origines » : ajouter K_u (et le coefficient a = 1) à ce qui reste à dériver.
2. Point (v) du point critique de Dirac : ajouter l'identité ℓH = 2πV_∞/√(3ρ_nais/ρ_crit), avec ℓ ∝ 1/H(z), et préciser que σ*/(ℓH) ≈ 10,5 n'est pas une relation indépendante.
3. Lemme de signe : toute raideur induite sur λ par un champ minimisé est négative et nulle aux pôles ; un K_u positif ne peut venir que d'un terme nu [D, N].
4. Tableau des constantes : K_u [A], borné inférieurement par le Grand Nuage (1240).
5. Ne jamais écrire comme résultats ℓ = σ*/(10H), ρ_nais = (2π²/3)ρ_crit, ni σ* = (3/2π)c√λ_kh.
6. Phrase honnête « La sélection des phases reste un postulat … » (texte LaTeX dans V_1243.md).

## Suites possibles, à choisir par l'auteur
- **1244, critère h < p.** Tester si le critère de phase de la synthèse (M_Ψ < M_fantôme, avec la marche L_q, √L_q = 228 km/s, L_q/σ*² = 0,85) peut remplacer 𝓛_sel sans constante ajustée. C'est le seul endroit où la phase est décidée par les rotors eux-mêmes. Critère d'échec : une nouvelle constante ajustée, ou le fond ou les naines cassés.
- **Milieu nouveau.** Chercher le réservoir manquant : un milieu en mouvement, d'énergie propre ~Π₀ à toutes les échelles.
- **Arrêt.** Adopter la phrase honnête et consacrer l'effort aux tests qui mesurent σ* et K_u : bascule galaxies/groupes en 1/E(z), naines isolées très légères, Grand Nuage.
