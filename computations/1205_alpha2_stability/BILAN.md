# 1205 — BILAN : stabilité de α = 2 dans l'hybride — CONDITIONNEL

18 décembre 2026. E : E/ANALYTIQUE.md, e1205.py. V : V/V_1205.md et quatre scripts (code propre, n'a pas lu E). E et V concordent sur les chiffres ; V corrige deux points (signe de la partie induite, protection) et ajoute deux questions ouvertes.

## Résultats
| Question | Retenu | Contenu |
|---|---|---|
| Fonction des rotors | **[D, N] (E = V)** | G(y) = c³ − (c² + y²)^{3/2} + |y|³, c = 1/3 ; F = |y|³ − (9/8)y⁴ + …, F''(0) = 0, F convexe ; W_t = z³ − (45/8)z⁴ + … ; asymptote z²/4 − z/12 + 13/432 − 1/(108z) ; a/a0 = 1,671462 ; 3,866025 ; 10,973443 pour g_N/a0 = 1, 3, 10 : **valeurs de l'auteur confirmées**. |
| Q1 | **[D, N] (E = V)** | Régime profond : δa/a ≈ −ε/(2√(g_N/a0)). Écart ≤ 10 % : ε ≤ 6,4e-3, 2,1e-3, 6,6e-4 à g_N/a0 = 1e-3, 1e-4, 1e-5. **ε < 0 (α > 2) : champ spontané a = |ε|a0, d'énergie négative ; le vide a = 0 n'est plus le minimum, et l'équation perd son ellipticité pour a < |ε|a0/2**, donc aux points de champ nul entre deux masses (V ; analogue statique de 0 < α < 2 chez Blas–Pujolàs–Sibiryakov). **Borne unilatérale : 0 ≤ ε ≲ 7e-4** (10 % à 1e-5 a0). |
| Q2 | **[D] (E = V) ; V corrige E sur le signe** | Une matière invariante de Lorentz couplée à la seule métrique ne renormalise que R et Λ, jamais a² : α_eff = α₀ G_eff/G₀, ε = fraction de M_P² induite par la matière. **La « symétrie de Weyl statique » ne protège rien radiativement** (brisée par la matière et par K_ijK^ij). **Le signe de la partie induite n'est pas garanti** (les vecteurs comptent −4) : E avait écrit à tort « positive, côté stable ». Les rotors, couplés au feuilletage, renormalisent α directement. |
| Q3 | **[Ca] (E = V, normalisation de V)** | Parties finies des particules connues : |ε| ≲ 4e-33. Partie dépendant de la coupure : ε = N_eff Λ²/(12π M_P²) (E avait un facteur 2 de trop) ; |ε| ≤ 1e-3 ⇒ Λ ≲ 2,4e18/√N_eff GeV ; le Modèle standard donne N_eff ≈ +1 (V). **Une gravité entièrement induite donne ε → 1.** |
| Q4 | **[D, N] (E = V, V plus précis)** | F''(0;T) = 3T[ln 2 − ln(1 + e^{−2/(3T)})] ≈ 3 ln2 · T ; ε_T ≈ 6 ln2 · ηT, toujours positif (côté stable). Linéaire en T parce que le spectre des écarts est sans gap — le même fait qui donne le terme cubique de MOND. ε_T n'agit que pour z ≲ T : avec la loi thermique complète, T_max ≈ 1,1 z_min (10 %) ou 0,59 z_min (1 %), z_min = √(g_min/a0)/6 ; pour g_min = 1e-5 a0, **T ≲ 2e-3 Δ_max** (E, avec un critère |ε| ≤ 1e-3 trop prudent, donnait 7e-4). |
| Ouvert (V) | **[O]** | À α = 2, le khronon a ω = 0 sur Minkowski : couplage fort en a = 0. Aucun calcul publié de la course de α en Hořava non projetable 3+1 ; la théorie est renormalisable (Bellorín et al., arXiv:2405.04708) mais rien n'interdit le terme a². |

## Critères et verdict
- **C1** : 0 ≤ ε ≲ 7e-4 ; ε < 0 exclu par instabilité.
- **C2** : OUI pour la matière connue, sans hypothèse ultraviolette ; CONDITIONNEL pour la partie sensible à la coupure.
- **C3** : rotors à T ≲ 2e-3 de leur écart maximal.
- **Verdict : CONDITIONNEL.** α = 2 n'est pas protégé par une symétrie ; il est maintenu par la faiblesse de la gravité induite. Conditions : part induite de M_P² < 1e-3 **et de signe positif** ; coupure de la matière ≲ 1e17–1e18 GeV ; rotors froids ; aucun autre champ sans gap couplé à l'accélération du khronon.

## Tension interne au programme (V)
L'hybride exige que G **ne soit pas** induit par la matière (ε → 1 sinon). Les dossiers 1201–1203 cherchaient au contraire à induire G des rotors ou de la mer de l'octet. Les deux pistes s'excluent : dans l'hybride, G est une constante nue, et les rotors ne fixent que la forme W_t.

## Rétractations (E)
- « La partie induite est positive (côté stable) » : non garanti (V).
- Formule de Sakharov du protocole : facteur 2 de trop (convention par scalaire réel).

## Ce que le dossier ne doit pas affirmer
1. Que la symétrie de Weyl protège α = 2.
2. Que les corrections de matière poussent forcément α du côté stable.
3. Que G peut être induit dans l'hybride.
4. Que le khronon à α = 2 est faiblement couplé.
