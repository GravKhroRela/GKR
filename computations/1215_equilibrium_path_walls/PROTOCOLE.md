# 1215 — PROTOCOLE (temps limité) : comment la charge rejoint son équilibre de soutien, et la paroi tient-elle ?

Écrit le 18 décembre 2026, avant tout calcul. Dernier point de l'étape 2 avant la v27. Temps limité : si le dossier n'aboutit pas, la v27 présente la question comme ouverte, avec le diagnostic.
Cadre : v26.2, charge soutenue, U''_pol(0) = 4πG_N, α ∈ [3 ; 5]e-6, tenseur complet de l'Étage II (1214, V : T^II = −τ(X) + δΛ(ρ − ρ̄) sur la branche bornée), étiquettes de domaine (décision du 18 déc. : règles naissance, satellite, accrétion, fusion). Antécédents : 1111 (convergence thermodynamique : théorème H, convexité, évaporation ; fenêtre mc² ≈ 6e-3–1,2e-2 eV ; PARTIEL), 1114 (paroi libre + charge froide : poches d'équilibre = points-selles quel que soit K_u ; NON), 1117 (bilan d'énergie de la condensation), 1209 (relaxation vers le point marginal, rendue sans objet par le postulat).

## Questions
- **Q1 (D) — chemin vers l'équilibre.** Avec le postulat 4πG (énergie E0 strictement convexe, minimum unique = la loi) et la règle d'accrétion (la charge qui s'installe au repos prend l'étiquette), le chemin de 1111 (collisions de cohésion en phase polarisée, condensation de Bose, évaporation des quanta chauds par-dessus la marche) reste-t-il valide ? Les résultats de 1111 dépendaient-ils de quelque chose que les dossiers 1200–1214 ont changé (soutien par domaine, tenseur, G_N) ? Le temps de mise en place √(2r³/GM_b) et la portée ~150 kpc (Voie lactée) tiennent-ils ?
- **Q2 (D) — la paroi avec le tenseur complet.** À la paroi, la contrainte normale vaut τ^𝒱_rr = 𝒱(q_b)/4πG (1213, V). Qui la tient ? Candidats : (a) la tension du champ d'état (K_u ; loi de Laplace ΔP = 2γ/R) ; (b) la marche de chaleur latente σ*²∇λ sur la charge ; (c) la charge non polarisée extérieure (poussière, pression nulle) ; (d) rien (paroi qui avance ou recule). Reprendre le diagnostic de 1114 (points-selles) avec le tenseur complet et les étiquettes : change-t-il ?
- **Q3 (C) — si la paroi ne tient pas statiquement.** Une paroi en mouvement lent (avance ou recul fixé par la sélection, seuil de coexistence 12,6 ρ̄) est-elle acceptable ? Vitesse, sens, effet sur la loi à l'intérieur (zone plate jusqu'à r_ex) et sur les lentilles ; ordre de grandeur seulement.

## Critères (fixés maintenant)
- C1 : le chemin vers l'équilibre de 1111 reste valide dans le cadre actuel (OUI / PARTIEL / NON).
- C2 : une paroi statique tient avec le tenseur complet (OUI/NON) ; si NON, mécanisme identifié qui la fixe (sélection, mouvement lent).
- C3 : la loi à l'intérieur du domaine est-elle affectée par l'état de la paroi (OUI/NON, ordre de grandeur).

## V
Agent indépendant, code propre, ne lit jamais E/.
