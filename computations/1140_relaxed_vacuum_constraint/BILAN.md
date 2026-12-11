# Bilan 1140 — Relâcher la contrainte du vide (n_vac petit mais non nul)

11 déc. 2026. Analytique, avec contrôles numériques légers. E : E/ANALYTIQUE.md. V : V/RAPPORT_V.md (v_linear, v_bar, v_scaling, v_side). V n'a pas lu E.

## Verdict : NON (E et V concordent sur le fond ; E a corrigé son C4 après V)
- **Statique isolée (E = V)** : inchangée. La loi, la loi d'aire et la masse M_b + M_c vue de l'extérieur restent les mêmes, et l'énergie reste convexe (unicité renforcée, V).
- **Dynamique (E = V)** : le vide s'ajuste instantanément et absorbe une partie des perturbations de la charge.
  - La force motrice et la raideur sont multipliées par ε(k) = (kL)²/(1 + (kL)²) en forme gradient, ou par S constant en forme masse.
  - La réponse statique est inchangée. Le couple résonant varie comme ∝ ε^{3/2} (V).
- **Barres (C, modèle grossier)** : une fenêtre existe. En forme gradient, ℓ_v ≈ 0,5–1 kpc donne Ω̇ ≈ −1,3 à −3,6 (dans 2σ de Chiba) et ℛ ≲ 1,4 (V). En forme masse, S ≈ 0,1–0,3 (E).
- **Point décisif (V) : l'effet de champ extérieur revient.**
  - Sans la contrainte dure, le vide peut se polariser uniformément pour suivre un champ extérieur.
  - La charge d'un membre d'amas ou d'un satellite ne suit plus ses étoiles (d/r ~ (g_e/g)(r/ℓ_v)²).
  - L'éviter demande ℓ_v ≳ 18 kpc (Voie lactée), ≳ 140 kpc (UDG de Coma), ≳ 300 kpc (lentilles), ou bien S ≈ 1 en forme masse.
  - **Les deux fenêtres sont disjointes.**
- **Autres effets** :
  - frottement sur les satellites réduit (×0,02–0,12) : fusions ralenties ;
  - force verticale et cœurs d'amas inchangés.
- **C1 NON** (la statique en champ extérieur change). **C2 PARTIEL au sens strict, NON en pratique. C3 NON. C4 NON.**

## Lecture
- La contrainte n_vac ≥ 0 de la v26 n'est pas un détail : c'est elle qui interdit l'effet de champ extérieur et qui attache la charge à ses étoiles. Les UDG de Coma le confirment.
- Tout affaiblissement du vide qui libérerait les barres ramène cet effet. Barres rapides et absence d'effet de champ extérieur tirent en sens opposé sur la même pièce.
- La porte « relâcher n_vac » est fermée. La question des barres reste ouverte. La conclusion de la v26 tient : une charge froide qui freine trop.
