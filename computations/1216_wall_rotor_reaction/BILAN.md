# 1216 — BILAN : la réaction des rotors P(r) ne tient pas la paroi

18 décembre 2026. Dossier à temps limité ; analyse de V (V/V_1216.md), relue par E. Protocole écrit avant le calcul.

## Verdicts
- **C1 = OUI [D, N].** Une seule énergie radiale réunit le champ d'activité (note de l'auteur) et la charge soutenue avec son champ propre (1215) :
  e = K_u u′²/2 + Π(λ) − λσ*²ρ + [λ𝒱(q) − (1−λ)²q²/2 − g_b q]/4πG.
  Par rapport à λ = 0, c'est exactement l'énergie de sélection E(λ) de la v26. Bilan exact d'une sphère stationnaire :
  **F = Π(λ_c) + 2K_u∫u′²/r dr + C − J_c = 0**, C ≥ 0 (autogravité non compensée), J_c = ∫ρ(𝒱′(q) − g_b) (charge sur-soutenue).
  Contrôles : identité à 1e-10 ; F_in de 1215 en paroi mince (0,999) ; ΔΠ = 2K_u∫u′²/r de R499 à champ propre nul. **L'identité de l'auteur est exacte.**
  Point clé : la chaleur latente (20,7 D au bord) disparaît du bilan, car elle tient u mais tire la charge vers l'intérieur d'autant.
- **C2 = NON [D].** Le terme de champ propre que la v26 met dans la force conjuguée à l'activité, P_q = [𝒰1 + (1−2λ)q²/2]/4πG ≥ 𝒱/4πG ≥ 0, pousse vers l'intérieur à toute activité. Intégré sur la paroi, il donne 𝒰1(q_b)/4πG : le q_b²/8πG de 1215 en est le reste. **La remarque du protocole (« énergie des rotors au bord ≈ q²/8πG, donc compensation possible ») est retirée : c'est le même terme, compté deux fois.**
  Lemme : au-delà de r_ex, aucune charge ne peut être sur-soutenue (𝒱′(GN/r²) ≤ g_b), donc J_c ≤ 0.
- **C3 = NON.** Aucune sphère stationnaire avec r_paroi ≳ r_ex pour la Voie lactée : [D] pour une paroi au-delà de r_ex, [N] pour 20 profils d'essai qui empiètent.
  Gain intégré manquant : 55–76 D (paroi mince à r_ex), 13–17 D (R_h ≈ 230–300 kpc), **1,6–1,8 D au minimum** (paroi de ~600 kpc centrée vers 500 kpc, comme dans la note de l'auteur). Dans les parois larges, le déficit vient de la courbure K_u et de Π ; l'autogravité n'y pèse que 0,05–0,08 D.
  Le gain requis est de signe opposé à la réaction de champ des rotors et vaut 8 à 20 fois leur co-énergie locale U1*(g)/4πG. La saturation q < a0 ne contraint rien (q/a0 ≈ 0,006–0,05).

## Conséquences
1. Correction de 1215 : le « 5–8 D » était une estimation de paroi mince ; le vrai minimum est ≈ 1,6–1,8 D, avec une paroi épaisse. Cela rejoint la borne ≥ 1,885 D de la note de l'auteur (R499).
2. La v26 ne contient aucun terme qui tienne la paroi. Il faudrait un **terme nouveau, non gravitationnel** (horloge, réseau), de l'ordre de 1,6 D au moins (plus de 3 fois la pénalité D). S'il était en q², il déplacerait les seuils de bascule des groupes et amas : à vérifier si on le retient.
3. Pour la v27 : la paroi reste la question ouverte n°1, chiffrée avec ces nombres ; toute « réaction des rotors » doit y être présentée comme un ingrédient nouveau, non comme un résultat.

## Limites
Symétrie sphérique, statique, κ = 0, charge froide. Rigoureux pour une paroi au-delà de r_ex ; pour une paroi qui empiète, deux familles de profils d'essai, pas le problème couplé résolu.
