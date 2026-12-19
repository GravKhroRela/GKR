# 1223 — PROTOCOLE : un état modulé (de type FFLO) au bord des halos ?

Écrit le 19 décembre 2026, avant tout calcul. Décision de l'auteur : « on lance le dossier FFLO ». **Analytique d'abord ; le numérique ne sert qu'à vérifier.**

## Point de départ
- 1222 (V) : la GKR est de classe paramagnétique (limite de Pauli–Clogston). Toutes les lectures sont de type I ; il n'y a pas d'état mixte orbital. Les seuils de sélection (naissance, coexistence, retour) sont dans le rapport 1 : 2 : 4, comme le triplet de Clogston–Sarma. u est l'angle du pseudo-spin d'Anderson ; K_u est la raideur de Fubini–Study. Le quartique en λ est négatif : β/2 = −(Π₀ + q²/8πG). La transition est du premier ordre.
- En supraconductivité limitée par Pauli, la seule échappée connue est l'état FFLO : un paramètre d'ordre modulé (vecteur d'onde Q ≠ 0) qui gagne contre l'état uniforme et contre la paroi nette, au voisinage d'un point de Lifshitz où le coefficient de gradient effectif change de signe.
- Paroi (1215–1221) : au-delà de r_ex, la paroi est tirée vers l'intérieur. Déficit ≥ 1,6–1,8 Π₀ en paroi large, 13–17 Π₀ à R_h ≈ 230–300 kpc, 55–76 Π₀ en paroi mince (Voie lactée, r_ex ≈ 180 kpc). Π₀ = 3,45e-15 J/m³ ; ℓ = √(K_u/Π₀) = 349 kpc. Rayon de bascule ≈ 315 kpc (1222).
- Énergie radiale (1216) : e = K_u u′²/2 + Π(λ) − λσ*²ρ + [λ𝒱(q) − (1−λ)²q²/2 − g_b q]/4πG, avec q lié au soutien par la loi de Gauss (1200).

## Deux sources possibles d'une raideur effective négative
- **S1, microscopique (rotors).** Un terme de gradient d'ordre supérieur (K₄ u″², couplages λ(1−λ)|∇u|², terme de phase) tiré des rotors, de la paire de trios, de la raideur de Fubini–Study ou de la susceptibilité de paire à vecteur d'onde fini. Le coefficient effectif de |∇u|² peut-il devenir négatif près de la coexistence ?
- **S2, non locale (champ).** Le champ de soutien q est fixé par la loi de Gauss, donc par le soutien enfermé : une modulation de λ change q à distance. La compétition entre la raideur à courte portée et l'énergie du champ à longue portée peut produire des phases modulées. Analogues : les rayures des films magnétiques dipolaires et l'état intermédiaire de Landau des supraconducteurs de type I. Calculer le terme en k de l'énergie du champ pour une modulation de λ, en géométrie sphérique (coquilles) et plane.
- Signaler si 1222 (« le coût du champ se paie sur place ») et 1216 (« le coût vient du champ de tout le halo ») se contredisent sur ce point, et trancher.

## Questions
- **Q1 (D) — test d'arrêt.** Stabilité linéaire de l'état uniforme, ou de la configuration de paroi, contre une modulation de vecteur d'onde k : spectre E₂(k) avec S1 et S2. Existe-t-il une plage de k où E₂(k) < E₂(0) près du seuil de coexistence, au bord d'un halo réaliste ? Si non, pour S1 comme pour S2 : verdict NON.
- **Q2 (D, Ca).** Si oui : vecteur d'onde Q, période, amplitude, fraction de soutien moyenne ⟨λ⟩ ; énergie de l'état modulé comparée à la paroi nette ; étendue radiale de la couronne modulée. Tient-elle le domaine au-delà de r_ex, c'est-à-dire comble-t-elle le déficit ?
- **Q3 (contrôles).** Loi intérieure et 4πG (le postulat U″_pol(0) = 4πG doit rester) ; loi moyenne dans la couronne et ondulations de la courbe de rotation (amplitude, période), à comparer à SPARC (le dernier point est ≤ 0,42 r_ex) et aux lentilles faibles ; fond cosmique ; sélection (naissance des naines, frontière des groupes) ; principe d'équivalence (la charge polarisée tombe librement) ; causalité ; Lyman-α si une échelle nouvelle apparaît ; stabilité dynamique de la couronne (et pas seulement statique).
- **Q4 (rotors).** La source retenue vient-elle des rotors sans ajout à la main ? Sinon, dire ce qui est posé.
- **Q5 (prédictions).** Signatures observables chiffrées d'une couronne modulée : anneaux dans le profil de lentille, marches dans la vitesse des satellites, etc.
- **Pépites.** Relever toute relation exacte ou structurelle inattendue, avec son statut, sans l'enjoliver.

## Critères (fixés maintenant)
- C1 : E₂(k) est écrit avec S1 et S2, et le test d'arrêt est tranché (OUI/NON).
- C2 : un état modulé existe et comble le déficit de paroi (OUI/NON).
- C3 : il passe les contrôles de Q3 (OUI/NON).
- C4 : la source vient des rotors ou de l'action existante sans ajout à la main (OUI/NON/PARTIEL).
- Verdict favorable seulement si C2 et C3 sont OUI.

## V
Agent indépendant, code propre, ne lit jamais E/. Pas d'E séparé (temps limité) : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
