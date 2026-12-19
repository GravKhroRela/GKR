# 1224 — PROTOCOLE : un champ de paires (effet de proximité) pour tenir la paroi ?

Écrit le 19 décembre 2026, avant tout calcul. Accord de l'auteur (« oui ») pour chercher si la GKR peut fournir un terme linéaire en l'amplitude de paire. **Analytique d'abord ; le numérique ne sert qu'à vérifier.**

## Point de départ
- 1222 : λ = sin²(πu/2) est le facteur de cohérence v² d'une théorie de paires (pseudo-spin d'Anderson, angle polaire πu) ; la sélection est de classe paramagnétique ; les parois sont de type I.
- 1223, théorème des pôles : un état modulé linéaire n'est possible que par un terme linéaire en l'amplitude de paire A = sin(πu)/2 = √(λ(1−λ)) (composante transverse du pseudo-spin), et l'action n'en contient aucun.
- Paroi (1215–1223) : déficit ≥ 1,6–1,8 Π₀ en paroi large, 13–17 Π₀ à R_h ≈ 230–300 kpc, 55–76 Π₀ en paroi mince (Voie lactée, r_ex ≈ 180 kpc) ; Π₀ = 3,45e-15 J/m³ ; ℓ = √(K_u/Π₀) = 349 kpc. Rayon de bascule ≈ 315 kpc (1222). Identité de paroi (1216) : F = Π(λ_c) + 2K_u∫u′²/r + C − J_c.
- Remarques préalables d'E (à vérifier ou réfuter) :
  - A s'annule aux deux pôles (u = 0 et u = 1). Un terme en A ne touche donc pas l'intérieur pleinement polarisé : la loi intérieure serait épargnée automatiquement.
  - Un champ de paires h uniforme rendrait u = 0 linéairement instable partout (dérivée πh ≠ 0) : il polariserait le fond. Le champ h doit donc s'annuler loin des domaines, c'est-à-dire être produit par les domaines eux-mêmes (proximité) ou par la charge.
  - Un terme en A brise la symétrie u → −u (λ inchangé). Dire si cette symétrie est une vraie symétrie de la théorie, une jauge, ou un accident.
  - En BCS, le terme linéaire en champ moyen vient d'une interaction quadratique en l'amplitude collective, −g|Σ A|². Un analogue non local −∫∫A(x)J(x−y)A(y) en est la version auto-cohérente. Où vit-il, et a-t-il la bonne portée ?

## Candidats sources (aucun posé à la main si possible)
- **P1, le condensat de charge Ψ.** Couplage de phase entre Ψ et l'amplitude du vide (de type Re(Ψ*Φ) ou par la loi de Gauss). Rappel : la charge non polarisée existe au-delà de r_ex (charge qui tombe) ; la loi d'étiquetage (chaque domaine a son étiquette) en limite peut-être l'usage.
- **P2, l'horloge.** Le terme 𝓛_TΨ verrouille la phase du condensat sur l'horloge ; l'horloge relaxe dans un domaine (K̄ = 3H/2c contre 3H/c dehors, 1218). Un couplage linéaire en A peut-il naître de l'écart de K à travers la paroi ?
- **P3, le couplage entre domaines (Josephson).** Deux domaines d'étiquettes différentes, ou un domaine et le milieu, couplés par leur amplitude.
- **P4, l'auto-cohérence de paire.** Un terme non local −∫∫A J A, issu des rotors (paire de trios, échange entre liens), avec une portée J.
- Pour chacun : en tirer la forme et l'ordre de grandeur de h, ou dire pourquoi il est nul.

## Questions
- **Q1 (D) — test d'arrêt.** L'un des candidats donne-t-il un terme linéaire en A, non nul au bord du domaine, sans rien poser à la main ? Si aucun ne le donne : verdict NON, et dire précisément ce qu'il faudrait poser.
- **Q2 (D, Ca).** Pour tout candidat retenu, même posé : la pression sur la paroi qu'il produit, comparée au déficit chiffré, pour les parois large, intermédiaire et mince ; profil de paroi modifié ; position finale de la paroi par rapport à r_ex.
- **Q3 (contrôles).**
  - Loi intérieure et postulat U″_pol(0) = 4πG ;
  - fond cosmique (aucune polarisation spontanée du fond) ;
  - sélection : naissance des naines (V_∞, Hardy ; ne pas abaisser V_∞) et frontière des groupes (1,2e13 M☉) ;
  - principe d'équivalence (la charge polarisée tombe librement) ;
  - causalité (aucune vitesse > c) ;
  - Lyman-α si une échelle nouvelle apparaît ;
  - stabilité.
- **Q4 (rotors).** Ce qui vient des rotors et ce qui est posé.
- **Q5 (prédictions).** Signatures observables chiffrées.
- **Pépites.** Relever toute relation exacte ou structurelle inattendue, avec son statut, sans l'enjoliver.

## Critères (fixés maintenant)
- C1 : chaque candidat est tranché (terme linéaire en A : oui/non, avec sa forme et son ordre de grandeur) (OUI/NON).
- C2 : un terme tient la paroi au-delà de r_ex (OUI/NON).
- C3 : il passe les contrôles de Q3 (OUI/NON).
- C4 : il vient de l'action ou des rotors sans ajout à la main (OUI/NON/PARTIEL).
- Verdict favorable seulement si C2 et C3 sont OUI. Si C2 et C3 sont OUI mais C4 NON, le dire comme un résultat conditionnel, à soumettre à l'auteur.

## V
Agent indépendant, code propre, ne lit jamais E/. Pas d'E séparé (temps limité) : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
