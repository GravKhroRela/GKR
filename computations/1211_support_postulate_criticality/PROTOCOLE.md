# 1211 — PROTOCOLE : le postulat U''_pol(0) = 4πG est-il la marginalité, et à quelle précision les observations le fixent-elles ?

Écrit le 18 décembre 2026, avant tout calcul. Demande de l'auteur (« va y ») après la lecture des « Pépites des rotors » (édition allégée 3) : p. 12, multiplier le poids des échanges par 1 + ε donne F''(0) = −ε ; p. 13, Ksat = 72/χ ; p. 6, 99 % du supplément profond exige χ ≥ 0,9999327 au point testé ; p. 16 (R346), une raideur trop forte de 1 % réduit g de 38 % à g_b/a_rot = 1e-4. Architecture v26, postulat posé (décision du 18 déc.).

## Cadre
v26 : E0[q] = (4πG)⁻¹∫[𝒱(|q|) − g_b·q], 𝒱 = 𝒰1 − q²/2, 𝒱'(p) = 2p[(1 − p/a0)^{−1/2} − 1] pour 0 ≤ p < a0 ; loi 𝒱'(q) = g_b, g = g_b + q ; a0 = 1,132e-10 m/s².
Écart au postulat : U''_pol(0) = 4πG(1 + ε), soit 𝒰1''(0) = 1 + ε. Déformation minimale : 𝒱_ε(p) = 𝒱(p) + εp²/2, loi εq + 𝒱'(q) = g_b.

## Questions
- **Q1 (D)** : montrer que U''_pol(0) = 4πG ⇔ 𝒰1''(0) = 1 ⇔ 𝒱''(0) = 0 (tangence), et relier ε au δ de 1200 (δ = λ(2−λ)η² − 1) et au χ des pépites (Ksat = 72/χ ; F''(0) = −ε). Dire si la déformation εp²/2 est générique au premier ordre (toute autre déformation régulière ne change, au premier ordre en champ faible, que le coefficient quadratique ; un changement du coefficient cubique ne fait que décaler a0).
- **Q2 (D)** : régimes de la loi déformée.
  - ε > 0 : q ≈ g_b/ε pour g_b ≪ ε²a0 ⇒ retour newtonien avec G renormalisé (1 + 1/ε), fin des courbes plates sous g_b ~ ε²a0 ;
  - ε < 0 : minimum spontané de 𝒱_ε en |q*| ≈ |ε|a0 ⇒ vide polarisé, accélération supplémentaire ≈ |ε|a0 quand g_b → 0, plus orientation spontanée (conséquences à décrire, sans calcul lourd).
  - Échelle de sensibilité : un point de champ g_b sonde |ε| ~ (g_b/a0)^{1/2}.
- **Q3 (N)** : SPARC (Q ≤ 2, i ≥ 30°, eV/V < 0,1 ; même sélection que 1206). Ajustement de ε (et a0 libre ou fixé ; Υ_d = 0,5, Υ_b = 0,7, puis Υ marginalisés par galaxie comme en 1206) ; vraisemblance avec dispersion intrinsèque. Erreurs par **bootstrap sur les galaxies** (leçon de V_1206 : points corrélés). Borne à 95 % sur ε (deux signes séparés).
- **Q4 (N, Ca)** : lentilles faibles KiDS isolées (Brouwer et al. 2021, Fig. 4-5-C1, covariance complète), g_obs ≈ 4GΔΣ (approximation de Brouwer pour un profil plat). Borne sur ε. Réserve : au-delà de ~300 kpc la v26 a ses propres problèmes (épuisement, 1142) : la borne lentilles n'est valable que sous 300 kpc ou en est explicitement conditionnelle.
- **Q5** : comparer la borne obtenue avec le seuil des pépites (χ ≥ 0,9999327) une fois χ relié à ε (Q1).

## Critères (fixés maintenant)
- **C1** : l'équivalence postulat ⇔ tangence est-elle démontrée (OUI/NON) ?
- **C2** : les données fixent-elles ε, et à quelle précision (borne à 95 % de |ε|, pour chaque signe) ? Le résultat est « fort » si |ε| < 0,05, « modéré » si < 0,2, « faible » au-delà.
- **C3** : ε = 0 est-il compatible avec les données à 2σ ?
Limites : forme de la déformation (premier ordre), sélection SPARC, approximation 4GΔΣ, a0 et ε peuvent être dégénérés (à vérifier).

## V
Agent indépendant, code propre, ne lit jamais E/.

## Note ajoutée avant le calcul E (18 déc.)
Le dossier 1200 (Q3) a déjà borné δ = λ(2−λ)η² − 1 sur SPARC (|δ| ≲ 0,07 à 2σ, Υ libres, fortement dégénéré avec Υ_disque) et, à titre indicatif, sur les lentilles de Mistele (|δ| ≲ 0,005–0,015, sans covariances radiales). Le ε de ce protocole est le δ de 1200 (même signe : ε < 0 ⇒ champ spontané). Ce qui est nouveau ici : (i) l'identité explicite postulat ⇔ tangence ⇔ χ = 1 ; (ii) des erreurs par bootstrap sur les galaxies ; (iii) les lentilles KiDS avec covariance complète ; (iv) la comparaison avec le seuil des pépites. Les résultats seront comparés à ceux de 1200.
