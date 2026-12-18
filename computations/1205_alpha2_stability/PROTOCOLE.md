# 1205 — PROTOCOLE : stabilité de α = 2 dans l'hybride khronon + rotors

Écrit le 18 décembre 2026, avant tout calcul. Demande de l'auteur : « fais tout » (plan en six points, point 2). Contexte : note de l'auteur « Hybride khronon + six rotors R72 » (α = 2 par invariance de Weyl du secteur statique, I_α = (1/16πG)∫N√γ(R + α a_i a^i)) ; revue (claude/revue_note_hybride_khronon.md) ; 1203 (structure infrarouge induite par une mer de Dirac : de type RG, terme du lapse seul nul) ; 1204 (bornes PPN, normalisation BPS). Lecture de Blanchet–Skordis 2024 : leur coefficient −1 de 𝒴 (même tangence) est posé, sans symétrie. Statuts : [D], [C], [Ca], [N], [P], [I], [O].

## Cadre
Équation statique de l'hybride en phase active (note, éq. 52) : g_N = ε a + 12 η a_rot W_t'(a/(6 a_rot)), avec ε ≡ 1 − α_eff/2. Fonction des rotors : W_t(z) = min_y[F(y) + (z − y)²/2], F(y) = ½y² + G(y), G(y) = 3∫_0^{1/3} Δ(Δ − √(Δ² + y²)) dΔ (traité v062b ; à vérifier qu'elle redonne W_t = z³ − 45z⁴/8 + … et l'asymptote z²/4 − z/12 + 13/432).

## Questions
- **Q1 (D, N)** : précision requise sur ε. Décalage relatif de a en fonction de ε pour g_N/a0 = 1e-3, 1e-4, 1e-5 (η = 1, a_rot = a0). Que se passe-t-il pour ε < 0 (α_eff > 2) : existe-t-il un champ spontané sans source, et de quelle taille ? La borne est-elle unilatérale ?
- **Q2 (D)** : une matière invariante de Lorentz, couplée seulement à la métrique, renormalise-t-elle le coefficient du terme α a²/(16πG) ou seulement celui d'Einstein–Hilbert ? En déduire α_eff en fonction de G nu et G induit, et ε.
- **Q3 (Ca)** : ordre de grandeur de ε dû aux boucles de matière : (a) parties finies m² ln m des particules connues ; (b) partie dépendant de la coupure (formule de Sakharov–Visser, 1/(16πG_ind) ≈ N Λ²/(96π²) pour N champs) ; coupure maximale compatible avec |ε| ≤ 1e-3.
- **Q4 (D, N)** : la tangence des rotors (W_t''(0) = 0) est une propriété de l'état fondamental. À température T, chaque système à deux niveaux a l'énergie libre −T ln[2 cosh(√(Δ² + y²)/T)]. Calculer le coefficient quadratique F''(0; T) et l'ε effectif qu'il induit ; donner sa limite à petite T ; signe.
- **Q5 (I)** : conclusion : qu'est-ce qui protège et qu'est-ce qui ne protège pas α_eff = 2 ?

## Critères (fixés maintenant)
- **C1** : la borne sur ε (valeur et signe).
- **C2** : OUI si les corrections de matière connues restent sous la borne sans hypothèse sur l'ultraviolet ; préciser ce qu'il faut supposer sinon.
- **C3** : la température maximale des rotors (en unités de l'échelle des écarts) compatible avec la borne.
- **Verdict** : α = 2 est-il stable (OUI / CONDITIONNEL / NON), et à quelles conditions.

## V
Agent indépendant, code propre, ne lit jamais E/.
