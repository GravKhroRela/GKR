# 1272 — BILAN : le vide sur la ligne polaire → PdB, son extrémité à T = 0, et le coût d'une température du vide

20 décembre 2026. E : dérivations et quadratures (E/e1272.py). V : dérivations indépendantes, forme fermée du noyau, quadratures (V/v1272_q12.py, q34, q56) ; E/ jamais lu par V. Accord E–V sur tous les points.

## Verdict

Le vide de la GKR est l'**extrémité à température nulle** de la ligne polaire → PdB, et c'est le seul point de cette ligne qui convient [D, C]. Une température du vide qui garde ν = 1 ne coûte qu'en e^{−2y/θ} ; suivre la ligne (rester critique à θ > 0) coûte algébriquement et rend la loi sur-critique. Aucun épinglage de ν = 1 ne vient de la statique de l'équation d'état [D]. Le modèle de couches choisit la fermeture « B » (gap complet) en couplage faible, dans la normalisation quadratique [D].

## Résultats

1. **Noyau en forme fermée [D, V]** : K_ν,θ(y) = 3νθ[ln cosh(√(1/9 + y²)/θ) − ln cosh(y/θ)] (car 3ξ dξ/E = 3 dE). Accord avec la quadrature à 10⁻¹⁶ (V).
2. **La ligne [D, C]** : transition continue (tanh(x)/x décroît), ligne exacte 3νθ ln cosh(1/(3θ)) = 1, soit θ_PB = (1 − 1/ν)/(3 ln 2) à des termes en e^{−2/(3θ)} près ; confirmée à 10⁻¹² (E) et 10⁻⁶ (V) en quatre points. La forme de Kopnin–Sonin, T_c = ξ_m(ν − 1)/(2 ln 2) avec θ = 2T, n'en est que le premier ordre ; y₀/θ_PB = (ν + 1) ln 2/2, qui tend vers 2 ln 2 en convention T = θ/2.
3. **Exposants [D, C]** : à θ = 0, β = 1, γ = 1, δ = 2 (v28) ; sur la ligne à θ > 0, Ginzburg–Landau, β = 1/2, γ = 1, δ = 3 (V : 3,000000 et 0,500002). Coefficient exact du terme en y² : K(0) − K(y) = c(θ) y² + …, c(θ) = (3ν/2)[1/θ − 3 tanh(1/(3θ))] ≈ 3/(2θ) − 9/2, divergent quand θ → 0 (contrôle E par différence finie : 10⁻⁷).
4. **Passage [D, N]** : variable w = y/θ ; sur la ligne, g_b/(12 a₀ θ²) = 3w ln cosh w (V) ; pente locale d ln q/d ln g_b = 1/(1 + w tanh w/ln cosh w), de 1/3 (w ≪ 1) à 1/2 − ln 2/(4w) (w ≫ 1) ; elle vaut 0,45 pour g_b/(12 a₀θ²) ≈ 35. Tableau des pentes à θ = 10⁻⁴, 10⁻³, 10⁻² : E/e1272_out.txt, V/V_1272.md.
5. **Bornes sur la température du vide à g_b = 4×10⁻⁵ a₀ [N, C]** :
   - (a) ν = 1 fixé : 99 % du supplément exige θ ≤ 6,2×10⁻⁴ (retrouve la v28) ; la correction est en e^{−2y/θ}, d'où θ₉₉ ≈ 0,1 √(g_b/a₀).
   - (b) sur la ligne : pente ≥ 0,45 exige θ ≤ 3,0×10⁻⁴ ; q à 1 % de la loi exige θ ≤ 3,0×10⁻⁵ (le vide y est sur-critique, δq ≈ 3a₀θ ln 2 ; analytique 3,04×10⁻⁵).
   - Avec E_c = 2,5–3 eV et la convention tanh(E/θ) : (a) 18–22 K ; (b) 9–10 K (pente), 0,9–1 K (q à 1 %). Un facteur 2 sépare les conventions tanh(E/θ) et tanh(E/2T).
6. **Épinglage [D, C]** : F est linéaire en ν, ∂F/∂ν = G_θ(y) ≤ 0 avec égalité en y = 0 seulement. Sans matière, ν est indéterminé (vallée plate) ; avec matière, la minimisation pousse ν vers les grandes valeurs. La statique seule n'épingle pas la criticité.
7. **Fermeture B contre A [D, C]** : à norme quadratique moyenne égale, le coefficient cubique de A rapporté à B vaut 27π/(32√6) = 1,082 pour la fermeture du protocole (angle interne indépendant ; E et V), et 2,205 pour une fermeture de type PdA physique (gap y|k·n| sur la ligne de nœuds ; E). Par convexité (Jensen), B est plus bas à toute amplitude, tout ν et tout θ dans cette normalisation (V). Le verdict dépend de la normalisation : B pour les normes L¹ à L³, A pour L⁴ ou à gap maximal égal (V). Une réponse A garderait la pente profonde 1/2, avec q = 0,961 √(a₀ g_b) (V).

## Points à signaler

- **v28, section 4 (« La température du vide »)** : Θ₉₉ ≃ 6,56×10⁻³ g_b/a₀ correspond au modèle à quatre états (3×10⁻⁷ à 4×10⁻⁵ a₀, comme l'annexe A), non à l'écart linéaire (θ₉₉ ≈ 0,1 √(g_b/a₀)). Préciser le modèle dans le texte ; l'équation (Ec) en dépend.
- **Normalisation de Q6** : le protocole fixait la norme quadratique ; la sélection B y est démontrée, mais pas indépendante de ce choix.

## Conséquences pour la théorie

1. La criticité se lit comme l'extrémité T = 0 de la ligne polaire → PdB ; la v28 peut le dire en ces termes (introduction, section 3.3, annexe A, dictionnaire).
2. Le vide doit être froid au sens de son extrémité, non simplement « sur une ligne critique » : θ ≲ 0,1 √(g_b/a₀) aux champs testés.
3. L'origine de ν = 1 n'est pas statique : elle doit venir de la dynamique, de la matière ou d'un principe extérieur à l'équation d'état (question ouverte 10 de la v28).
