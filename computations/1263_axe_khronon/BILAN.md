# 1263 — BILAN : l'accélération du khronon comme axe de la raideur transverse

20 décembre 2026. Mode à temps limité : le rapport de V (V/V_1263.md ; V/CANDIDATS.md écrit avant toute comparaison ; lib1263.py, v1–v6 et sorties) tient lieu d'analyse. E l'a relu et a vérifié l'ordre de grandeur de la rétroaction : l'énergie du champ newtonien dans la paroi vaut BΠ₀w² ≈ 0,05–2 Π₀ pour w = 3×10⁻³–2×10⁻², du même ordre que l'énergie de paroi ; **l'estimation 𝒪(K_uG/c⁴) du protocole d'E était fausse** (elle comparait à c⁴/G au lieu du champ newtonien). a₀/√B = 1,50×10⁻² a₀.

## Verdict
**L'idée fonctionne en principe, mais sans marge confortable ni échelle dérivée.** Le khronon fournit l'axe sans champ nouveau, sans hérisson et sans ancrage géant ; mais la gravitation elle-même plie cet axe vers la paroi, ce qui réduit le rappel, et la saturation demande une échelle réglée.

## Résultats
- **Littérature [vérifiée]** : dans Blas–Pujolàs–Sibiryakov, Jacobson, Blanchet–Marsat, Sanders, Flanagan, Blanchet–Skordis 2024, a_μ n'entre que par des fonctions de |a| (non analytiques en a = 0 chez Blanchet–Marsat et Blanchet–Skordis, terme en |a|³). Aucun couplage a·∂(champ) ni projecteur h − ââ : **le terme est nouveau dans cette famille** [O].
- **Construction [D]** : le terme n'utilise que T, g et u ; degrés de liberté inchangés (a_i = ∂_i ln N, sans dérivée temporelle en jauge T = t) ; nul si et seulement si les bords de domaine suivent les équipotentielles du champ total (donc pour toute solution sphérique). La métrique effective causale de 1258 se construit avec n^μ et â^μ, sans ajout.
- **Point principal [N] — â n'est pas rigide** : le terme source l'équation du lapse avec un poids k_⊥u′²/(B w_t²) ≈ 0,4–5 dans la paroi ; le champ s'incline vers la paroi de 15–70 % de l'inclinaison de ∇u. Sur D à matière figée : seuil k_⊥ = 0,451 (au lieu de 0,286) ; **à k_⊥ = 1 (³He-A), min H₁ = +0,122** (au lieu de +0,528). Moins favorable qu'un q̂ figé, mais la gravitation remplace l'ancrage géant γ ≈ 2×10⁴ qui bloquait 1258.
- **Facteur F [D, N]** : F ≡ 1 exclu (â indéfini en a = 0 ; l'équation du lapse cesse d'être elliptique dès un désalignement de 45°) ; forme convexe en |a|² exclue par le Système solaire (anisotropie de G ≈ 5×10⁻³) ; reste une forme saturante avec a_s dans une fenêtre étroite : (6,0–6,7)×10⁻³ a₀ à k = 1, aucune à k = 0,5, (1,3–2,2)×10⁻² a₀ à k = 5.
- **Saturation [C, Ca]** : |a| dans la paroi = 1,0×10⁻²–3,2×10⁻³ a₀ (loi arrêtée avec la matière) ou 2,2–1,2×10⁻² a₀ (loi prolongée). Exclues : a₀, cH₀, αa₀, √α a₀, la limite non analytique. L'échelle interne √(4πGΠ₀) = a₀/√B = 1,5×10⁻² a₀ n'entre dans la fenêtre que pour k ≈ 3–5 (structurel, les deux bornes valant ~√k|∇u|a₀/√B ; pas une prédiction).
- **Filtres** : passent la loi 5–180 kpc, le fond FRW, PPN (formes saturantes), binaires larges, réflexe de la Voie lactée, équivalence faible ; satellites : favorable. **Nouveau [C, O]** : Andromède incline â de 10–15° dans la paroi et le point selle (≈ 385 kpc) est dans la paroi : le centrage se ferait sur les équipotentielles du Groupe Local (masse et distance de M31 de mémoire). Ouverts : amas, matière mobile, dynamique.

## Lecture d'E
- Bonne nouvelle : la « direction » demandée par 1258 existe dans la théorie et le terme est propre (pas de champ nouveau, causalité constructible, filtres passés).
- Mauvaise nouvelle : la rétroaction gravitationnelle est d'ordre un parce que le champ est faible dans la paroi ; elle mange les trois quarts de la marge de ³He-A, et la saturation est réglée à ~10 % près à k = 1. Avec k ≈ 3–5, l'échelle interne a₀/√B convient, mais ³He-A donne k = 1.
- La prédiction « parois alignées sur les équipotentielles du Groupe Local » est physique et potentiellement testable (anisotropie des lentilles autour de la Voie lactée / de M31).

## Propositions (non appliquées)
Trois blocs LaTeX dans V/V_1263.md : action avec métrique effective et facteur F ; rétroaction sur le lapse et fenêtre de a_s ; question du Groupe Local.
