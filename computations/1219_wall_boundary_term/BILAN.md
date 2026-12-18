# 1219 — BILAN : un terme de bord (couche dipolaire) tient la paroi, mais il bouleverse la sélection des phases

18 décembre 2026. Dossier à temps limité ; analyse de V (V/V_1219.md, lib1219.py, trois scripts et leurs sorties), relue par E. Protocole écrit avant le calcul.

## Image
On a cherché une « peau active » au bord du domaine, qui pousse vers l'extérieur sans toucher à l'intérieur. Elle existe : un terme qui lit le champ propre du domaine et la variation de l'activité laisse la loi intacte et pousse la paroi. Mais il agit sur toutes les parois, y compris au moment où un domaine naît : il empêche les petits domaines de se former et déplace la frontière des groupes.

## Résultats (V)
- **Q0 — cohésion v26 [D, N].** Le terme croisé e_× = (κ/4πG)λ²λ′qq′ pousse vers l'extérieur, mais le terme en λ³ qui l'accompagne vaut toujours 3/2 fois plus : F_κ = +(3κ/4πG)∫λ²|λ′|q²/r² dr > 0, vers l'intérieur pour tout κ ; 2e-5 à 1e-7 Π₀ pour la Voie lactée.
- **Q1 — C1 = OUI [D, N].** Avec e_d = Ĝ(q, λ)λ′ : Π(λ_c) + B + C − J_c − J_d = 0, J_d = ∫(2|λ′|/r)(Ĝ − q∂_qĜ)dr (bilan complet ; 4e-8 hors équilibre). La part liée à la densité de charge s'élimine toujours. **G ∝ q est exactement une chaleur latente** (J_d ≡ 0 ; σ*² → σ*² + σ_d², 7e-10). Le terme agit comme une pression de courbure (2/R)(1 − n)Ĝ, n = ∂lnĜ/∂ln q. Pour G ∝ q², la source de volume s'annule bien où q ∝ 1/r, mais la poussée n'est vers l'extérieur que pour G < 0 (énergie de paroi positive).
- **Q2 — coefficient [N].** Ĝ = k(a0²ℓ/4πG)(q/a0)ⁿ, ℓ = √(K_u/Π₀) = 349 kpc : n = 2, k ≈ −4,2 à −8,5 (paroi large), −1,5 à −9,8 (toute la famille) ; n = 3/2, k ≈ −0,5 à −2,9 ; n = 1/2, k ≈ +0,006 à +0,06 ; n = 1 impossible. Naturel ou non : indécidable tant que ℓ n'est pas fixé (k ~ 1e3–1e4 avec √κ). La couche n = 2 coûte 0,6–4,2 σ*²N [C].
- **Q3 — contrôles (n = 2, G < 0).** (a) loi intérieure : OUI [D] (nul où λ = 1) ; (b) fond homogène : OUI ; nucléation des surdensités modifiée de +0,01 à +2,5 Π₀ [C] ; (n < 1 : NON) ; (c) criticité : OUI [D] ; **(d) sélection : NON [N, C]** — paroi d'un groupe de 1,2e13 M☉ de 0,44 à 3,3–3,5 R500, de 5e12 de 2,4 à 3,1–3,4 R500 ; naissance des domaines bloquée dans les halos à cœur (V_crit de 22–36 à > 300 km/s) : tri des naines bouleversé ; (e) ondulations : OUI [D, N] (q̂·∇λ est un flux, pas une tension) ; (f) principe d'équivalence : OUI [D].

## Critères
C1 OUI ; C2 OUI au sens faible (n = 2, G < 0, k d'ordre 1–10 avec ℓ = √(K_u/Π₀)) ; **C3 NON** (sélection).

## Erreurs du protocole (V)
1. G ∝ q² avec G > 0 pousse vers l'intérieur. 2. Signe de ∇·q (sans effet sur la conclusion). 3. q̂·∇λ n'est pas une tension ; seule la variante −Ĝ|∇λ| avec n < 1 serait instable. 4. Les termes croisés de la cohésion ne s'isolent pas du terme en λ³. 5. « Coefficient naturel » mal posé tant que ℓ n'est pas fixé. 6. Le cahier des charges « ne pas agir sur la sélection » est incompatible avec une pression de paroi d'ordre F qui lit le champ propre.

## Verdict
**Défavorable, mais instructif.** Pour la première fois, un terme tient la paroi sans toucher à la loi, au fond, à la criticité ni au principe d'équivalence. Ce qui casse est la sélection : une poussée de paroi assez forte pour tenir la Voie lactée agit sur toutes les parois, y compris à la naissance des domaines. La question devient : un terme de bord peut-il tenir les grandes parois sans empêcher la naissance des petits domaines ni déplacer la frontière des groupes ? (par exemple une dépendance qui s'éteint pour les petits champs ou les parois jeunes) [O].
