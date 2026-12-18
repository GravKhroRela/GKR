# 1209 — E : relaxation vers le point marginal

Code : e1209.py. ζ = U''_pol(0)/(4πG), ε = ζ − 1.

## Q1 [D, N] — ζ = 1 est le seuil, fixé par l'autogravité
- ζ < 1 : champ spontané sans source a_sp ≈ |ε| a0 (1,0126e-2 pour ε = −1e-2 ; 1,0013e-3 pour −1e-3) ; énergie du vide négative (1205).
- ζ > 1 : la loi de Milgrom disparaît sous g_N ≈ ε² a0 (pente locale 0,75 atteinte à 7,4e-7, 7,6e-5, 9,2e-3 a0 pour ε = 1e-3, 1e-2, 1e-1).
- Le seuil est ζ = 1, c'est-à-dire le point où le soutien égale l'autogravité −q²/8πG : **il est fixé par G, pas par les rotors.** Un mécanisme qui amène le milieu à son seuil d'instabilité produit donc U''_pol(0) = 4πG sans que les rotors « connaissent » G. **C1 : OUI.**

## Q2 [D, N] — thermostat thermique : NON pour un déficit d'ordre un
Avec un déficit nu d et la contribution thermique (1205), la courbure totale s'annule en T* = d/(3 ln 2) (vérifié : F''(0) ~ 1e-7). Mais à T*, la loi change de pente aux faibles accélérations : les rotors d'écart Δ < T sont lissés, la partie cubique est remplacée par une partie analytique, et **a ∝ g_N^{1/3}** au lieu de g_N^{1/2} :
| d | T* | pente à g_N = 1e-6 / 1e-4 / 1e-2 a0 |
|---|---|---|
| 1e-3 | 4,8e-4 | 0,353 / 0,452 / 0,526 |
| 1e-2 | 4,8e-3 | 0,334 / 0,350 / 0,480 |
| 1e-1 | 4,8e-2 | 0,333 / 0,335 / 0,370 |
Tully–Fisher (pente 0,5) est perdu sous g_N ≈ (6T*)² a0. Le thermostat n'est admissible que pour d ≲ 1e-3 : il ne peut pas expliquer une égalité d'ordre un. **C2 : NON.** Leçon générale : **tout mécanisme qui agit sur le spectre des écarts des rotors (température, épuisement des petits écarts) paie la compensation d'un déficit d par la perte de la loi sous g ≈ (2d)² a0** ; la relaxation doit agir sur l'amplitude globale (densité ou couplage des rotors), qui change ζ sans changer la forme.

## Q3 [D, N] — relaxation auto-organisée : OUI, pour tout ζ_∞
Modèle : dζ/dt = −γ(ζ − ζ_∞) + κ(1 − ζ)₊² (la raideur décroît vers sa valeur nue sans polarisation ; elle croît quand le milieu se polarise spontanément, a_sp = (1 − ζ)a0). Point fixe unique et stable : **ε* = −√((1 − ζ_∞)γ/κ)**, quels que soient ζ_∞ ∈ [0 ; 0,99] et la condition initiale (0,2 ou 1,5) ; contrôle numérique à quelques % près de la formule (ex. κ/γ = 1e6, ζ_∞ = 0 : ε* = −1,00e-3). La raideur se fixe à 4πG à √(γ/κ) près, pour une valeur nue quelconque. **C3 : OUI**, à condition que κ ≫ γ.

## Q4 [Ca, I] — signature
Le résidu est du côté instable : **un champ de polarisation spontané universel a_sp = |ε*| a0**, qui agit partout comme un champ extérieur faible. Au-dessous de g ≈ a_sp, la loi devient quasi linéaire. Les lentilles faibles prolongent la RAR en √ jusqu'aux plus faibles accélérations mesurées, d'où |ε*| ≲ 1e-3 et **κ/γ ≳ 1e6 (1 − ζ_∞)**. Prédiction : un plancher universel d'accélération ~|ε*|a0 aux très grands rayons (ordre de grandeur, direction et cohérence du champ spontané à étudier).

## Q5 [I, O] — ingrédient microscopique
Il faut que la polarisation augmente l'amplitude globale du milieu (densité de rotors actifs ou couplage) et qu'en son absence cette amplitude décroisse lentement. Le modèle actuel ne contient pas ce mécanisme : l'amplitude (A dans la note V27, la normalisation de U₁) y est un paramètre fixe. Pistes : rotors créés ou activés par le champ de la charge (peuplement du doublet J_c/15), densité de rotors liée à la densité du condensat. **Ouvert.**

## Verdict E
**CONDITIONNEL.** Le seuil ζ = 1 est fixé par G (C1) ; une relaxation de l'amplitude du milieu vers son seuil d'instabilité explique l'égalité pour toute valeur nue (C3), avec un résidu observable (champ spontané universel ≲ 1e-3 a0) ; un thermostat ou toute action sur le spectre des écarts échoue (C2). Il manque le mécanisme microscopique de raidissement par la polarisation (Q5).
