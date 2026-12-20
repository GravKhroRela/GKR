# 1273 — BILAN : le théorème d'Anderson polaire traduit dans la GKR

20 décembre 2026. E : E/e1273.py (coefficients), e1273_b.py et e1273_c.py (bornes par le critère des 99 %). V : V/v1273_calc.py, v1273_anderson.py ; E/ jamais lu par V.

## Verdict

Le dictionnaire de l'hélium 3 tient : **l'étiquette de couche est |p_z|, et l'axe des brins de l'aérogel est la normale de l'horloge** [D/I]. Le champ des baryons ne déplace pas la criticité, à toute amplitude [D]. Une perturbation qui conserve l'étiquette, respecte le renversement du temps dans chaque couche et conserve ∫N dξ/ξ est sans effet (condition suffisante) [D]. Les perturbations qui remplissent le nœud (décalage ±h, décalage Doppler, mélange des couches) rendent le vide sous-critique ; celles qui ne retournent que les couches d'énergie inférieure à leur échelle laissent la loi exactement intacte tant que le gap induit y dépasse cette échelle [D, C].

## Résultats

1. **Dictionnaire [D/I, E et V]** : Δ = |n·m|/3 = Δ_P|k̂·m̂| ; la couche réunit les tranches ±p_z. Dans le rotor S = (d, z), z selon la normale aux tranches est la composante polaire et m la normale de l'horloge ; le champ y, tangent, est transverse, isotrope dans la tranche. L'horloge joue le rôle des brins nématiques ; la v28 le disait déjà à sa façon (« la norme vient de l'horloge »).
2. **Protection [D, E et V]** : P0 (champ de paires uniforme) n'ajoute qu'un terme linéaire à F et laisse K(0) inchangé.
3. **Décalage ±h (P2) [D, C]** : K(0) = 1 − 3h exactement, ε_G = 6h > 0. Effet à seuil : seules les couches d'énergie E < h sont retournées, si bien que la loi est exactement intacte pour y > h, soit g_b > 36 h² a₀ (V) ; borne par le critère des 99 % à 4×10⁻⁵ a₀ : h ≤ 1,07×10⁻³ ≈ y₀ (E), contre 2,2×10⁻⁵ par la seule borne |ε_G| ≤ 1,3×10⁻⁴.
4. **Décalage Doppler (P3) [D, C]** : forme fermée exacte (V) ε_G = (2/π) arccos[(1 − r²)/√((1 + r²)² − 4r² cos²β)], r = 3v, β angle entre v et l'axe ; ≈ (12/π) v sin β (E et V, à 3×10⁻⁵). Nul exactement le long de l'axe tant que v < 1/3 : un décalage qui respecte l'axe des brins est protégé. Densité d'états induite : N_F v_s/c d'Autti et al. 2020, retrouvée exactement (V). Borne : v ⊥ m ≤ 1,16×10⁻³ ≈ y₀ par le critère des 99 % (E), contre 3,4×10⁻⁵ par |ε_G|.
5. **Mélange des couches (P1) [P]** : le coefficient dépend de la forme du noyau. Pôle élargi (E) : K(0) = 1 − 3Γ arctan(1/3Γ), ε_G ≈ 3πΓ, borne par le critère des 99 % Γ ≤ 1,5×10⁻⁴. Forme d'Abrikosov–Gor'kov (V) : ε_G ≈ (12Γ/π)[1 + ln(1/3Γ)], borne |ε_G| : Γ ≤ 2,7×10⁻⁶, la borne par la loi profonde n'étant que 2,15 fois plus large. Si le mélange transporte l'amplitude de paire (cas d'Anderson, V), la densité finie à énergie nulle déclenche une polarisation spontanée (sur-critique), Γ ≲ 7,9×10⁻⁷ [N, P]. Dans tous les cas, P1 est la menace la plus sévère, la seule sans effet de seuil.
6. **Contrôle (P4) [C]** : ε_G = −ε/3 pour N = 3ξ(1 + εξ) ; exposant de réponse 1/(p + 1) pour N ∝ ξ^p (pentes 0,6667 ; 0,5000 ; 0,400), valable pour 0 < p < 2 seulement : au-delà il sature à 1/3 (V), comme le dit déjà la v28 (« 0 < p < 2 »).

## Points à signaler

- **Critère du protocole** : la borne |ε_G| ≤ 1,3×10⁻⁴ suppose un écart constant à la criticité ; pour les perturbations à seuil (h, v, température), elle est 30 à 50 fois trop sévère. Le bon critère est la loi elle-même au champ le plus faible (dossier 1272).
- **P1** : la forme du noyau n'est pas fixée par la GKR ; le dictionnaire du mélange (courbure du feuilletage ? gradients ?) reste à établir [O].

## Lecture pour la GKR [I]

- Protégés : le champ des baryons, uniforme sur les couches ; tout ce qui respecte l'axe de l'horloge (décalage le long de la normale).
- À seuil, sans danger tant que leur échelle reste sous y ≈ (1/6)√(g_b/a₀) : décalages ±h, décalage Doppler transverse, température des couches.
- Menace sans seuil : le mélange des couches. Candidat dans la GKR : la courbure ou l'inhomogénéité du feuilletage, qui mélangerait les projections sur la normale. À chiffrer.
- Le mouvement d'une galaxie par rapport au feuilletage relève de P3 si sa vitesse a une composante transverse à la normale dans l'espace interne ; la conversion en unités de couches demande l'échelle E_c et une impulsion de référence [O].
