# 1232 — BILAN : la paroi à l'école des supraconducteurs et des superfluides

19 décembre 2026. Protocole écrit avant calcul ; V indépendant (`V/V_1232.md`, scripts v1–v4), relu par E. Aucun dossier E/ lu par V. Références vérifiées en ligne (Gor'kov 1959, Clogston 1962, Zwierlein et al. 2006, Partridge et al. 2006, Shin et al. 2006 et 2008, De Silva & Mueller 2006, Schirotzek et al. 2009, Kopnin & Sonin 2008).

## Verdict
Les modèles mûrs ne fournissent pas l'ingrédient qui tient la paroi ; aucune combinaison des pistes ne satisfait le cahier des charges [D]. Ils disent où il doit être.

1. **Gaz de Fermi polarisé en piège (la leçon la plus utile) [D, Ca]** : coexistence et équilibre mécanique sont la même condition (égalité des pressions, Gibbs–Duhem, approximation de densité locale, deux nombres conservés). Un gain porté par un milieu mobile tient une interface pourvu que ce milieu ait une pression. Modèle retrouvant h_c/μ ≈ 0,95 et polarisation critique ≈ 0,36 (Shin et al. 2008). La GKR a l'approximation locale, les nombres conservés et le « Zeeman », mais aucune pression : ni dans la phase polarisée (charge froide, τ < 0,03 ⇒ ≤ 0,15–0,5 Π₀), ni dans la phase non polarisée (poussière) ; et la charge extérieure est attirée dans le domaine au lieu d'en être exclue. Régime dominé par la tension.
2. **Bon ensemble (charge fixée par Gauss) [D, N]** : activer les rotors coûte [λ𝒱(q) + λ(2−λ)q²/2]/4πG ≥ q²/8πG (le soutien annule une attraction) ; aucune énergie de condensation à champ nul (𝓕(0, u) = 0). Une énergie de condensation uniforme propre aux rotors est bornée à 0,46 Π₀ par le fond. La phrase de la v27 « 8 à 20 fois » est juste en substance (8–23) mais mélange deux ensembles : phrase corrigée prête.
3. **Gor'kov [D, N]** : la cohésion donne K_eff = π²κλ²(1−λ)q²/4πG, nulle en champ nul mais 10⁻⁴ (naines) à 10⁻⁶ (paroi) de K_u, et de forme ψ⁴|∇ψ|² (pas Ginzburg–Landau). Leçon : chez Gor'kov, ce n'est pas la raideur qui s'éteint près de T_c, c'est le contraste ; celui de la GKR est fixe (premier ordre). Une raideur ∝ q² supprimerait la part K_u au-delà de r_ex (pas de pression de Laplace dans le vide) mais laisserait F ≥ 0,55–4,1 Π₀ et changerait le tri des naines en seuil de taille.
4. **Relation de 1173** : équivaut exactement à K_u = (3π²/4)κε_Λ (2/27 = 2⟨Δ²⟩), d'où ℓ² = (π²/2)κΩ_Λ/α : raideur liée à l'énergie du vide, indépendante du champ [D pour l'équivalence ; I pour la lecture ; O pour l'origine].
5. **Pauli : piste vide [D, N]** : théorème variationnel sur la réalisation à quatre états (E_bloqué ≥ E_libre pour tout couplage ; 20 000 tirages) ; Π reste un terme d'horloge posé ; sa relaxation ressemble à une expulsion de flux [I].
6. **Bonus [D, N]** : le gap de Kopnin & Sonin 2008 au point de Dirac, Δ₀ = ξ_m(λ²−1)/2λ, et T_c ≈ ξ_m(λ−1)/2 ln 2, coïncident exactement avec y₀ = (λ²−1)/6λ (ξ_m = 1/3) et Δ/T_c → 2 ln 2 de l'annexe « Point critique de Dirac » : confirmation par la littérature.

## Ce qui manque [D pour le diagnostic, O pour la solution]
Une interface du premier ordre tient quand chaque côté a une réserve qui ne s'élimine pas. Il manque (a) une pression de volume ≳ 1,6–15 Π₀ dans la paroi, portée par un composant qui lit λ, n'est pas la charge froide de la loi et reste lié ; ou (b) une énergie de condensation propre aux domaines, présente sans charge, absente du fond, au-delà de 0,46 Π₀. Dans les deux cas un milieu nouveau.

## Pour la v27 (en attente d'accord)
Phrase corrigée « 8 à 23 fois » ; confirmation Kopnin & Sonin (kopnin2008 déjà en bibliographie) ; éventuellement la relation K_u = (3π²/4)κε_Λ [I].
