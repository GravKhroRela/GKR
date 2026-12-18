# 1204 — E : analyse (voie A, le soutien comme mode de la métrique)

Code : e1204.py (sympy). Énergie par mode de Fourier, statique, jauge newtonienne, κ = k²/8πG :
E_k = κ[2φψ − ψ² − (α/2)φ²] + Sφ + Tψ, S = source de densité d'énergie, T = 3p (pression isotrope) ; α = terme khronométrique (β = λ = 0), α = 0 en RG.

## Q1 [D] — la RG contient un « soutien » de raideur exactement 1/8πG
Équations : ∇²ψ = 4πGρ (contrainte hamiltonienne), ∇²(φ − ψ) = 12πG p, d'où ∇²φ = 4πG(ρ + 3p) (Tolman).
Sur la solution (α = 0) : **E = −(1/8πG)∫(∇φ)² + (1/8πG)∫(∇σ)², σ = φ − ψ** (résidu sympy 0).
Le glissement σ porte une énergie positive de coefficient exactement 1/8πG, opposée à l'énergie newtonienne du potentiel φ. **C1 : OUI.**

## Q2 [D] — conditions pour qu'une charge l'occupe
Charge couplée par ρ_c(aφ + bψ) (a : densité d'énergie, b = 3p/ρ_c), baryons a = 1, b = 0.
- G_N = G/(1 − α/2).
- Interaction charge–baryons (unité = newtonienne avec G_N) : **a + b**.
- Énergie propre de la charge (unité = newtonienne avec G_N) : **δ = a² + 2ab + αb²/2**.
- (i) et (ii) : a + b = 1 et δ = 0 ⇔ **b² = G_N/G**. En RG (α = 0) : **a = 0, b = 1** (ou a = 2, b = −1, non physique).
Lecture : la charge n'a pas de densité d'énergie et toute sa masse active vient d'une pression p_c = ρ_c/3. Son champ est alors un pur glissement (ψ_c = 0, φ_c = Φ_c) : δ = 0 exactement, avec le coefficient de la RG, sans réglage. **C2 : OUI, sous cette condition.**

## Q3 [D] — le prix
Avec a + b = 1 :
- masse inerte (ρ + p) / masse active (ρ + 3p) = 1 − 2b/3 ; à δ = 0 en RG : **1/3**. Le principe d'équivalence de la charge (masse inerte = masse grave, 1061) est violé d'un facteur 3.
- masse vue par les lentilles (φ + ψ) / masse dynamique (φ) = 1 − b(2 − α)/4 ; à δ = 0 en RG : **1/2**. La charge courbe la lumière deux fois moins qu'elle n'attire les étoiles (γ_charge = 0 au lieu de 1).
- Khronon (α ≠ 0, δ = 0 imposé) : α = 0,1 → inertie 0,32, lentille 0,51 ; α = 1 → 0,057 et 0,65 ; α = 1,9 → inertie −1,98 (négative), lentille 0,89. Aucun α ne rend à la fois l'inertie et la lentille correctes ; le rapprochement de la lentille exige G_N/G ≫ 1 et donne une inertie négative.
**C3 : NON.**

## Q4 [D/I] — Tolman–Laue
Une pression sans densité d'énergie n'est pas en équilibre par la seule gravité (∇p = −(ρ + p)∇φ ≈ 0 au premier ordre : p uniforme). Pour suivre le profil de la loi, il faut une force non gravitationnelle (les rotors), dont la contrainte, à T^μν total conservé, compense celle de la charge (Laue : ∫T^ij = 0 pour un système statique isolé). La source totale du glissement s'annule alors en moyenne, et le champ lointain d'un système isolé n'a pas de monopôle de glissement : le soutien ne peut pas porter un flux additif au-delà du système. Seule échappatoire : une paroi qui tient la contrainte (domaine borné), ce qui renvoie au problème ouvert de la tenue de la paroi (1114) [I].

## Q5 [Ca] — variante khronométrique
δ = 0 se ramène bien à un nombre pur, b² = G_N/G = 1/(1 − α/2) : la hiérarchie 10⁻⁶⁰ disparaît. Mais Q3 montre que le prix (inertie, lentille) ne se corrige pas par α ; et les bornes post-newtoniennes des théories khronométriques imposent α petit (à vérifier par V : α₁^PPN en fonction de α pour β = λ = 0). **C4 : PARTIEL** (nombre pur oui, viable non).

## Q6 [I] — observations
Les lentilles faibles autour des galaxies isolées prolongent la RAR dynamique sans décalage notable (Brouwer et al. 2021, A&A 650, A113, doi 10.1051/0004-6361/202040108 ; Mistele et al. 2024, JCAP 04, 020, doi 10.1088/1475-7516/2024/04/020). Une charge qui ne lentille qu'à moitié abaisserait la RAR des lentilles nettement sous la RAR dynamique dans le régime de faible accélération, où la charge domine. À chiffrer, mais l'ordre de grandeur (facteur ~2 sur la partie non baryonique) est exclu.

## Verdict E
C1 OUI, C2 OUI sous condition, C3 NON, C4 PARTIEL. **La voie A ne dérive pas δ = 0.** La RG fournit exactement la raideur voulue (l'énergie du glissement), mais une charge ne peut l'occuper qu'en étant une pure pression : elle aurait une inertie trois fois trop faible, ne courberait la lumière qu'à moitié, et sa contrainte devrait être tenue par un autre milieu.

Parallèle : la forme δ = 1 − b²(1 − α/2), quadratique en un couplage, rappelle δ = −(1 − λ)² de 1200 (à ne pas identifier sans calcul).
