# Dossier 1097 — Rapport du vérificateur V

9 décembre 2026. Lu : PROTOCOLE.md, dossier_1096/BILAN.md, gkr_v25.tex (éq. L2 et explications, §causal, §équations, annexes horloge, cœurs et Étage II), et gkr_v22.tex (§causal) pour retrouver la condition ω ≪ c/ℓ_Ψ. **E/ n'a pas été lu.** Le travail est analytique. Les chiffres viennent d'un calcul d'ordre de grandeur fait à la main (ħ = 6,58e-16 eV s, ħc = 1,973e-7 eV m, ℓ_Ψ = 0,5 pc = 1,54e16 m, κ = 0,1 kpc² = 9,5e37 m², v = 150 km/s).

## Q1 — Ce qui est lissé et ce qui ne l'est pas

D'après l'éq. L2 et le texte qui la suit (l. 93), seules trois quantités sont lissées par 𝒲_ℓΨ :
- **g_T = c²DΞ**, à travers la contrainte (1 − ℓ_Ψ²Δ_h)Ξ = Φ_T^II, dont le multiplicateur est Λ ;
- **ρ_𝒲**, la densité lue par la chaleur latente λρ_𝒲σ*² ;
- **K̄**, la courbure lue par la pénalité −(P/2)λ_kh λ K̄².

Les autres quantités ne sont pas lissées :
- **P_c** : la contrainte Λ_ρ̄[|Ψ|² − ρ̄ − Δ_hφ_c] lit le |Ψ|² **brut**, et P_c = −Dφ_c ;
- **Pv** ;
- **X = Pv + λP_c** ;
- **U_u(|X|)** ;
- **la cohésion −(κ/2)4πGλ|DX|²** ;
- **μ_vac, n_vac = −D·Pv** ;
- λ(u), qui ne dépend que du champ local u.

**Réponse : oui, P_c et la cohésion lisent |Ψ|² brut.** C'est cohérent avec la phrase « 4πG P_c est exactement le champ propre de la charge » : ce champ propre est le champ de Poisson exact, qui lit lui aussi la densité brute.

Une tension de rédaction existe. Le paragraphe « Régulateurs » (l. 338) dit : « le lissage doit couvrir les franges d'interférence du condensat, ℓ_Ψ ≫ ħ/mσ ». Lue seule, cette phrase laisse croire que l'Étage II entier ignore les franges. En fait elle ne vaut que pour g_T, ρ_𝒲 et K̄. P_c, au contraire, voit les franges, et c'est précisément ce qui produit le contact.

## Q2 — P_vac ne peut pas écranter le contact

1. **n_vac ≡ 0 est imposé, pas seulement favorisé.** Pv = 0 hors du domaine, donc ∫_domaine n_vac dV = −∮Pv·dS = 0, en comptant au sens des distributions la couche de surface Pv·n̂. Avec l'obstacle n_vac ≥ 0, il en résulte n_vac ≡ 0, y compris sur la paroi. Pv est donc **purement transverse** (D·Pv = 0). Aucun arrangement énergétique ne peut lui donner une partie longitudinale.
2. **P_c est longitudinal.** P_c = −Dφ_c, donc ∇×P_c = 0.
3. **Orthogonalité dans la forme quadratique de cohésion (λ uniforme).** Le terme croisé vaut
   ∫D_iPv_j D_iP_{c,j} = −∫Pv·ΔP_c = ∫Pv·D(ρ − ρ̄) = ∫n_vac(ρ − ρ̄) + bord = 0.
   En Fourier, k²|X_k|² = k²|Pv_k^T|² + λ²|δρ_k|². Pv ne peut qu'**ajouter** une énergie positive, jamais retrancher.
4. **Le cas non borné ne change rien.** Même si n_vac > 0 était permis, n_vac ≥ 0 ne peut pas suivre des fluctuations δρ de signe alterné. Au mieux il compenserait les sous-densités, et en gravitant (masse fantôme). Ce cas sort de la question, qui porte sur les domaines bornés.
5. **Le couplage non linéaire passe par U_u(|X|) et reste négligeable.** Les franges modulent |P_c| d'une fraction ~ λ_dB/r seulement (10⁻²⁰ à 10⁻²³). De plus, la raideur de cohésion de Pv^T, κk², vaut 10⁴⁰ à 10⁴⁵ fois U'' à l'échelle de de Broglie. Pv^T n'y répond donc pas, et même s'il répondait, il ne toucherait pas la partie longitudinale.
6. **Le soutien ne reçoit rien de Pv.** Dans l'équation du condensat, D·S contient D·(D_iD_iPv^T) = 0 : Pv n'apporte rien à Λ_ρ̄.

**Réponse : non. P_vac ne peut ni annuler ni réduire le contact.** C'est une conséquence structurelle (transverse contre longitudinal, plus l'obstacle), et non un résultat numérique.

## Q3 — Indépendance d'échelle et autres termes

**Contact.** On a P_{c,k} = −ik δρ_k/k², donc k²|P_{c,k}|² = |δρ_k|² exactement. Le noyau est une fonction δ, sans facteur de forme et sans coupure dans l'action. Côté équation du condensat :
- S_coh = −4πGκλ³ΔP_c, d'où D·S = 4πGκλ³Δρ ;
- Λ_ρ̄ = −4πGκλ³(ρ − ρ̄) + une partie harmonique (champ moyen, fixée par le bord) ;
- dans l'éq. gp, le potentiel −mΛ_ρ̄ = +4πGκλ³m²|ψ|² + constante.

C'est exactement le g = 4πGκλ³m² de 1096, **le même coefficient à tout k**, du kpc au mm. Les deux inversions de Laplacien se compensent, et c'est pour cela que le résultat est local.

**Autres termes de l'Étage II :**
- **U_u(|X|).** Sa partie quadratique donne Λ_ρ̄ ∝ λ²Δ⁻¹ρ, un noyau en 1/k² : le soutien, à longue portée, d'intensité gravitationnelle. Il donne une diffusion de type Rutherford dont l'amplitude, rapportée à celle du contact, vaut 1/(κq²) ~ 10⁻⁴⁰ (4e-3 eV) à 10⁻⁴⁵ (1,8 eV) : négligeable. Les termes p³/3a₀ et suivants donnent des corrections à trois corps réduites par δp/a₀ ≪ 1.
- **Multiplicateurs.** Λ_ρ̄ ne fait que porter la contrainte de Poisson (déjà compté). μ_vac = 0 et Λ ≃ c²𝒲[n_vac] = 0 dans un domaine borné.
- **Termes lissés.** La chaleur latente est linéaire en ρ_𝒲 : potentiel à un corps, lissé, sans collision. La pénalité ne lit que K̄, qui est lissé. −Pv·g_T couple un Pv transverse à un g_T lissé.
- **Champ d'état u.** λ'(1) = 0 (λ = sin²(πu/2)). Au cœur du domaine, la cohésion ne source donc pas δu au premier ordre : pas d'échange de u au niveau arbre. Il n'y en a que dans les parois, de volume négligeable.

**Réponse : oui, le coefficient de contact est indépendant de l'échelle.** Aucun autre terme ne crée de collisions notables ni ne modifie celles-ci à petite échelle.

**Remarque.** L'action est une théorie de champ classique. Le terme quartique local produit alors une cinétique d'ondes à quatre ondes, renforcée par l'occupation (amplification de Bose). La section σ = 8πa² « sans amplification de Bose » de 1096 est donc l'estimation prudente.

## Q4 — Domaine de validité

**Échelles des collisions (v = 150 km/s) :**

| m (eV) | E = ½mv² (eV) | ω = E/ħ (s⁻¹) | q = mv/ħ (m⁻¹) | λ_dB | ω/(c/ℓ_Ψ) | qℓ_Ψ |
|---|---|---|---|---|---|---|
| 4e-3 | 5e-10 | 7,6e5 | 10 | 0,6 m | 4e13 | 1,6e17 |
| 1,8 | 2,3e-7 | 3,4e8 | 4,6e3 | 1,4 mm | 1,8e16 | 7e19 |

**Couplage fort khronométrique.** M_sc ≃ 4e15 GeV = 4e24 eV (annexe horloge). Les collisions ont qħc ≤ 1e-3 eV et E ≤ 2e-7 eV, soit plus de 27 décades en dessous. On reste aussi très sous le seuil de paires (E/mc² ~ 1e-7) et en régime non relativiste (v/c = 5e-4). **Satisfait.**

**La condition ω ≪ c/ℓ_Ψ.** Elle ne figure plus dans la v25. Elle était écrite dans la v22, §causal, paragraphe « Étage II » : « En phase polarisable, l'élimination de l'Étage II donne à l'horloge une inertie non locale […] Hors de son domaine de validité, elle cesse de s'appliquer […] : la réduction quasi statique suppose ω ≪ c/ℓ_Ψ ». Le rapport V du dossier 1090 la range parmi les résultats qui dépendent de ℓ_Ψ.
- **Ce qu'elle vise.** Le **secteur d'horloge réduit** : l'élimination de Ξ, Λ et g_T, lissés à ℓ_Ψ, pour obtenir une équation effective de l'horloge.
- **Ce qu'elle ne vise pas.** La contrainte P_c ni la cohésion. Ces deux-là ne contiennent pas ℓ_Ψ ; la contrainte P_c est une équation de Poisson pour la charge, du même statut que le Poisson newtonien de la limite non relativiste.

Appliquée à tort aux collisions, cette condition serait violée de 13 à 16 décades, et le verdict serait NON. Appliquée correctement, elle ne les concerne pas.

**Instantanéité.** Dans l'action, l'Étage II n'est pas une approximation quasi statique : il n'a par construction aucune dérivée temporelle (contraintes elliptiques sur Σ_T). La v25 ne lui donne **aucune** limite de fréquence ni de longueur. Pour un contact de portée nulle, la seule condition physique de l'interaction instantanée est v ≪ c, qui est satisfaite.

**Réponse : oui, la description est valide dans le domaine déclaré.** Cette validité repose sur un postulat implicite : des rotors sans inertie propre, en équilibre instantané jusqu'à ω ~ 10⁸ s⁻¹ (voir Q5).

## Q5 — Postulats à écrire dans l'article (statut P)

1. **P_c n'est pas lissé.** La contrainte Λ_ρ̄ et la cohésion lisent |Ψ|² brut jusqu'à l'échelle de de Broglie, contrairement à g_T, ρ_𝒲 et K̄. C'est un vrai choix :
   - un P_c lissé par 𝒲_ℓΨ ne changerait les observables galactiques que de (ℓ_Ψ/r)² ;
   - il réduirait σ d'un facteur |W_q|² ~ (qℓ_Ψ)⁻⁴ ~ 10⁻⁷⁰ à 10⁻⁸⁰, c'est-à-dire qu'il supprimerait toute collision.

   La justification à écrire est : « 4πG P_c est le champ propre exact ». Il faut aussi corriger la phrase du paragraphe « Régulateurs » (l. 338) : « le lissage (de g_T, ρ_𝒲, K̄) doit couvrir les franges », en précisant que P_c et la cohésion ne sont pas lissés.
2. **Milieu de rotors continu.** Le milieu n'a ni granularité ni longueur de corrélation propre au-dessus de l'échelle de de Broglie. κ est calibré (statut A) aux échelles galactiques (√κ ≈ 300 pc) et extrapolé sans changement sur environ 21 à 22 décades, jusqu'au mm–m.
3. **Équilibre instantané des rotors.** Les rotors n'ont pas de fréquence de relaxation propre : ils restent en équilibre jusqu'à ω ~ 10⁶–10⁸ s⁻¹. C'est implicite dans le choix d'un Étage II sans dérivée temporelle ; il faut l'énoncer.
4. **Portée de ω ≪ c/ℓ_Ψ (clarification, pas un postulat).** Si cette condition est réintroduite, préciser qu'elle porte sur la réduction quasi statique de l'horloge (secteur lissé) et non sur la contrainte P_c ni sur la cohésion.

Ce qui est en revanche **démontré (D)** à partir de l'action telle qu'écrite :
- le contact est local, de coefficient indépendant de l'échelle ;
- P_vac ne l'écrante pas (Q2) ;
- l'interaction tombe très au-dessous de M_sc.

## Verdict

**OUI.** Dans l'action v25 telle qu'écrite :
- P_c et la cohésion lisent |Ψ|² brut ;
- le contact 4πGκλ³m² a le même coefficient à toute échelle ;
- P_vac, purement transverse dans un domaine borné, ne peut pas l'écranter ;
- les collisions restent très au-dessous du couplage fort ;
- la seule condition de fréquence connue (ω ≪ c/ℓ_Ψ, v22) porte sur la réduction d'horloge, pas sur ce secteur.

Le résultat repose sur un postulat résiduel à nommer dans l'article (statut P) : P_c non lissé, porté par un milieu de rotors continu et instantané jusqu'à l'échelle de de Broglie. Sans ce postulat (P_c lissé à ℓ_Ψ), le verdict serait NON. L'observation ne tranche pas entre les deux formulations.
