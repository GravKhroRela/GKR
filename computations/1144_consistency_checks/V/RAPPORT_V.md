# Dossier 1144 — Rapport du vérificateur V

11 déc. 2026. V a travaillé seul, sans lire le dossier E. Sources lues : PROTOCOLE.md, article `gkr_v26_2.tex`, BILAN de 1096, 1111, 1113, 1114, 1117, 1133 et 1136, outils de 1102/V, 1104/V et 1114/V. Tous les scripts sont dans V/ et ont été lancés avec `python3 -I`.

## Synthèse

| Point | Verdict |
|---|---|
| C. Budget SPARC, RAR | **COHÉRENT** (le 169/175 demande une précision) |
| D. Champ faible | **À CORRIGER** (mineur : formulation de α1, deux phrases à ajouter) |
| E. Fenêtre de α avec u_k et K_u | **COHÉRENT** |
| F. Fenêtre de m | **À CORRIGER** (borne haute obsolète l. 80, résumé et §Galaxies) |
| G. Affleck–Dine dans la fenêtre | **À CORRIGER** (de fond pour le secteur primordial : avec |Ψ|¹⁰/M⁶, il faut M_UV ≈ 40–130 M_P réduite) |

---

## C. SPARC — COHÉRENT

**Budget de charge** (`c_sparc_budget.py`, `c_variants.py`, `c_layer.py` ; sorties `out_c_*.txt`)

Hypothèses :
- Baryons des rotmod avec Υ_d = 0,5, Υ_b = 0,7, et M_b = Υ L[3.6] + 1,33 M_HI (table MRT).
- Halo hérité : relation SHMR de Kravtsov 2018 (×1 et ×2), concentration de Dutton–Macciò 2014, charge = 0,84 NFW, paroi à 12,55 ρ̄.
- Masse fantôme au dernier point : M_ph = R² ψ_ph(g_b)/G.

Résultats :
- **Charge totale du domaine ≥ M_ph : 175/175**, pour ×1 comme pour ×2, et aussi avec M_b tiré de V_bar(R_last). Le rapport M_ph/M_dom vaut 0,10 en médiane, 0,22 au 90ᵉ centile et 0,51 au maximum : la marge est d'un facteur 2 au moins.
- Le chiffre 169 ne vient donc pas de l'inventaire. On le retrouve dans deux cas :
  - **en tenant compte de la couche de K_u** : le dernier point est dans la zone pleinement polarisée (R_last ≤ r_b = r_ex e^{−Δ}, Δ = c(V) V_∞/V) pour **169/175 galaxies (×1)** et 171/175 (×2). Les galaxies hors zone sont six naines de V ≤ 40 km/s : CamB, D564-8, F563-V1, F574-2, PGC51017, UGC07577 ;
  - par coïncidence, avec une paroi à ~2000 ρ̄ (×1), un cas non physique.
- Si l'on exige la charge héritée *à l'intérieur* de R_last, on tombe à 48/175 (×1) et 135/175 (×2). Ce n'est pas le critère de la v26, où la charge se redistribue dans tout le domaine.

**Correction recommandée (précision, §Relation d'accélération radiale)** : remplacer « la charge suffit pour 169 galaxies sur 175 » par :
> « l'inventaire du domaine couvre la masse fantôme au dernier point mesuré pour les 175 galaxies (marge ≥ 2) ; pour 169 d'entre elles (171 avec un inventaire doublé), ce point est aussi en deçà de la couche où λ < 1, les six autres étant des naines de V ≲ 40 km/s ».

Rappel : le résultat reste conditionnel au problème de paroi libre de 1114, comme tout ce qui suppose la loi jusqu'à r_ex. Les rayons de SPARC (≤ 110 kpc) sont toutefois bien en deçà.

**RAR** (`c_rar.py`). Coupes de Lelli 2017 (Q < 3, i ≥ 30°, δV/V < 0,1), soit 2696 points (l'article en compte 2693 ; l'écart vient des coupes de détail) :
- loi : biais −0,0116 dex, dispersion 0,1325 dex ;
- MOND « simple » : −0,0006 et 0,1327.

On retrouve exactement −0,012 / 0,133 et −0,001 / 0,133. Ces statistiques ne dépendent que de la loi algébrique g = g_b + ψ_ph(g_b), inchangée en v26, et pas de la v26 elle-même (inventaire, K_u, domaines). La loi de champ de 1121 ne modifie la RAR qu'à l'intérieur des disques, et la phrase de l'article sur la RAR porte sur la loi algébrique. Rien à changer.

## D. Champ faible — À CORRIGER (mineur)

**α1** (`de_numbers.py`). Shao & Wex 2012 donnent, à 95 %, −3,5×10⁻⁵ < α̂1 < 3,3×10⁻⁵.
- Pour α ∈ [3, 6]×10⁻⁶ : α1 = −1,2 à −2,4×10⁻⁵, dans l'intervalle, à 34 % puis 69 % de la borne négative.
- La borne seule donne α < 8,75×10⁻⁶. Elle est moins forte que α < 6×10⁻⁶ (Gupta et al. 2021, rayonnement dipolaire), ce qui est cohérent avec la table de l'annexe. V n'a pas pu vérifier le chiffre de Gupta et al. (pas de web).
- Réserve : α̂1 est la version en champ fort. L'identifier à α1 = −4α suppose des sensibilités négligeables, ce que fait l'analyse complète de Gupta et al.

**Correction** (§Champ faible, l. 221) : « α1 = −4α, très sous les bornes » est exagéré à α = 6×10⁻⁶ (facteur 1,5). Écrire :
> « α1 = −4α = −(1,2–2,4)×10⁻⁵, sous la borne des pulsars binaires (−3,5×10⁻⁵ < α̂1 < 3,3×10⁻⁵ à 95 %, Shao & Wex 2012) »

et ajouter la référence (L. Shao, N. Wex, CQG 29, 215018, 2012).

**Densité locale de charge** (froide, au repos dans le référentiel galactique, couche du disque comprise) :
- Couche : Σ_c = 21–27 M⊙/pc² (1113), demi-épaisseur 0,25–0,35 kpc, à quoi s'ajoute la partie ronde (~0,008). Un contrôle par (ν⊙ − 1)ρ_b avec ν⊙ = 1,61 donne la même chose.
- Résultat : ρ_c ≈ 0,04–0,07 M⊙/pc³, soit 2,6–4,7×10⁻²¹ kg/m³ ou 1,4–2,6 GeV/cm³. C'est 4 à 7 fois la densité usuelle de matière sombre locale, ce qui est cohérent avec l'excès de K_z de 1113.
- Effet dans le Système solaire : une accélération radiale supplémentaire (4π/3)Gρr de 2×10⁻¹⁹ m/s² à la Terre et de 1,9×10⁻¹⁸ m/s² à Saturne. C'est le même ordre que les 3×10⁻¹⁸ de l'article.
- Bornes planétaires (Pitjev & Pitjeva 2013, ρ < 1,1–1,4×10⁻²⁰ g/cm³) : **marge de 2 400 à 3 000**. La focalisation gravitationnelle d'une charge au repos traversée à 229 km/s est négligeable (facteur 1,03 à 1 UA).
- C'est COHÉRENT. Suggestion : ajouter la phrase « densité locale de charge ≈ 0,04–0,07 M⊙ pc⁻³, ~2×10³ fois sous les bornes planétaires ». Elle peut aussi servir de base au calcul « Ca, à refaire ».

**Binaires larges** :
- La théorie prédit une réponse newtonienne. Les séparations (≤ 0,1 pc) sont sous le lissage ℓ_Ψ = 0,5 pc, et le système n'a pas de charge propre.
- La charge locale uniforme n'ajoute qu'un terme de marée de (4π/3)ρs³/M ≈ 2×10⁻⁷, 2×10⁻⁵ et 2×10⁻⁴ à s = 0,01, 0,05 et 0,1 pc. Il est absorbé dans la marée galactique, et il est 10³ fois sous le signal MOND (~20 % en vitesse).
- Situation observationnelle, de mémoire de V (pas de web) :
  - Banik et al. 2024 et Cookson 2024 trouvent du newtonien et excluent MOND ;
  - Chae 2023–2024 et Hernandez et al. 2023–2024 trouvent un gain de type MOND au-delà de ~2–3 kAU.
- La prédiction est tranchée et compatible avec le premier camp. Si le second camp était confirmé, la GKR serait réfutée localement. C'est COHÉRENT.
- Suggestion : écrire explicitement dans §Champ faible « les binaires larges sont newtoniennes à ≲10⁻⁴ près : test direct, compatible avec Banik et al. 2024 et Cookson 2024, contraire à Chae et Hernandez ».

## E. Fenêtre de α avec u_k et K_u propres aux domaines — COHÉRENT

- **Stabilité du fond (α ≳ 7,6×10⁻⁷)**. Elle porte sur les grandes bulles. Le coût de gradient de K_u y est un terme de surface, en (ℓ_K/R)², positif, qui tend vers 0 quand R grandit. La borne est inchangée, et K_u ne peut que la renforcer à taille finie.
- **Non-percolation**. Les seuils de naissance, de coexistence et de retour (25,1 / 12,55 / 6,3 ρ̄) sont des limites de volume. Ils sont reproduits (`de_numbers.py`) : 25,06 à z = 0, 10,04 à z = 1, 7,9 à grand z, coexistence 5,02 à z = 1. Avec K_u, polariser un pont filamentaire de rayon w coûte un gradient ~K_u(2,4/w)². La longueur ℓ_K = (K_u/ρσ*²)^½ vaut 0,5–0,8 Mpc à 5–12,5 ρ̄, du même ordre que les rayons des filaments (lissage de 0,4–1 h⁻¹ Mpc). Comme un champ u_k par domaine s'annule au bord de son domaine, toute jonction de domaines doit payer ce gradient. La force de chaleur latente σ*²∇λ vide aussi les ponts de leur charge, au profit des domaines. Les seuils effectifs des ponts montent donc d'un facteur ~1 + (2,4ℓ_K/w)². La borne α ≳ 2,4–3×10⁻⁶, obtenue sans K_u, est **conservatrice**.
- Remarques (I), qui ne changent pas le verdict :
  - (a) La borne est fragile vers z ≈ 1,5–3. Pour un seuil de percolation de 5 ρ̄, il faudrait α ≥ 3,3×10⁻⁶ à z = 1,5 et 3,7×10⁻⁶ à z = 3. L'argument de l'article (contrainte venant de z ≈ 1–1,5) suppose que les seuils de percolation d'Einasto (z = 0) baissent avec z, ce qui est plausible (toile moins contrastée) mais non chiffré. Le choix α = 3×10⁻⁶ est au bord. K_u fournit justement la marge.
  - (b) Le texte principal (l. 73 : « demande α ≳ 3×10⁻⁶ ») et la table (« 2,4–3×10⁻⁶ ») peuvent rester tels quels. On peut ajouter en annexe : « le coût de gradient de K_u (ℓ_K ≈ 0,5 Mpc) relève les seuils des ponts filamentaires : la borne est conservatrice ».

## F. Fenêtre de m — À CORRIGER

Recensement :

| Borne | Valeur | Origine | Statut |
|---|---|---|---|
| Forêt Lyman-α | ≳ 2×10⁻²⁰ eV | obs. | tient |
| Thermalisation (spirale, 300 kpc) | ≳ 2,4–2,9×10⁻³ eV | 1096, Ca (localité P) | tient |
| Thermalisation (naine) | ≳ 4×10⁻³ eV | 1096 | tient |
| Cœur collisionnel pour les quanta chauds | ≳ 4,6–5,9×10⁻³ → 6×10⁻³ eV | 1111 | tient |
| Fuite plus courte que l'âge | ≲ 1,2×10⁻² eV (5–12 Gyr à 1,5×10⁻²) | 1111 | tient |
| Poussée du flux de chaleur ∝ m⁵ | barre ~10⁻², satellite type GNM 5,6–6,2×10⁻³ eV : fenêtre « presque fermée » | 1117 | tient |
| Condensation de la charge des groupes | ≲ 1,8 eV | 1096, CONS | **tombée** (1133) |
| Dégénérescence au bord, lentilles à 300 kpc | ≲ 3,4–4,5 eV | 1136, obs. | tient |
| Montée à 10–300 eV | ouverte en 1133 | 1133 | **refermée** par 1136 |

Fenêtre retenue : **6×10⁻³ ≲ mc² ≲ 1,2×10⁻² eV**, presque fermée vers son bord bas sous le chauffage par les satellites massifs.

Corrections exactes :
1. **l. 80** (§Condensat) : « 2×10⁻²⁰ eV ≲ mc² ≲ 1,8 eV (en bas, la forêt Lyman-α ; en haut, la condensation de la charge des groupes) » contredit 1133 et 1136, ainsi que l'annexe de l'article lui-même (l. 402). Remplacer par :
   > « 2×10⁻²⁰ eV ≲ mc² ≲ 3,4–4,5 eV (en bas, la forêt Lyman-α ; en haut, la dégénérescence de la charge au bord des domaines, lentilles à 300 kpc), et 6×10⁻³ ≲ mc² ≲ 1,2×10⁻² eV pour la convergence thermodynamique (annexe) ».
2. **Résumé** : « le calcul cinétique permet une condensation pour mc² ≳ 4×10⁻³ eV ». Le seuil de 4×10⁻³ eV est celui de la thermalisation à l'échelle d'une naine. La condensation, c'est-à-dire la dégénérescence, vaut pour toute m ≲ 3–4 eV. Proposition :
   > « le calcul cinétique thermalise la charge, qui se condense, pour 4×10⁻³ eV ≲ mc² ≲ 3 eV ; la convergence vers la loi … est efficace pour 6×10⁻³ ≲ mc² ≲ 1,2×10⁻² eV, fenêtre que le chauffage par les satellites massifs resserre vers son bord bas ».

   Le dernier membre de phrase est facultatif, mais l'omettre cache le « presque fermée » de 1117.
3. **§Galaxies** (« Monter m vers la borne de condensation (0,3–1,8 eV) ») : la borne n'est plus 1,8 eV. Écrire « Monter m jusqu'à la borne de dégénérescence (3,4–4,5 eV) » si le calcul de f_n tient jusque-là. Sinon, écrire « (calcul fait jusqu'à 1,8 eV) ».
4. **l. 402** : harmoniser « 3,4–4,6 eV » et « 3,4–4,5 eV » dans la même phrase. 1136 donne 3,44–4,59 eV pour σ = V/√2 et 4,5 eV pour σ = V_f/2 : écrire « 3,4–4,6 eV » partout.
5. **Annexe primordiale** : « pour mc² de l'ordre de l'eV » ne correspond plus à la fenêtre retenue (voir G).

## G. Secteur primordial — À CORRIGER

**Loi d'échelle analytique.** On prend
V = ½(m² − c_H H²)|Ψ|² + |Ψ|^{2d−2}/M^{2d−6} + (A m Ψ^d/(d M^{d−3}) + h.c.), en domination radiative (article : d = 6).
- Le champ suit le minimum de Hubble φ_min ∝ (H M^{d−3})^{1/(d−2)}, puis oscille à 3H ≈ m avec φ_osc ≈ (m M^{d−3})^{1/(d−2)}.
- Alors n ≈ m φ_osc² et s ∝ T_osc³ ∝ (m M_P)^{3/2}, d'où
  **n/s ∝ m^{(6−d)/[2(d−2)]} (M/M_P)^{2(d−3)/(d−2)}**.
- **Pour d = 6, n/s est indépendant de m** : n/s ∝ (M/M_P)^{3/2}. L'abondance exige n/s = 0,437 eV/m (contrôle : Ω_c h² = 0,12 donne ρ/s₀ = 0,437 eV). D'où **M_UV ∝ m^{−2/3}**. En général, M_req ∝ m^{−(d+2)/[4(d−3)]}.

**Coefficient** (intégration numérique sans dimension, `g_affleck_dine.py`). On obtient n/s = 0,382 N_q (M/M_Pr)^{3/2}, avec N_q = 0,13–0,33 selon c_H (0,5–3) et la phase initiale, g* = 106,75. La convergence en τ₀ est de 12 % sur N_q, soit 7 % sur M (`g_convergence.py`).

| d | M_UV/M_Pr à 1 eV | à 1,2×10⁻² eV | à 6×10⁻³ eV |
|---|---|---|---|
| 6 (article) | 2,3–4,3 | **43–83** | **69–131** |
| 7 | 0,04–0,07 | 0,48–0,84 | 0,71–1,24 |
| 8 | 0,003–0,006 | 0,03–0,05 | 0,045–0,074 |
| 5 | ~10⁴ | ~5×10⁵ | ~10⁶ |
| 4 | ~10¹⁴–10¹⁵ | ~10¹⁷ | ~10¹⁸ |

Lecture :
- L'affirmation de l'article (« M_UV voisin de la masse de Planck réduite pour mc² de l'ordre de l'eV ») est **juste à un facteur 2–4 près à 1 eV**.
- **Dans la fenêtre retenue, l'opérateur |Ψ|¹⁰/M⁶ demande M_UV ≈ 40–130 M_Pr ≈ 1–3×10²⁰ GeV**, au-delà même de la masse de Planck non réduite. **M_UV ≲ M_Pr est impossible avec d = 6.** Augmenter c_H ne gagne que c_H^{−1/2} environ, et un domaine de matière avant le réchauffement ne fait que diluer.
- Ce n'est pas une incohérence de principe. M_UV > M_P revient à un coefficient sans dimension (M_Pr/M)⁶ ~ 10⁻¹⁰–10⁻¹³ devant un opérateur supprimé par M_P, et φ_osc ≈ 3×10¹² GeV ≪ M_P, donc la théorie effective reste valable. Mais le caractère « naturel » est perdu.
- **L'ordre suivant, d = 7**, donne M_UV ≈ 0,5–1,2 M_Pr dans la fenêtre : |Ψ|¹²/M⁸ et A m Ψ⁷/(7M⁴).
- Les ordres d = 4 et 5 sont exclus.

Points annexes :
- Les termes U(1)-invariants d'ordre inférieur (|Ψ|⁶/M², |Ψ|⁸/M⁴) doivent être absents ou supprimés. À φ_osc, leurs coefficients en unités de Planck doivent être < 10⁻³⁵ et < 10⁻²³. Une symétrie discrète sur le terme A ne les interdit pas. C'est une hypothèse implicite de l'article, à écrire (P).
- T_osc vaut 1,2–1,7 TeV dans la fenêtre (15,4 TeV à 1 eV, vérifié). ρ_Ψ/ρ_rad à T_osc vaut (4/3)(0,437 eV)/T_osc = 3,8×10⁻¹⁴ à 1 eV, conforme à l'article, mais **3,5–4,9×10⁻¹³ dans la fenêtre**.
- La charge par quantum ε = N_c/N_q vaut −0,1 à 0,6 selon la phase initiale, ce qui est compatible avec « 0,1 à 0,3 ». Pas de Q-balls : V/φ² croît, le potentiel est plus raide que quadratique sans correction logarithmique négative.
- L'abondance de Planck fixe le **nombre total de quanta**, n/s = 0,437 eV/mc², et non la charge nette n_c = ε n. L'article écrit « n_c/s ≃ 0,44 (1 eV/mc²) » et, plus loin, « une charge par quantum de 0,1 à 0,3 ». Il faut écrire n/s. De plus, avec ε < 1, la limite non relativiste contient deux composantes (Ψ₊, Ψ₋) de densités (1 ± ε)n/2, que le couplage à l'horloge (i Q_T/λ_C) ne traite pas symétriquement. Point à examiner (I).
- La borne d'isocourbure H_inf ≲ 5×10¹¹ GeV dépend de φ pendant l'inflation, ∝ (H_inf M³)^{1/4}, donc de M_UV. Elle est à refaire avec M_UV ≈ 10² M_Pr (ou avec d = 7) (I).

**Corrections exactes** (annexe primordiale, §Mécanisme de type Affleck–Dine) :
1. « L'abondance de Planck impose n_c/s ≃ … » → « impose n/s ≃ 0,44 (1 eV/mc²), n étant le nombre de quanta ».
2. Remplacer « L'intégration numérique donne l'abondance voulue avec M_UV voisin de la masse de Planck réduite pour mc² de l'ordre de l'eV » par :
   > « Avec cet opérateur, n/s ≃ 0,38 N_q (M_UV/M_P^red)^{3/2}, N_q ≃ 0,13–0,33, ne dépend pas de m : l'abondance demande M_UV ≃ 2–4 M_P^red à 1 eV et M_UV ∝ m^{−2/3}, soit 40–130 M_P^red dans la fenêtre 6×10⁻³–1,2×10⁻² eV (coefficient (M_P^red/M_UV)⁶ ~ 10⁻¹⁰–10⁻¹³). L'ordre suivant, |Ψ|¹²/M_UV⁸ avec A m Ψ⁷/(7M_UV⁴), donne M_UV ≃ 0,5–1,2 M_P^red dans la fenêtre. »

   Il faut aussi préciser que les termes |Ψ|⁶ et |Ψ|⁸ sont supposés absents.
3. « ρ_Ψ/ρ_rad ∼ 10⁻¹⁴ à T_osc » → « 4×10⁻¹⁴ (mc² = 1 eV) à 5×10⁻¹³ (fenêtre) ».
4. Signaler que la borne d'isocourbure est à recalculer pour le M_UV retenu.

## Fichiers (V/)
`c_sparc_budget.py`, `c_variants.py`, `c_layer.py`, `c_rar.py`, `de_numbers.py`, `g_affleck_dine.py`, `g_convergence.py`, et les sorties `out_*.txt` correspondantes. Les scripts C importent `core.py` (1102/V) et `halo.py` (1104/V) sans les modifier.
