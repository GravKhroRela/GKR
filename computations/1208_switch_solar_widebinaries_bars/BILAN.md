# 1208 — BILAN : bascule λ, Système solaire, binaires larges, barres

18 décembre 2026. E : E/ANALYTIQUE.md, e1208.py. V : V/V_1208.md et cinq scripts (code propre, n'a pas lu E). V corrige deux formules du protocole (Q2, Q3).

## Résultats
| Question | Retenu | Contenu |
|---|---|---|
| Modèle | **[D, N] (E = V)** | G(y) = 1/27 − (1/9 + y²)^{3/2} + |y|³ ; F convexe, W_t''(0) = 0 ; résidu à fort champ (a − g_N)/a0 = 1,000000 ; en phase partielle, λ·a0. |
| Q1 | **[N] (E = V)** | SPARC culmine à 61 a0 (Υ = 0,5/0,7 ; UGC06787), 79 a0 (Υ = 0,7/0,9) ; bulbes, cœurs d'elliptiques, amas ≲ 1e3 a0 (V). λ(Saturne) < 8,3e-5 ; la borne 1e-14 m/s² est confirmée par les résidus de distance de Cassini (Iorio 2011, arXiv:1012.0226), 3e-14 par la précession du périhélie (V). Avec λ = 1/(1 + (a/a_th)^n) : seuil maximal 4,9e3 a0 (n = 2), 5,1e4 a0 (n = 4), 5,4e5 a0 (marche) ; seuil minimal ~30–100 a0 (V). Bulle figée solaire 222 / 70 / 22 UA pour 1e3 / 1e4 / 1e5 a0. Si λ(a) entre dans l'énergie, le résidu devient |1 − n|λa0 (V). |
| Q2 | **[D] (E = V) ; V corrige le protocole et E** | Fond homogène : accélération du khronon nulle, W_t(0) = W_t'(0) = 0 ⇒ G_cos = G ; laboratoire en phase figée ⇒ G_N = G : **pas de contrainte BBN**. **α₁ = −4α ne s'applique pas à l'hybride** : W_t rend la raideur quadratique à fort champ, α_eff = λ(α − 2η) = 0 ; il reste une anisotropie ~2a0/a, |α₁| ~ 1,6e-7 à la Terre ; **le vrai verrou est le terme linéaire λ·a0**. α₂ ∝ α_eff²/(β + λ_kh) est singulier si β = λ_kh = 0 : il faut β + λ_kh ≳ 1e-6 (V). |
| Hors protocole (V) | **[I]** | À la recombinaison, les perturbations ont des accélérations de 3 à 300 a0 (régime quasi newtonien) ; sans composante de type poussière, l'hybride a un problème de CMB. Cela rejoint 1207 : il faut le terme 𝒦(𝒬) du khronon (Blanchet–Skordis). |
| Q3 | **[D, N] ; V corrige la formule** | Solution exacte en champ extérieur : φ = −GM/(μ_e r √(1 + L_e sin²θ)) ⇒ fourchette **[1/(μ_e√(1 + L_e)), 1/μ_e]** (contrôle FFT : 1,618 contre 1,624 ; 1,385 contre 1,383). Hybride : μ_e = 0,616, L_e = 0,380, **G_eff/G = 1,38–1,62, moyenne 1,46** (vitesse ×1,18–1,27) ; fonction simple 1,40 ; McGaugh 1,35. Chae 2023 : 1,43 ± 0,06 (compatible) ; Banik et al. 2024 : MOND exclu à 16σ (l'hybride le serait aussi). Analyses contestées. Si g_e est lu comme champ newtonien (a_e = 2,58 a0), la moyenne tombe à 1,31. |
| Q4 | **[I] (E = V)** | Sans halo, friction dynamique quasi nulle : barres rapides, comme en MOND (Roshan et al. 2021, MNRAS 503, 2833 ; tension ΛCDM : Roshan et al. 2021, MNRAS 508, 926). Bon sens par rapport à la v26 (≈ 4 fois trop de freinage). Mais écart attendu d'environ 3,2σ avec la décélération de la barre de la Voie lactée, −4,5 ± 1,4 km s⁻¹ kpc⁻¹ Gyr⁻¹ (Chiba, Friske & Schönrich 2021, MNRAS 500, 4710), mesure dépendante du modèle. |

## Critères
- **C1 : OUI**, fenêtre ~30–100 a0 à 5e3–5e5 a0 selon la raideur de la bascule.
- **C2 : OUI sous conditions** (λ → 0 en champ fort ; β + λ_kh ≳ 1e-6).
- **C3** : G_eff/G = 1,38–1,62 (moyenne 1,46) ; test direct, données contestées.
- **C4** : barres rapides (bon sens) ; tension possible (~3σ) avec la décélération mesurée de la barre de la Voie lactée.

## Corrections (E)
- Fourchette d'amplification : facteur √(1 + L_e), pas (1 + L_e) (E donnait 1,18–1,62 ; correct : 1,38–1,62).
- α₁ = −4α ne s'applique pas tel quel à l'hybride ; le verrou est λ·a0.
- Référence de la décélération de la barre : Chiba, Friske & Schönrich 2021. Le ℛ ≈ 1,17 venait de notes du programme (source à préciser).
- Symbole λ : séparer la phase λ et le paramètre khronométrique λ_kh.

## Ce que le dossier ne doit pas affirmer
1. Que la bascule λ est construite : elle est exigée, pas dérivée.
2. Que l'hybride passe le CMB sans composante de type poussière.
3. Que les binaires larges tranchent (données contestées).
4. Que l'hybride rend compte de la décélération mesurée de la barre de la Voie lactée.
