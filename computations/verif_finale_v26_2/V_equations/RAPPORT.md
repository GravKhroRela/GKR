# Vérification finale des équations — `gkr_v26_2.tex` (v26.2)

Vérificateur indépendant (équations). L'article n'a pas été modifié. Scripts de recalcul (numpy/scipy, `python3 -I`) dans ce dossier :
`check1.py` (loi, 𝒰1, rotors, loi d'aire, a0, seuils), `check2.py` (encadrement, coefficients 5/8 et 5/128, lentille ΔΣ par projection numérique), `check3.py` (σ/m, T_osc, n/s, H_Λ, seuils en z, M_sc, densités d'amas).

Unités : kpc, km/s, M☉, G = 4,30091e-6, a0 = 3493 (km/s)²/kpc.

---

## 1. Résultats confirmés (sans action)

| Affirmation (ligne) | Recalcul | Verdict |
|---|---|---|
| a0 = cH_Λ/√24 avec c/H_Λ = 5252 Mpc (93, 132) | 1,1320e-10 m s⁻² = 3493,1 (km/s)²/kpc | OK (mais voir M4) |
| B²/4πG = densité d'énergie du vide, B = 6a0 (93) | B²/4πG = 3c²H_Λ²/8πG | OK |
| 𝒰1(a0) = 13/6 a0² (117, 325) | 2,16667 | OK |
| 𝒰1 = p²/2 + p³/3a0 + … (115) | écart relatif < 1e-4 à p = 0,01 a0 | OK |
| 𝒰1'' ≥ 1 (117, 319) | min = 1 (en p = 0), croissant | OK |
| Forme « rotors » de 𝒰1 (303) = forme fermée (115), y = d/√(1−6d) inverse de D_2L | égalité à 1e-15 | OK |
| G_2L' = −D_2L ; moyenne des couches (291) ; y⁴/8Δ² ; ½y²+G_2L = y³ − 9y⁴/8 (295) ; ⟨Δ⟩ = 1/6 (297) | analytique + numérique | OK |
| e_Δ(y) (285) et état fondamental de H = ½(y²+2Δ²)+ΔM (325) | identiques | OK |
| 𝒰_λ(λq) = λ𝒰1(q)+λ(1−λ)q²/2 (117) ⇔ polynôme en t (307) | identité exacte | OK |
| q = a0t(2−t), g_b = 2a0t²(2−t)/(1−t) (181, 309) ⇔ loi paramétrique (173) ⇔ 𝒱' = 𝒰1' − q (183, 460) | à 1e-10 | OK |
| Écart maximal à la fonction « simple » (175) | 3,53 % (en g_N ≈ 0,52 a0) | OK |
| V_f⁴ = GM_b a0 ; g − g_N → a0 en champ fort | analytique | OK |
| Coefficient 5/8 (179, 390, 392) | 0,62504 → 5/8 | OK |
| Coefficient suivant 5/128 (392) | 0,03907 → 5/128 = 0,0390625 | OK |
| Encadrement √(a0b)+5/8 b < g < √(a0b)+b (390) | vrai sur 14 décades (écarts aux bornes ≥ 0 à l'arrondi près) | OK |
| 0,6 % en vitesse à 10 r_M entre 5/8 et 1/2 (394) | 0,59 % | OK |
| η = M_c/M_b : q/a0 = (1+4η)/(1+2η)², r/r_M = (1+2η)√(η/(1+4η)) (311) | analytique | OK |
| V_f²r/G − 3/8 M_b < M_c < V_f²r/G (313) | vrai pour η ∈ [1e-2, 1e2], asymptote −3/8 | OK |
| U1*(g) (317) = pg − 𝒰1(p) en p = ψ_ph | à 1e-15 | OK |
| g_b = (η²−1)p + η³p²/a0 (321) | développement | OK |
| a0/4πG = 64,6 M☉ pc⁻² (193) ; a0/2πG ≈ 129 (215) | 64,63 ; 129,26 | OK |
| ρ0r0 ≤ 508 M☉ pc⁻² pour Burkert (195) | min_x 4x²/f(x) en x = 0,963 → 507,9 | OK |
| Cuspide plus raide que r⁻¹ exclue (195) | M ∝ r^{3−γ} ≤ a0r²/G ⇒ γ ≤ 1 | OK |
| Σ_c ≤ a0/2πG (215) | 2πGΣ_c ≤ a0 | OK |
| 3a0/4πG (456) | 193,9 (voir m) | à arrondir |
| 13a0²/24πGσ*² ≃ 8e6 M☉ kpc⁻³ (456) | 7,95e6 | OK |
| Seuils 25,1 / 12,6 / 6,3 et rapports 1 : ½ : ¼ (209, 374) | Π = Dλ/(1+λ) : E'(0)=0, E(1)=E(0), E'(1)=0 → 1, ½, ¼ ; 25,06 | OK |
| Barrière à la coexistence = 0,17 (374) | 0,0858 D = 0,172 × (D/2) | OK |
| 1+δ_th = E²(z)/(0,0399(1+z)³) : 25 / 10 / 7,8 (370) | 25,06 / 9,96 / 7,81 (Ω_m = 0,311) ; 0,0399 ⇔ Ω_c0 = 0,262 | OK |
| Facteur ≥ 7,8 de la pénalité (209) | 3αc²/(2σ*²f_c) = 7,78 | OK |
| Hystérésis A, B_q (361–366) | E(u) = Aλ − B_qλ², λ = sin²(πu/2) | OK |
| α1 = −4α = −(1,2–2,4)e-5 (73, 221) | | OK |
| G_cos/G_N = 1 − 2α = 0,999994 (331) | | OK |
| M_sc = √α M_Pl^red ≃ 4e15 GeV (347) | 4,2e15 | OK |
| V∞ = (2GK_u/πσ*²)^{1/2} ≃ 16,5 km/s (137, 213) | 16,6 km/s avec K_u = 4e29 J/m ; dimensions OK | OK |
| « 850 km/s / V » (266) | σ*²/(4,4 V∞) = 847 km/s | OK |
| τ < 0,03 ⇒ σ_p < 0,12 V_c (177, 388) | 0,1225 | OK |
| σ⁴ = GM_ba0/4 (177, 386) | SIS : σ² = V_f²/2 | OK |
| Cohésion → pression 2πGκρ², ℓ_c² ≃ κa0/2q (185, 444) | 𝒱'' ≈ 2q/a0 | OK |
| E_κ,L = 2πGκλ³∫(ρ−ρ̄)², g = 4πGκλ³m² ; ∇·X à la paroi (414–420) | | OK |
| σ/m ≃ 1,5e15 (mc²/eV)⁵ cm² g⁻¹ (261) avec a = Gκλ³m³/ħ², σ = 8πa² | 1,48e15 | OK |
| ω² = 4πGρ0(𝒰1''−1) (149) | signe et dimension | OK |
| Pente α_ρ (438) : −1/2 au centre des naines, −1 en champ fort | dérivation directe | OK |
| Conditions d'optimalité P_vac, Ξ, φ_c (470–473) | variations de (eq. L2) | OK (voir notation m) |
| ḣ_ij, coefficient (1+λ_kh)/(2+3λ_kh), facteur 32πG (485) | Legendre de (P/2)(K_ijK^ij − (1+λ)K²) | OK |
| Ψ̇1, π̇1 et terme −γQ_T²/(1+γ) (486–487) | Legendre complet de L_Ψ + L_TΨ | OK |
| Q_T = (C_θ + C_T/γ)/(a³R²), Δ∞ (512–514) | | OK |
| n_c/s ≃ 0,44 (1 eV/mc²) (502) | 0,437 | OK |
| T_osc ≃ 15 TeV (mc²/eV)^{1/2} à 3H = m (227, 508) | 15,4 TeV (g* = 106,75) | OK |
| Échelle n/s ∝ (M_UV/M_Pr)^{3/2} indépendante de m (508) | φ_osc ~ (mM³)^{1/4}, T_osc ~ (mM_Pl)^{1/2} | OK (voir M6) |
| ρ_Ψ/ρ_rad ≃ 4e-13 à T_osc (508) | ~4–6e-13 | OK |
| r ≲ 4e-6 ⇔ H_inf ≲ 5e11 GeV (516) | 4,07e-6 | OK |
| Facteur de masse 1 − 2λσ*²/c² (351) | | OK |
| 𝒰1'(0,8a0) = 2,78 ; 𝒰1'(0,9a0) = 4,79 ; ≥ 4,4 a0² dès 1,6 a0 (325) | 2,778 ; 4,792 ; tangente en 0,9 : 4,39 | OK |
| ρ_phλ_T³/m ≥ 2,612 (404) | ζ(3/2) | OK |

---

## 2. Problèmes

Classement : **Grave** = résultat faux ou contradiction qui touche une conclusion ; **Moyen** = formule fausse ou non dimensionnée, ou nombre non reproductible, sans changer la conclusion principale ; **Mineur** = notation, définition manquante, arrondi.

Aucun problème **Grave** n'a été trouvé.

### Moyen

**M1 — l. 394, excès de lentille faux d'un terme M_b/πR².**
Texte actuel :
`\Delta\Sigma - M_b/\pi R^2 = V_f^2/4GR + 5M_b/8\pi R^2 + \dots`
La masse totale est M(<r) = V_f²r/G + (5/8)M_b (l. 392), baryons compris. ΔΣ *total* vaut donc V_f²/4GR + 5M_b/8πR². Si l'on retire la contribution ponctuelle des baryons, il reste −3M_b/8πR². La projection numérique exacte (check2.py, R = 20 et 50 r_M) donne ΔΣ − M_b/πR² = 0,012203 et 0,0049524. La formule « −3/8 » donne 0,012202 et 0,0049523, celle de l'article 0,012997 et 0,0050796.
Remplacement proposé :
`\Delta\Sigma = V_f^2/4GR + 5M_b/8\pi R^2 + \dots`
(ou, si l'on veut l'excès sur les baryons : `\Delta\Sigma - M_b/\pi R^2 = V_f^2/4GR - 3M_b/8\pi R^2 + \dots`). La phrase « Le même 5/8 fixe l'excès de lentille » ne reste exacte qu'avec la première forme.

**M2 — l. 205 et 207, énergie de sélection mal dimensionnée.**
𝒰1(q) et q²/2 sont des (accélérations)², alors que ρ_𝒲σ*² et (P/2)λ_kh K̄² sont des densités d'énergie. L'annexe (l. 361 : B_q = q²/8πG, A = Δ + B_q ; l. 378 : 𝒰1(q_b)/4πG) utilise bien des densités d'énergie.
Texte actuel (205) :
`E(\lambda) = \lambda\Big[\mathcal U_1(q) + \tfrac{q^2}{2} - \rho_{\mathcal W}\sigma_*^2 + \tfrac{P}{2}\lambda_{\mathrm{kh}}\bar K^2\Big] - \lambda^2\tfrac{q^2}{2},`
Remplacement :
`E(\lambda) = \lambda\Big[\frac{\mathcal U_1(q) + q^2/2}{4\pi G} - \rho_{\mathcal W}\sigma_*^2 + \tfrac{P}{2}\lambda_{\mathrm{kh}}\bar K^2\Big] - \lambda^2\frac{q^2}{8\pi G},`
Texte actuel (207) :
`\Delta \equiv \mathcal U_1(q) - \rho_{\mathcal W}\sigma_*^2 + \frac P2\lambda_{\mathrm{kh}}\bar K^2 < 0`
Remplacement :
`\Delta \equiv \frac{\mathcal U_1(q)}{4\pi G} - \rho_{\mathcal W}\sigma_*^2 + \frac P2\lambda_{\mathrm{kh}}\bar K^2 < 0`
(ou `U_1(q)`, défini l. 115).

**M3 — l. 479, tenseur de l'Étage II : facteur 1/4πG en trop.**
Dans l. 161, 470 et 473, 𝒰_u'(|X|) est une accélération (elle s'ajoute à g_T et à 4πGκD(λDX)). Le terme 𝒰_u'/(4πG|X|)·X_μX_ν a alors pour dimension (densité d'énergie)/G, et non une densité d'énergie. Les autres termes, c²P·DΞ et U_u, sont bien des densités d'énergie.
Texte actuel :
`\frac{\mathcal U_u'(|\mathbf X|)}{4\pi G|\mathbf X|}X_\mu X_\nu`
Remplacement :
`\frac{\mathcal U_u'(4\pi G|\mathbf X|)}{|\mathbf X|}X_\mu X_\nu`
(c'est-à-dire U_u'(|X|)X_μX_ν/|X|, la forme « ε E_iE_j » attendue).

**M4 — l. 93 et 132, valeur de c/H_Λ incompatible avec la cosmologie citée.**
c/H_Λ = 5252 Mpc correspond à H_Λ = H0√Ω_Λ = 57,08 km s⁻¹ Mpc⁻¹. Avec Planck 2018 (H0 = 67,36, Ω_Λ = 0,6847), référence citée pour Ω_ch², on trouve c/H_Λ = 5379 Mpc et a0 = 1,105e-10 m s⁻² (−2,4 %). Les seuils de l'annexe C (0,0399 ⇔ Ω_c0 = 0,262) utilisent, eux, les paramètres de Planck. Le texte (l. 93) présente B²/4πG comme « la densité d'énergie du vide cosmologique », ce qui laisse croire que a0 en découle.
Texte actuel (132) :
`$c/H_\Lambda$ & $5\,252\,\mathrm{Mpc}$ & fixe $a_0 = cH_\Lambda/\sqrt{24}$ & P \\`
Remplacement proposé :
`$c/H_\Lambda$ & $5\,252\,\mathrm{Mpc}$ ($H_\Lambda = 57{,}1\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$~; Planck 2018~: $5\,379\,\mathrm{Mpc}$, $a_0 = 1{,}105\times10^{-10}$) & fixe $a_0 = cH_\Lambda/\sqrt{24}$ & P \\`
Il faut aussi préciser à la l. 93 les valeurs (H0, Ω_Λ) retenues, ou recalculer a0.

**M5 — l. 80, κ_eq incompatible avec la normalisation de Ψ.**
Avec ρ = |Ψ|² (l. 75), le terme λ4|Ψ|⁴/4 = λ4ρ²/4 s'identifie à 2πGκρ² (l. 185, 444), d'où κ_eq = λ4/8πG. L'expression λ4/32πGm⁴ n'a pas la dimension d'une longueur² dans ces conventions. Elle n'est juste que pour un champ canonique φ normalisé par ρ = 2m²|φ|² (ħ = c = 1).
Texte actuel :
`\kappa_{\mathrm{eq}} = \lambda_4/32\pi Gm^4`
Remplacement :
`\kappa_{\mathrm{eq}} = \lambda_4/8\pi G` (avec ρ = |Ψ|²), ou bien préciser : « $\kappa_{\mathrm{eq}} = \tilde\lambda_4/32\pi Gm^4$ pour le champ canonique $\phi$, $\rho = 2m^2|\phi|^2$, $\hbar = c = 1$ ».

**M6 — l. 508, N_q et M_Pr non définis ; fourchette 40–130 non reproductible telle quelle.**
`n/s \simeq 0{,}38\,N_q\,(M_{\mathrm{UV}}/M_{\mathrm{Pr}})^{3/2}`. N_q n'est défini nulle part. M_Pr n'est pas défini non plus (l. 347 écrit M_Pl^red). Avec n/s = 0,437/(mc²/eV) et la « charge par quantum 0,1–0,3 » prise pour N_q, on obtient M_UV ≃ 47–154 M_Pr. La fourchette 40–130 demande N_q ≈ 0,13–0,38 ; avec N_q = 1, on aurait 21–33.
Remplacement proposé : définir N_q à sa première apparition (« où $N_q$ est … »), écrire `M_{\mathrm{Pl}}^{\mathrm{red}}` à la place de `M_{\mathrm{Pr}}` (deux occurrences dans l. 508), et donner la valeur de N_q qui conduit à « $40$--$130$ ».

### Mineur

**m1 — l. 195, « c'est la borne a0/2πG des halos fantômes ».** La borne obtenue, 508 M☉ pc⁻², vaut 3,9 a0/2πG. Elle porte sur M(<r) ≤ a0r²/G et non sur une densité de surface a0/2πG.
Actuel : `c'est la borne $a_0/2\pi G$ des halos fantômes~\cite{milgrom2009}, portée ici par une masse réelle.`
Proposé : `c'est l'analogue, pour une masse réelle, de la borne en $a_0/2\pi G$ des halos fantômes~\cite{milgrom2009} ($508 \simeq 3{,}9\,a_0/2\pi G$ pour un profil de Burkert).`

**m2 — l. 213, épaisseur « en ln r » incohérente.** 4,4(V∞/V)r est une longueur (cf. l. 353 « sur une longueur ≃ 4,4(V∞/V)r » et le calcul de 850 km/s, l. 266).
Actuel : `d'épaisseur $\simeq 4{,}4\,(V_\infty/V)\,r$ en $\ln r$`
Proposé : `d'épaisseur $\simeq 4{,}4\,(V_\infty/V)\,r$`

**m3 — l. 215, 𝒰_{1,η} mélange 𝒰 (accélération²) et U (énergie).**
Actuel : `\mathcal U_{1,\eta} = \eta\,q^2/8\pi G + \Delta\mathcal U_1`
Proposé : `\mathcal U_{1,\eta} = \eta\,q^2/2 + \Delta\mathcal U_1`

**m4 — l. 215, ν employé dans deux sens dans le même paragraphe et non défini.** ν désigne le facteur 1 + ν ≤ 1,4, puis la fonction d'interpolation dans Σ_c = (ν−1)Σ_b et g_R = ν(|W0|)g_bR. Σ_M n'est pas défini non plus.
Actuel : `ne la multiplie que par $1 + \nu \le 1{,}4$`
Proposé : `ne la multiplie que par $1 + \epsilon \le 1{,}4$`
Ajouter à la première occurrence de ν(·) : « $\nu(x) \equiv g/g_N$ la fonction d'interpolation de la loi » et « $\Sigma_M \equiv a_0/2\pi G$ ».

**m5 — l. 215, 360 km/s suppose implicitement V_h ≈ 200 km/s.** 4√2 π σ* V∞ = 7,27e4 (km/s)². Pour V_h = 220–240 km/s, on obtient 303–330 km/s.
Actuel : `$V_s < 4\sqrt2\,\pi\sigma_*V_\infty/V_h \simeq 360\,\mathrm{km\,s^{-1}}$`
Proposé : `$V_s < 4\sqrt2\,\pi\sigma_*V_\infty/V_h \simeq 360\,\mathrm{km\,s^{-1}}$ (pour $V_h = 200\,\mathrm{km\,s^{-1}}$)`

**m6 — l. 374 (et 209), symbole D surchargé et c manquant.** D désigne déjà la dérivée spatiale (D·P_vac, DΞ) et D_2L. Comme P = c⁴/8πG, K̄ est en m⁻¹ : K̄ = 3H/c.
Actuel : `D = \frac P2\lambda_{\mathrm{kh}}9H^2` (et `\Pi(\lambda) = D\lambda/(1+\lambda)`)
Proposé : `\Pi_0 = \frac P2\lambda_{\mathrm{kh}}\,9H^2/c^2` et `\Pi(\lambda) = \Pi_0\lambda/(1+\lambda)`
À la l. 209 : `($\bar K = 3H/2$)` → `($\bar K = 3H/2c$)`. Même remarque à la l. 368 (« $\bar K = 3H(t)$ » → « $3H(t)/c$ »).

**m7 — l. 380, n non défini, et en conflit avec n = |Ψ|²/m (l. 105) et n_vac.** Le recalcul montre que n = d ln M_c/d ln r.
Actuel : `$R \simeq V_c^2/(2n\sigma_*^2)$`
Proposé : `$R \simeq V_c^2/(2n_M\sigma_*^2)$, $n_M = d\ln M_c/d\ln r$,`

**m8 — l. 456, arrondi.** 3a0/4πG = 194 M☉ pc⁻². Pour un cœur pseudo-isotherme, la borne exacte tirée de M ≤ a0r²/G est ρ0r_c ≤ 4,35 a0/4πG = 281 ; la conclusion (400–1500 demandés) ne change pas.
Actuel : `\rho_0r_c \lesssim 3a_0/4\pi G \simeq 190\,M_\odot\,\mathrm{pc^{-2}}`
Proposé : `\rho_0r_c \lesssim 3a_0/4\pi G \simeq 194\,M_\odot\,\mathrm{pc^{-2}}` (éventuellement « ($281$ pour un cœur pseudo-isotherme) »).

**m9 — l. 161, 470, 473 : argument de 𝒰_u'.** 𝒰 est une fonction de p = 4πG|X| (l. 115, 161 « 𝒰1'(4πG|P_c|) »). Pour la cohérence, remplacer `\mathcal U_u'(|\mathbf X|)` par `\mathcal U_u'(4\pi G|\mathbf X|)` dans ces trois lignes (ou écrire `U_u'(|\mathbf X|)`).

**m10 — l. 493, ∂_λU_u ambigu.** U_u(|X|) dépend de λ par la famille 𝒰_λ et par X = P_v + λP_c. Seul le second effet est écrit explicitement pour la cohésion. Il faut préciser `\partial_\lambda U_u` → `\partial_\lambda\big[U_u(|\mathbf X|)\big]_{\Pv,\mathbf P_c}` (dérivée totale à P_v et P_c fixés, terme U_u'X̂·P_c compris).

**m11 — l. 117, q utilisé avant d'être défini.** `$\mathcal U_\lambda(\lambda q) = \lambda\,\mathcal U_1(q) + \lambda(1-\lambda)q^2/2$` → ajouter « avec $q \equiv 4\pi G|\mathbf P_c|$ ». q est ensuite utilisé aux l. 181, 205 et 361 sans définition explicite.

**m12 — l. 173 / 171 / 390 / 296 : g_N, g_b et b désignent le même champ.** La loi (173) est écrite avec g_N, le texte qui précède (171) avec g_b, l'annexe (390) avec b. Proposé : remplacer `g_N = 2B\big(y - \Dtl(y)\big)` par `g_b = 2B\big(y - \Dtl(y)\big)`, ou ajouter « ($g_N \equiv g_b$) ».

**m13 — définitions manquantes.**
- l. 73 : M_λ (dans 𝒲†M_λ𝒲) n'est jamais défini, et 𝒲 n'est introduit qu'à la l. 93.
- l. 149 : ε (« ε = 1 à toute amplitude ») n'est pas défini.
- l. 157 : ε_Λ est renvoyé à l'annexe app:hamilton, qui ne le définit pas.
- l. 159 : Φ_T n'est pas défini (seul Φ_T^II l'est).
- l. 69 : Q_T n'est pas défini (Q_T = √(−∂_μT∂^μT)).
- l. 325 : θ et D'(0,θ) ne sont pas définis (D' est-il D_2L' à température θ ?). J_b n'est pas défini.

Proposé : une proposition de définition à la première occurrence de chacun.

**m14 — surcharges de notation.**
- α̂ désigne l'opérateur (l. 73, 349) et α̂1, le paramètre PPN en champ fort (l. 221). Proposé : `\hat\alpha_1` → `\alpha_1^{\mathrm{fort}}`.
- g désigne le couplage 4πGκλ³m² (l. 105, 261, 418) et le champ. Proposé : `g_c`.
- y désigne le champ réduit des rotors, la pente (l. 438) et 2πGΣ_b/g_bR (l. 215).
- η désigne le soutien partiel (215), M_c/M_b (309) et le poids de couplage (321, 325).
- p désigne la polarisation, l'exposant du lissage (l. 138, 353) et l'exposant de la mesure Δ^p (l. 296).
- Δ désigne la couche, l'écart de sélection, Δ_h et Δ∞.
- Σ_d et Σ_b (l. 215) : même grandeur ?

**m15 — l. 506, normalisation de Ψ.** L_prim écrit le terme de masse −½m²|Ψ|² (normalisation canonique, ħ = c = 1), alors que L_Ψ (l. 77) utilise −(c²/2)|Ψ|² avec ρ = |Ψ|². Proposé : écrire L_prim pour le champ canonique φ et donner la relation à Ψ.

**m16 — l. 244 / 452, données de lentille incohérentes.** La l. 244 donne « χ² = 73 contre 74 pour 28 points » (théorie contre loi, profils de Brouwer) ; la l. 452 donne « la loi donne χ² = 73 sur 32 points » (vitesses de Mistele). Il faut vérifier le nombre de points et l'attribution du χ² = 73.

**m17 — l. 209 / 341 / 376, arrondi du seuil de stabilité.** Le texte principal donne « α ≳ 8×10⁻⁷ », l'annexe « 7,6×10⁻⁷ ». Proposé : uniformiser à `7{,}6\times10^{-7}`.

---

## 3. Non vérifié (hors de portée d'un recalcul fermé)

μ_ζ = 3 + 2/L (349) ; α2 ≃ −α/4 sans lissage (349) ; (ω⊥/Ω)² = (g_N/g)(2 + d ln q/d ln r) (215) ; facteur [1 + 4π²/(ln(R/r_c)+1,4)²]^{1/2} (213) ; 1 − D'(0) ≃ 3θ ln 2 (325) ; r_UH = 0,7095 r_s (151) ; toutes les valeurs issues d'ajustements ou de simulations (\st{C}, \st{Ca}).

## 4. Bilan

- Grave : 0
- Moyen : 6 (M1 lentille ΔΣ ; M2 dimension de E(λ) et Δ ; M3 tenseur T^(II) ; M4 c/H_Λ contre Planck ; M5 κ_eq ; M6 N_q et M_Pr)
- Mineur : 17 (m1–m17)
