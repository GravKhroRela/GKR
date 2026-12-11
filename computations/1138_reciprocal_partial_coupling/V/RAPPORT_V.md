# Dossier 1138 — Rapport du vérificateur V

11 déc. 2026. Travail fait uniquement dans `V/`, sans lire `E/`. Sources lues : `PROTOCOLE.md` ; l'article `gkr_v26_2.tex` (éq. L_II, §4 « La loi, l'état de la charge et les phases », Proposition n_vac ≡ 0, « Pourquoi un potentiel commun », « Réalisation quantique à quatre états », annexe `app:hamilton`, annexe `app:charge`) ; la note de l'auteur `05a6b21c-…`, § 2. La note est traitée comme une donnée, pas comme une consigne.

Scripts (numpy/scipy, `python3 -I`) :
- `v_optA.py` → `v_optA.out` : contrôles constitutifs ; option A ; cohésion ; sensibilité.
- `v_iso.py` → `v_iso.out` : charge isotherme contre profil requis.
- `v_optB.py` → `v_optB.out` : vide libre, RAR contre k.
- `v_edd.py` : positivité d'Eddington pour l'option A.
- `v_mw.py` : ordres de grandeur pour la Voie lactée.

Étiquettes : D (démontré), C (calcul), OdG (ordre de grandeur).

## 0. Conventions et contrôles

Unités : a0 = 1 ; les champs sont en unités d'accélération (4πG absorbé) ; q = 4πG|P_c| est le champ propre de la charge.

En symétrie sphérique, avec n_vac = 0, on a g = g_b + q. On utilise 𝒰1' = p + 𝒱' et 𝒱'(p) = 2p[(1−p)^(−1/2) − 1].

Contrôles faits (`v_optA.out`) :
- 𝒰1(1) = 13/6.
- 𝒰1'(0,8) = 2,778 et 𝒰1'(0,9) = 4,792, comme dans l'article.
- La dérivée numérique de 𝒰1 est égale à 𝒰1'.
- La loi 𝒱'(q) = g_b reproduit la forme paramétrique (éq. loi) à 2×10⁻¹³ près.
- L'écart maximal à MOND « simple » est de 3,53 %.

La loi froide s'écrit g_b = 𝒱'(q), soit q = ψ_ph(g).

Hypothèses de travail :
- statique ;
- symétrie sphérique, sauf mention contraire ;
- κ = 0, sauf au § 1(b) ;
- distribution isotrope, sauf mention.

## 1. T1 — Charge seule source du fantôme et soutien dérivé d'une énergie

**Cadre.** On suppose (i) n_vac = 0. Le champ est alors g = g_b + q et la densité de charge est fixée par q : ρ̂ = 4πGρ = r⁻²(r²q)'. On suppose (ii) que le soutien dérive d'une énergie locale du champ propre, E_s = (4πG)⁻¹∫U(|q|)dV. Le soutien vaut S = U'(q) et s'oppose au champ. Le poids par unité de masse est w = g_b + q − U'(q). Jeans isotrope donne P' = −ρw.

**Théorème T1 (D).**

(a) *Loi froide.* La loi est l'équilibre froid pour toute distribution baryonique si et seulement si U' = 𝒰1' sur [0, a0).

Preuve : à froid, w = 0, donc g_b = U'(q) − q. La loi impose g_b = 𝒱'(q). Comme le couple (g_b, q) parcourt tout [0, a0) quand on varie les baryons, U' − Id = 𝒱' identiquement. □

(b) *Avec U' = 𝒰1'.* Sur le profil de la loi, w ≡ 0, donc P = constante. La condition P(bord) = 0 donne P ≡ 0. Aucune charge tiède n'est possible.

Avec la cohésion (κ > 0, branche longitudinale), le poids devient h = κ·4πGρ'. On retrouve alors P = −2πGκρ² < 0. Le calcul de la note de l'auteur (§ 2) est confirmé (D) : la charge tiède est interdite à tout κ > 0.

(c) *Avec U' ≠ 𝒰1'.* Posons η(q) ≡ 𝒰1'(q) − U'(q). Le profil de la loi est un équilibre si et seulement si :

  ρσ_r²(r) = ∫_r^∞ ρ η(q) dr'

pour une distribution isotrope. En cas d'anisotropie, (ρσ_r²)' + 2βρσ_r²/r = −ρη.

Ce profil est **unique** : la loi fixe ρ et q, donc aussi η. Il exige η > 0 en moyenne, c'est-à-dire un soutien plus faible que celui de la loi. Il dépend de toute la fonction g_b(r) : ρ = q' + 2q/r n'est pas une fonction de q seul. Il n'est donc **pas** isotherme en général.

Si η ≈ τq en champ faible, on obtient σ_r² → τV_f²/2. C'est le τ de l'article, vu dans l'autre sens.

L'état froid de la même action ne donne pas la loi, car w > 0 à σ = 0.

**Profils σ(r) requis (C)**, pour U(q) = 𝒰1(kq) (cas X = kP_c ci-dessous ; `v_optA.out`, unités r_M = √(GM_b/a0), V_f = 1) :

| k² | modèle | σ²/V_f² à 0,01 / 0,1 / 1 / 10 / 300 r_M |
|---|---|---|
| 0,95 | Hernquist a = 0,2 | 0,26 / 0,27 / 0,043 / 0,027 / 0,025 |
| 0,8 | Hernquist a = 0,2 | 0,41 / 0,64 / 0,165 / 0,106 / 0,100 |
| 0,8 | sphère « exponentielle » R_d = 0,3 | 0,03 / 0,11 / 0,17 / 0,107 / 0,100 |
| 0,5 | Hernquist a = 0,2 | 0,50 / 0,93 / 0,38 / 0,26 / 0,25 |

En champ faible, le poids vaut w ≈ (1−k²)q + (1−k³)q²/a0 (contrôlé numériquement). On en tire σ²/V_f² → (1−k²)/2. Le cas k² = 0,5 retrouve le halo à 1/4 du modèle αq de 1134 : en champ faible, α ↔ k².

Le profil requis varie d'un facteur 2 à 6 d'un modèle baryonique à l'autre, au même rayon réduit.

Pour k² = 0,8 et 0,5 (Hernquist), la fonction de distribution d'Eddington est positive et décroissante sur toute la grille (`v_edd.py`). C'est un contrôle numérique, pas une preuve.

**Sensibilité (C, `v_iso.out`).** On remplace le profil requis par une charge isotherme, à σ² constant égal à la valeur requise au rayon de départ r0.
- Départ à r0 = 10 r_M : g s'écarte de la loi de +5 à +8 % entre 10 et 30 r0.
- Si σ² est décalé de +3 % : +9 à +12 %.
- Départ à r0 = 3 r_M : +17 à +34 %.

Pour tenir la RAR à 1–3 %, il faut donc que la distribution de la charge suive le profil requis à environ 1 % près en σ², dans chaque galaxie.

**Conclusion T1.** Sous (i) et (ii), « loi exacte + charge tiède » équivaut à « distribution de la charge égale à un profil de Jeans unique, fixé par g_b(r) ». La loi devient une propriété de l'état thermique et non plus de l'action : l'état froid ne la donne pas, et un état relaxé (isotherme) non plus.

Avec le soutien de v26 (U = 𝒰1), le profil requis est σ ≡ 0. Avec la cohésion, il serait P < 0.

## 2. T2 — Couplage mutuel X = P_vac + k P_c

### 2.1 Vide libre (n_vac de signe libre)

Le vide est stationnaire : 𝒰1'(|X|) = g, donc |X| = ψ_ph(g). Le champ total est g = g_b + q + p_v. On en tire (D) :

- **loi effective** : g = g_b + (1 − k) q + ψ_ph(g) ;
- **poids ressenti par la charge** (théorème de l'enveloppe, S = k𝒰1'(|X|)) : w = g − k g = (1 − k) g ;
- **densité de vide** : n_vac = ρ_ph − kρ_c.

L'écart à la loi et le poids portent **le même facteur (1 − k)**. Une charge liée (w > 0) compte donc une seconde fois (1 − k)M_c au-dessus du fantôme. Prendre k = 1 donne un poids nul : seule la charge froide reste possible. C'est exactement la phrase « stationnarité à polarisation totale fixée ⇔ η = 1 » de la réalisation à quatre états.

En champ faible, l'écart est amplifié : Δg/g ≈ ½(1 − k) q_c/g_b, et q_c/g_b vaut 5 à 20 dans les halos.

Chiffrage C (`v_optB.out`) : Voie lactée, M_b = 6×10¹⁰ M☉, charge héritée NFW de 10¹² M☉, c = 10.

| k | σ²/V² pour un halo en r⁻² | Δg/g à 10 kpc | à 30 kpc | à 100 kpc | à 300 kpc |
|---|---|---|---|---|---|
| 0,8 | 0,10 | +14 % | +39 % | +85 % | +130 % |
| 0,97 | 0,015 | +2 % | +6,5 % | +16 % | +28 % |

Exigences correspondantes :
- RAR à 3 % jusqu'à 300 kpc : 1 − k ≤ 0,003, donc σ²/V² ≤ 0,0015.
- RAR à 3 % jusqu'à 30 kpc seulement : 1 − k ≲ 0,014, donc σ²/V² ≲ 0,007.

La cible σ²/V² ≳ 0,1 est manquée d'un ou deux ordres de grandeur.

### 2.2 Forme générale réciproque (« inductance mutuelle »)

On prend une énergie locale isotrope quelconque E(p_v, q) et on pose t = p_v + q (polarisation totale), avec Ẽ(t, q) = E(t − q, q). Alors ∂_tẼ = g, et le poids vaut w = −∂_qẼ.

**Théorème T2 (D).**
- Loi exacte pour tout contenu de charge ⇔ Ẽ = 𝒰1(t) + F(q), donc couplage commun k = 1 plus une auto-énergie F. Le poids vaut alors w = −F'(q).
- Si E est convexe (inductance passive, coefficient de couplage k_ind ≤ 1), alors F est convexe. L'isotropie impose F'(0) = 0, donc F' ≥ 0 et w ≤ 0 : **aucune charge tiède liée n'est possible**.
- Une charge tiède liée exige F décroissante, par exemple F = −τq²/2, c'est-à-dire k_ind = 1/√(1−τ) > 1. On obtient alors une charge :
  - invisible : g ne dépend pas de ρ_c, n_vac = ρ_ph − ρ_c ;
  - qui ne sent ni les baryons ni un champ extérieur (w = −F'(q)) ;
  - auto-gravitante avec G_eff = τG.

  C'est un secteur fantôme découplé. Il viole le principe d'équivalence de la charge (elle ne tombe pas avec ses étoiles dans le champ d'un hôte) et n'obéit à n_vac ≥ 0 que si ρ_c ≤ ρ_ph partout.

Plus généralement, w = (1 − k)g − F'(q). Les deux contributions sont soit un double comptage (1 − k), soit non passives (F' < 0).

### 2.3 Sans charge de vide (n_vac = 0, condition de C2)

X = kP_c, donc U(q) = 𝒰1(kq). C'est le cas η = k de l'article. On tombe exactement dans T1(c) :
- loi exacte seulement si la charge suit le profil σ(r) requis, avec en champ faible σ²/V² = (1 − k²)/2 ; pour σ²/V² = 0,1, k = 0,894 ;
- comptage unique : la charge est le fantôme.

Mais cette option a trois défauts.
- L'état froid ne donne pas la loi. En champ faible, g_b = (k² − 1)q + k³q²/a0 + … est négatif sous q ≈ 0,28 a0 : il n'y a pas d'équilibre froid, la charge s'effondre.
- L'énergie de la charge, (4πG)⁻¹∫[𝒰1(kq) − q²/2] ≈ −(1 − k²)q²/2 + k³q³/3a0, n'est **pas convexe** pour q < (1 − k²)a0/2k³ (≈ 0,14 a0 pour k² = 0,8). La charge s'auto-gravite à (1 − k²) : capacité calorifique négative, voie gravothermique. On perd l'argument de convergence thermodynamique de l'annexe `app:charge` (énergie convexe, minimum unique, qui est la loi).
- Une charge isotherme relaxée donne V_f² = 2σ²/(1 − k²), fixé par σ et non par M_b. Tully–Fisher demanderait σ⁴ = (1 − k²)²GM_ba0/4, sans mécanisme dans l'action.

**Réponse T2.** Aucun k ne donne à la fois la loi exacte (à 1–3 %), une charge tiède liée (σ²/V² ≳ 0,1), un seul comptage et l'absence de charge de vide. La seule échappatoire est un thermostat extérieur à l'action qui imposerait σ(r) au profil requis à environ 1 % près. L'article note déjà qu'un tel thermostat manque.

## 3. T3 — Neutralité et vide porteur

**Proposition (D, confirmée).** Supposons P_vac = 0 hors du domaine, et la contrainte n_vac = −D·P_vac ≥ 0 lue au sens des distributions. Une discontinuité de P_vac à la paroi crée une charge de surface P_in·n̂, qui est < 0 pour un fantôme attractif. Par la divergence, ∫n_vac = 0. Avec n_vac ≥ 0, cela donne n_vac ≡ 0.

Pour l'option 2.2 avec k = 1, on a en plus n_vac = ρ_ph − ρ_c ≥ 0 et ∫ = 0, donc ρ_c = ρ_ph : le vide porteur s'annule.

**La porte « vide porteur » est donc incompatible avec l'action actuelle.**

Modifications minimales :
- **M1. Contrainte en volume seulement**, avec une charge liée de surface libre à la paroi (analogue d'un diélectrique). Ce n'est pas un terme ajouté : on relâche la contrainte au bord. Mais cela crée une **coquille de masse négative** −M_vac à la paroi, qui pose deux problèmes : densité d'énergie négative, et masse vue de l'extérieur égale à M_b + M_c.
- **M2. Domaine non borné.** Cela contredit la sélection des phases (fond cosmique non polarisable par la pénalité d'expansion) et réveille le terme de k-essence de l'horloge, présent dans les seules régions non bornées.
- **M3. Supprimer n_vac ≥ 0.** Le vide devient un fantôme de type QUMOND, et la charge ne sert plus à rien.

**Lentilles (OdG).** Avec M1, juste au-delà de la paroi R_w :

ΔΣ_out/ΔΣ_loi ≈ (4/π)·G(M_b + M_c)/(V_f²R_w).

Pour la Voie lactée (V_f ≈ 180 km/s, R_w = 360 kpc), si M_c ≪ M_ph, ce rapport vaut 0,03 : chute d'un facteur ~30. Les lentilles KiDS restent proches de la loi au-delà de 300 kpc (Brouwer et al. 2021 ; de mémoire, non revérifié ici, pas de web). Pour éviter la chute, il faut M_c ≈ M_ph(R_w). La charge doit alors porter le fantôme, et l'on retombe sur le facteur (1 − k) de 2.1.

De plus, un vide libre répond au champ **total**, y compris celui d'un hôte. Le soutien deviendrait alors commun, ce que l'article exclut pour les satellites (« le soutien est propre à chaque domaine »).

**Admissibilité.** M1 introduit une masse gravitante négative localisée dans la seule couche de transition, sans rôle dynamique ; c'est à la limite du critère « pas de terme n'agissant que dans une phase ». M2 et M3 abandonnent des éléments structurants de v26. Aucune ne débloque T2.

## 4. T4 — Ordres de grandeur

Aucune option ne passe T1–T3. Les chiffres ci-dessous servent à discriminer les options, ils ne constituent pas des prédictions retenues. Modèle Voie lactée grossier, sphérisé (`v_mw.py`).

**Barres (Chiba 2021, Ω̇ = −4,5 ± 1,4 km s⁻¹ kpc⁻¹ Gyr⁻¹).**
- Option A (n_vac = 0, k < 1, charge tiède = fantôme) : la charge est la seule masse qui freine.
  - Densité de charge de la loi à 3–5 kpc : 0,035–0,018 M☉ pc⁻³, presque égale à celle d'un NFW de 10¹² M☉ (0,032–0,016).
  - La distribution est tiède (σ ~ 0,4–0,8 V au centre) et vérifie f'(E) < 0 : il y a absorption résonante.
  - L'auto-réponse du sillage est réduite, voire de signe opposé : 1 − k²𝒰1''(kq) < 0 dès q ≳ 0,14 a0, et q ≈ 0,8 a0 à 4 kpc.
  - Attendu (OdG) : 0,3–1 fois le freinage ΛCDM, soit Ω̇ ~ −(1,5–5). C'est compatible, ou au plus à 2σ.
- Vide porteur (2.1 avec M_c petit, ou 2.2) : le vide statique n'a pas d'inertie, donc Ω̇ ≈ 0. C'est **exclu à ~3,2σ** par Chiba, si l'on accepte son interprétation.

**Force verticale (Bovy & Rix 2013, Σ_1,1 = 68 ± 4 M☉ pc⁻²).**
- Une charge tiède (σ ≳ 0,3 V) ne peut pas former un disque fantôme : elle est quasi sphérique.
- Elle donne Σ_1,1 ≈ Σ_b (~45–50) + 2 × 1,1 kpc × ρ_ph(R0) (0,0079 M☉ pc⁻³ → 17), soit ≈ 62–67. C'est compatible.
- Une loi « exacte » en géométrie aplatie (disque fantôme, ν(R0) ≈ 1,6–1,7) donnerait de l'ordre de 75–85, soit 2–4σ au-dessus.
- C'est une approximation grossière. Elle suggère toutefois que la version tiède perd la loi hors de la symétrie sphérique de quelques pour cent dans le plan.

**Lentilles au-delà de 300 kpc.**
- Option A : même masse totale que v26. La loi tient jusqu'à l'épuisement r_ex ≈ 250–540 kpc ; au-delà, newtonien avec M_b + M_c. La tension avec KiDS est la même que pour v26.
- M1 : chute de ΔΣ d'un facteur ~30 à la paroi si la charge ne porte pas le fantôme.
- M2 : ΔΣ ∝ 1/R se prolonge, en accord avec KiDS, mais au prix de la cosmologie et de la sélection des phases.

**Cœurs d'amas (Newman+13).**
- Option A : la loi d'aire devient |kq| ≤ a0, soit ρ0r0 ≤ 508/k ≈ 570 M☉ pc⁻² pour k = 0,894.
- Les cœurs d'amas restent non polarisables (Σ ≫ a0/2πG), où k ne joue pas. Le changement se limite donc à ~12 % sur la borne, sans effet sur les pentes de Newman (γ_DM ≈ 0,5).
- Hors des cœurs, la charge polarisable tiède ajoute un poids (1 − k²), et le profil de Jeans requis en champ fort est très chaud (σ²/V_f² ~ 0,6–0,9 près d'un bulbe).

## Verdicts

- **C1 : OUI.** T1 est démontré (théorème T1 a–c).
  - Avec le soutien de la loi (U = 𝒰1), aucune charge tiède n'est possible : P ≡ 0, et P = −2πGκρ² < 0 avec cohésion.
  - Avec tout autre U, la loi exacte n'est tenue que par un profil σ(r) unique, fixé galaxie par galaxie par g_b(r). Ce profil n'est pas isotherme, et la loi n'est plus l'état froid.
- **C2 : NON.** Ce n'est CONDITIONNEL qu'à un thermostat extérieur à l'action qui fixerait σ(r) au profil de Jeans requis à environ 1 % près en σ².
  - Vide libre : l'écart à la loi et le poids sont égaux à (1 − k) ; la RAR à 3 % impose σ²/V² ≲ 0,002–0,007.
  - Forme réciproque générale : loi exacte ⇒ k = 1 ⇒ w = −F'(q) ≤ 0 si l'inductance est passive (k_ind ≤ 1) ; si k_ind > 1, la charge est fantôme et découplée.
  - Sans charge de vide (X = kP_c, k = 0,894 pour σ²/V² = 0,1) : énergie non convexe, pas d'état froid, loi non dérivée.
- **C3 : NON compatible** avec l'action actuelle : la Proposition n_vac ≡ 0 est un théorème.
  - La modification minimale est M1 (contrainte en volume, charge de surface négative à la paroi). Elle est à peine admissible : masse négative localisée, chute des lentilles à la paroi, soutien commun qui viole le principe d'équivalence de la charge pour les satellites.
  - M2 (domaine non borné) et M3 (sans contrainte) abandonnent des pièces structurantes.
  - Aucune ne rend C2 positif.
- **C4 : sans objet pour une option retenue.** Valeurs discriminantes :
  - vide porteur : Ω̇ ≈ 0, exclu à ~3σ par Chiba ;
  - option A : Ω̇ ~ −(1,5–5), K_z ≈ 62–67, compatibles ; lentilles au-delà de r_ex et Newman+13 inchangés par rapport à v26.

Limites : statique ; symétrie sphérique pour les chiffres ; distribution isotrope ; κ = 0 hors du § 1(b) ; modèles de la Voie lactée grossiers ; valeurs observationnelles tirées du protocole ou de mémoire (pas de web). L'amplitude du freinage des barres dans l'option A demande un vrai calcul de résonances.
