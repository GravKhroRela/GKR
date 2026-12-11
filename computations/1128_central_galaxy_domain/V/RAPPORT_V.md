# Dossier 1128 — Rapport du vérificateur V

11 déc. 2026. V n'a pas lu E/. Sources lues : PROTOCOLE.md, dossier_1124/BILAN.md, dossier_1127/BILAN.md, dossier_1127/V/ (model.py repris), article_v26_2/gkr_v26_2.tex.
Scripts (python3 -I, numpy/scipy, dans V/) :
- `model.py` (copie de 1127/V : NFW de Dutton & Macciò, Hernquist, gaz β) ;
- `law.py` (𝒱', 𝒰1, inversion de la loi, densité fantôme, pen) ;
- `v1128.py` → `out_v1128.txt` (parois R1/R2, thermalisation, capture et bilan du radiateur par une distribution d'Eddington, profils, ajustements, verdicts) ;
- `dep_check.py` → `out_dep.txt` (appauvrissement hors de la paroi) ;
- `members.py` → `out_members.txt` (R2 appliquée aux membres de Coma) ;
- `chk_law.py` (contrôles : 𝒰1' = q + 𝒱' à 3e-4 près, 𝒰1(a0) = 13/6 a0², inversion à 6e-5).

Cosmologie et grille : celles de 1127 (h = 0,7, Ω_m = 0,30, z = 0,25, f_b = 0,156). Gaz β (f_gas(R500) = 0,12, r_c = 0,1 R500) inclus dans g_b et dans ρ_tot. Le NFW de la charge n'est **pas** contracté (le protocole n'en prévoit pas ; la contraction aggraverait R1).

## Verdict

| Lecture | C1 | C2 (β) | C3 (r_core) | C4 (γ_tot) | Verdict |
|---|---|---|---|---|---|
| **R2** (paroi auto-cohérente) | OUI formel, **mais radiateur impossible** (voir §3) | NON, ⟨β⟩ = 1,04 | NON, pas de cœur | NON, ⟨γ⟩ = 1,73 | **NON** |
| **R1** | sans objet | NON, ⟨β⟩ = 0,99 | NON | PARTIEL, ⟨γ⟩ = 1,33 | **NON** |

Trois constats principaux.

1. **La paroi de R2 n'est pas à 16 kpc.** L'estimation du protocole, r_d ≈ (12/13)σ*²/a0 = 16,25 kpc, suppose q ≈ a0 à la paroi. Or dans R2 la source n'est que la BCG et le gaz, et q(r_d) ne vaut que 0,35–0,76 a0. La paroi auto-cohérente (Δ = 0) est à **38–146 kpc**.
2. **Le fantôme d'une BCG ne fait pas de cœur.** Sa pente est ≥ 1 partout (§4).
3. **R2 n'a pas d'état stationnaire.** La charge de l'amas qui entre dans le domaine y est capturée (τ ~ 2e3). L'énergie disponible ne permet d'en éjecter que 23–28 %, alors qu'il faudrait en éjecter 94–97 %.

Un seul cas donne un PARTIEL : la paroi **forcée** à 16,25 kpc (β = 0,48, log r_core = 1,25, γ = 1,06). C'est un artefact : cette paroi n'est pas solution de Δ = 0, il y a une marche de densité ×3–5 vers le haut, l'ajustement est mauvais (rms 0,2–0,45 dex) et la masse n'est pas conservée. Voir §5.

## 1. Analytique : la paroi de R2

**Dérivation.** On a ρ_ph = q(2 + n)/(4πG r), avec n = dln q/dln r. La condition Δ = 𝒰1(q)/4πG − ρ_ph σ*² + pen = 0, en négligeant pen, donne

  r_d = σ*² q (2 + n) / 𝒰1(q).

- **Limite de la loi d'aire** (q = a0, n = 0, 𝒰1 = 13a0²/6) : r_d = (12/13) σ*²/a0 = **16,25 kpc**. Le protocole est confirmé dans cette limite, et le résultat y est indépendant de toute masse.
- **pen est négligeable.** pen/σ*² = 434 M☉/kpc³, contre ρ_ph(r_d) ≥ 3e5.
- **r_d monte vite quand q < a0,** car 𝒰1 chute (en kpc) :

| q/a0 | n = 0 | n = −0,3 | n = −0,6 |
|---|---|---|---|
| 1,0 | 16,3 | 13,8 | 11,4 |
| 0,9 | 30,5 | 25,9 | 21,4 |
| 0,8 | 41,6 | 35,4 | 29,1 |
| 0,7 | 54,8 | 46,6 | 38,4 |
| 0,6 | 71,8 | 61,1 | 50,3 |

- **Condition pour une paroi vers 16–20 kpc.** Il faut q ≳ 0,9 a0, c'est-à-dire g_b ≳ 3,9 a0 à la paroi, soit M_b(<16 kpc) ≳ 8e11 M☉, et que cela tienne en s'éloignant. Sur la grille, g_b(r_d) ne vaut que 0,16–1,6 a0 et q(r_d) que 0,35–0,76 a0.
- **Paroi auto-cohérente (numérique) : r_d = 38–146 kpc** (moyenne 97) :
  - 38 kpc pour M* = 3e12 et R_e = 20 kpc ;
  - 130–146 kpc pour M* = 7e11.
- **Dépendance en masse.** r_d ne dépend pas de M200 par la charge figée : la coquille extérieure ne crée pas de champ à l'intérieur. Il en dépend seulement par le gaz : au plus 13 kpc d'écart entre 0,4 et 2e15 à BCG fixée. Il dépend surtout de M*. Sans gaz, r_d vaut 38 kpc (3e12, 20 kpc) et jusqu'à 900 kpc (7e11). Dans la queue isotherme d'une BCG de M_b < 4σ*⁴/(G a0) ≈ 1e12 M☉, le coût ne crée pas de paroi (article l. 372) : **pour les BCG légères, c'est le gaz qui place la paroi.**
- **Hystérésis.** Un domaine déjà polarisé reste métastable jusqu'à Δ = B_q = q²/8πG. Ce seuil de retour est à 520–1560 kpc, voire nulle part pour 0,4e15. Le protocole place la paroi à la coexistence (Δ = 0) ; ce choix est conservé, mais la position réelle dépend de l'histoire.
- **q < a0 dans tout le domaine.** Le maximum de q/a0 vaut 0,78–0,996.

## 2. R2 face au texte de la v26 et aux résultats des membres

- **Le texte ne tranche pas.** Le condensat est un seul champ Ψ (l. 215), et P_c,k, la « propre charge » d'un domaine (l. 82, 90), n'est défini ni par position ni par étiquette.
  - R2 est la lecture « par position » : toute la charge |Ψ|² présente où u_k ≠ 0.
  - R1 est la lecture « par étiquette ».
  - L'article dit explicitement que la part revenant à la galaxie centrale « n'est pas fixée par l'action » [O] (l. 211). Il dit aussi qu'entre deux domaines la forme du contact n'est pas fixée [O] (l. 424).
  - **R2 est donc un postulat d'étiquetage, au même titre que R1.**
- **Pour les membres, l'article utilise déjà une lecture de type R1.** La l. 211 (issue de 1124) oppose « sa propre charge », qui fixe le coût, à « la charge de l'amas qui la traverse », qui ne compte que dans le gain.
  - R2 appliquée à tous les domaines contredit ce paragraphe.
  - R2 réservée à la BCG demande une règle supplémentaire qui distingue la centrale des membres. « On possède ce qu'on a thermalisé » ne suffit pas, car les membres sont eux aussi opaques (ci-dessous).
- **« À la limite de la charge qu'il retient » (l. 82).** Dans R2 à l'équilibre, le domaine ne retient que le fantôme, mais il capture tout ce qui le traverse (τ ≫ 1). La variante principale, qui garde le NFW inchangé hors de la paroi, est donc contraire à R2 elle-même (§3, §5).
- **R2 changerait 1124 (Q3) et 1126.** Calcul `members.py` : Coma, NFW 1,3e15 avec c = 4, UDG de M_b = 1e8–1e9 M☉, charge à la loi isolée, v_rel = 1000 km/s.
  - **Opacité.** Le domaine d'une UDG est opaque à la charge de l'amas pour m = 6e-3 eV (τ = 13–160 ; τ = 1 dès m ≈ 3e-3 eV).
  - **Freinage.** Le flux d'impulsion absorbé, ρ_cl v² πr², donne une décélération de la charge du membre de a_drag/g_int = 1,4–255 à 0,3 R200 et de 0,4–82 à 0,5 R200, pour r = 2,5–15 kpc.
  - **Masse balayée.** Elle vaut 0,5 à 20 fois la charge du membre par Gyr.
  - **Conséquence.** La charge serait arrachée aux étoiles. La loi isolée sans effet de champ extérieur (1124 Q3, χ² = 28,7 de 1126) ne tiendrait plus pour les UDG à r ≲ 0,5 R200. C'est le cas « contact commun » que l'article signale déjà comme décapant (l. 424).
  - **Si R2 est universelle, elle détruit le résultat favorable de 1126.**

## 3. C1 : existence, thermalisation et radiateur (R2)

**Existence.** r_d existe sur toute la grille, et q < a0 partout dans le domaine : **C1 OUI formel**.

**Thermalisation par contact.** On prend σ/m = 1,48e15 (m/eV)⁵ cm²/g, ρ = ρ_ph(r_d/2) = 6e5–6e6 M☉/kpc³ et v = √3 σ_1D(r_d) = 1200–2000 km/s, avec σ_1D = 700–1160 km/s tiré du DF d'Eddington.

| m [eV] | t_coll | profondeur optique centre → paroi |
|---|---|---|
| 6e-3 | 4e4 – 5e5 ans | 2e3 – 2,5e3 |
| 1e-2 | 3e3 – 4e4 ans | 2,5e4 – 3e4 |
| 1,8 | ~1e-7 ans | ~5e15 |

Bien moins de 1 Gyr : **le critère de temps de C1 est rempli.** Toute charge de l'amas qui entre est capturée au premier passage.

**Capture.** Le DF d'Eddington isotrope est positif ; ρ_DF/ρ vaut 1,055, 1,003 et 1,000 à 3, 30 et 300 kpc. Le potentiel est celui du NFW total plus la BCG.
- La masse de charge sur des orbites de péricentre < r_d (jusqu'à r200) vaut **M_capt = 1,7e13–2e14 M☉, soit 16–37 fois M_ph(<r_d).**
- Même la charge présente dans r_d dépasse le fantôme d'un facteur 2,6–6,3.

**Le radiateur ne peut pas évacuer la chaleur (problème majeur).**
- Dans un potentiel sphérique statique, un quantum qui quitte le domaine par-dessus la marche garde un péricentre < r_d : il revient en 0,4–1 Gyr. L'évaporation « au-dessus de la marche » (galaxies, l. 424) n'est donc pas un puits ici. La seule sortie est E ≥ 0, c'est-à-dire sortir de l'amas, avec √Ψ(0) = 2500–4300 km/s.
- Par conservation de l'énergie, la masse condensée minimale est M_capt⟨ε_capt⟩/(⟨Ψ_in⟩ + σ*²) = **11 à 28 fois M_ph**.
- La fraction éjectable permise est de 23–28 %, contre 94–97 % nécessaires.
- L'énergie apportée par unité de masse est ~0,77 (Ψ(r_d) + σ*²), c'est-à-dire de l'ordre de σ_amas² à quelques σ_amas². Elle ne peut pas être évacuée.
- **Conséquence.** L'excès s'accumule dans le domaine. Au bord, il n'y a pas de place : q(r_d) + l'excès atteint a0 dès ~(1 − q/a0) r_d² a0/G ≈ 3e11–5e12 M☉. La charge totale présente dans r_d donne déjà q_tot(r_d) = **1,4–3,0 a0**.
- **Dans R2, le domaine de la BCG s'éteint donc** (phase forcée non polarisable, comme la lecture « Gauss » de 1124 V et 1127 V), sauf si l'excès disparaît par un mécanisme hors de l'action.

**C1, en résumé.** OUI selon la lettre du protocole (existence, q < a0, t_th < 1 Gyr). **NON pour l'état stationnaire** que le profil R2 suppose.

## 4. Profils et ajustements

**Profils** (ρ de la charge ; ρ_tot = charge + BCG + gaz) :
- **R2 :** fantôme pour r < r_d (loi 𝒱'(q) = g_b), NFW (1 − f_b) au-delà.
- **R2dep :** à l'extérieur, NFW privé des orbites de péricentre < r_d (DF d'Eddington isotrope ; c'est la seule variante cohérente avec la capture). ρ_dep/ρ_NFW vaut 0,23–0,26 à 1,1 r_d, 0,48–0,53 à 1,5 r_d, 0,63–0,68 à 2 r_d et 0,88–0,92 à 5 r_d. Il tend vers 0 à r_d⁺, ce qui crée un creux. La population restante est biaisée vers des orbites tangentielles.
- **R2shell :** l'excès M_NFW(<r_d) − M_ph est remis entre r_d et 2r_d (conservation de la masse, statique).
- **R2_16 :** paroi forcée à 16,25 kpc (contrôle de l'hypothèse du protocole).
- **R1 :** NFW plus fantôme du domaine de la BCG. Variante principale : source g_b + g_amas (la charge du domaine sent la gravité de la charge de l'amas, le soutien ne lit que son q) et gain total (l. 211/215), d'où r_d = 108–128 kpc et q(r_d) = 0,77–0,86 a0. Autres variantes : gain propre (r_d = 25–38 kpc) ; source g_b seule, gain total (r_d = 452–537 kpc).

**Ajustements :** 3–100 kpc, r_s fixé, résidus en log. La borne basse de r_core est 1e-3 kpc ; log r_core = −3 signifie « pas de cœur ».

| Variante | ⟨γ_tot⟩ (min–max) | C4 | ⟨β⟩ (min–max) | C2 | ⟨log r_core⟩ (min–max) | C3 | Pire |
|---|---|---|---|---|---|---|---|
| **R1** (principale) | 1,333 (1,117–1,734) | PARTIEL | 0,986 (0,973–0,995) | NON | −1,04 (−1,50 à −0,63) | NON | **NON** |
| R1, gain propre | 1,456 (1,218–1,856) | NON | 1,118 (1,095–1,155) | NON | −3 | NON | NON |
| R1, source g_b seule | 1,384 (1,156–1,764) | NON | 1,038 (1,023–1,051) | NON | −3 | NON | NON |
| **R2** (principale) | 1,732 (1,429–2,077) | NON | 1,042 (0,608–1,246) | NON | −1,88 (−3 à 0,88) | NON | **NON** |
| R2dep | 1,787 (1,437–2,208) | NON | 1,122 (0,812–1,250) | NON | −2,55 (−3 à 0,20) | NON | NON |
| R2shell | 1,713 (1,268–2,051) | NON | 1,016 (0,534–1,246) | NON | −1,79 (−3 à 1,10) | NON | NON |
| R2_16 (paroi forcée, artefact) | 1,064 (0,457–1,775) | PARTIEL | 0,482 (0,305–0,627) | OUI | 1,25 (0,92–1,65) | OUI | PARTIEL |
| NFW seul (1127 (i), avec gaz) | 1,398 (1,142–1,855) | NON | 1,000 | NON | −3 | NON | NON |
| **Observé** | 1,16 | | 0,50 | | 1,14 | | |

Les tables point par point sont dans `out_v1128.txt`.

**Lecture.**
- **Pourquoi R2 n'aplatit pas.** La pente du fantôme est −dln ρ_ph/dln r = 1 − n − dln(2 + n)/dln r, avec n = dln q/dln r ≤ 0 autour d'une BCG cuspide (q croît avec g_b). Elle vaut donc ≥ 1 partout : ~1 en champ fort (loi d'aire), plus en champ faible. Mesures pour 1e15 : 1,03–1,15 à 5 kpc, 1,10–1,32 à 10 kpc, et en moyenne sur 5–20 kpc 1,12–1,32. C'est plus raide que le NFW (1,03–1,06). C'est la pente −1 de la loi en champ fort (annexe « La pente centrale de la loi »). La cohésion (ℓ_c² ≈ κa0/2q, ℓ_c ≈ 0,2 kpc) n'agit que sous ~1 kpc.
- **R2 abaisse la charge sans faire de cœur.** Le fantôme vaut seulement 0,17–0,34 fois le NFW à r_d. La charge baisse donc dans r_d, mais sans s'aplatir. ρ_tot est alors dominé par la BCG de Hernquist, plus raide, et γ_tot monte de 1,40 (NFW) à 1,73 : R2 éloigne de Newman sur γ_tot.
- **Les valeurs « favorables » isolées sont des artefacts.** Pour les BCG lourdes (r_d = 38–61 kpc, dans la fenêtre), β = 0,61–0,87 et log r_core ≈ 0–0,9 apparaissent. Ils viennent de la marche montante à r_d, et les ajustements y sont mauvais (rms 0,3–0,5 dex).
- **R1** ajoute un fantôme de pente ~1, proche du NFW : β reste ≈ 0,99, sans cœur. γ_tot baisse un peu (1,40 → 1,33), parce que la charge ajoutée dilue la BCG.

## 5. Problèmes signalés

1. **Paroi du protocole non auto-cohérente.** r_d ≈ 16 kpc demande q ≈ a0 à la paroi, ce qui n'est pas le cas avec la source g_b (BCG + gas) imposée par R2. Si E a pris r_d = 16 kpc, son verdict favorable éventuel est un artefact (R2_16 : PARTIEL, avec β et r_core OUI). Avec la paroi auto-cohérente, tout est NON.
2. **Marche de densité à r_d.** Dans R2, ρ_ph(r_d)/ρ_NFW(r_d) = 0,17–0,34 : la densité **monte** d'un facteur 3–6 en franchissant la paroi vers l'extérieur.
   - Pour la gravité, une marche est admissible (champ continu).
   - Mais un NFW isotrope plein juste dehors contient des quanta qui entrent dans le domaine. Pour des orbites sans collisions et une capture à τ ~ 2e3, le seul extérieur stationnaire est le profil appauvri (ρ → 0 à r_d⁺, anisotrope tangentiel). La variante principale de R2 est donc dynamiquement incohérente.
   - Le profil appauvri, de son côté, n'est pas stationnaire non plus : les orbites capturées vont dans le domaine, et l'excès ne peut pas en sortir (point 3).
3. **Conservation de la masse et de l'énergie.**
   - La « charge en excès expulsée » (convexité) n'a pas de destination. Au bord, elle est hors du domaine, sans soutien, et retombe en un temps de chute libre. Dans le domaine, elle porte q au-delà de a0.
   - L'éjection hors de l'amas est interdite par l'énergie (23–28 % éjectables pour 94–97 % requis).
   - **Le domaine R2 ne survit donc pas** dans la v26 telle qu'écrite. Il faudrait un puits nouveau, ou une phase non sphérique ou dépendante du temps qui remonte les péricentres.
4. **R2 et les membres.** R2 universelle détruit 1124 Q3 et 1126 (décapage par pression dynamique, a_drag/g_int ≫ 1 à r ≲ 0,5 R200 pour m ≥ 6e-3 eV). R2 limitée à la BCG demande un postulat de plus.
5. **Position de la paroi et hystérésis.**
   - Le seuil de retour, Δ = q²/8πG, place la paroi d'un domaine né avant l'assemblage de l'amas à 520–1560 kpc ou plus, et non à Δ = 0.
   - D'après 1114, une paroi libre se comprime vers la loi d'aire.
   - La position est donc historique ; V a suivi le protocole (Δ = 0).
6. **R1, choix non fixés.** La source de la loi (g_b seule ou g_b + g_amas) et le gain (propre ou total) ne sont pas fixés par le protocole : r_d va de 25 à 537 kpc selon le choix. Aucun choix ne change le verdict : β ∈ [0,97 ; 1,16], pas de cœur.

## Conclusion pour le BILAN

- **R1 donne NON.** Il ne fait que rajouter une charge de pente ~1.
- **R2 donne NON** et n'a pas d'état stationnaire. Son fantôme est trop faible et de pente ≥ 1. La charge de l'amas capturée ne peut être ni condensée (loi d'aire) ni éjectée (énergie). Appliquée aux membres, R2 détruit les résultats de 1124 et 1126.
- **La piste 1 de 1127 ne fournit pas de cœur d'amas dans la v26.**
