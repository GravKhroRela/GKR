# 1133 — RAPPORT V : peut-on relever m à 10–300 eV ?

V, 11 déc. 2026. Je n'ai rien lu sous E/. Sources : PROTOCOLE.md ; article v26_2 (l. 80 fenêtre de m, l. 105 contact, l. 215 phases, l. 211 membres d'amas, l. 224–227 cosmologie, annexes « La charge » l. 377–432 dont Voie de Bose et Convergence thermodynamique, « Secteur primordial » l. 493–509) ; BILAN 1096, 1111, 1116, 1117, 1123, 1130, 1131.
Scripts (python3 -I, numpy) : `v1133_micro.py` (σ/m, a, ka, libre parcours, T_osc, n/s) → out_micro.txt ; `v1133_degen.py` (dégénérescence D, n a³, rapport cohésion/pression thermique, Jeans quantique) → out_degen.txt ; `v1133_bullet.py` (fraction de masse du centre polarisé de 1131) → out_bullet.txt ; `v1133_relic.py` (variante relique thermique) → out_relic.txt.

## Verdict

| m | O1 cosmo | O2 amas | O3 galaxies polarisées | O5 : où la charge devient non dégénérée | **Verdict** |
|---|---|---|---|---|---|
| 10 eV | sans objet si condensat non thermique | satisfait (λ = 0) | rien ne l'exclut (fluide déjà dans la fenêtre actuelle) | cœurs d'amas (λ = 0 : sans effet) et Voie lactée ≳ 100 kpc seulement | **CONDITIONNELLE** (sans intérêt pour le but) |
| 30 eV | idem | idem | test X des elliptiques (McDaniel) devient pertinent | Voie lactée à la corotation (D ≈ 0,4–0,5), elliptiques ≳ 10 kpc ; naines non | **CONDITIONNELLE** |
| 100 eV | idem | idem | idem ; ka ≈ 0,1–3 (fin de Born) | toute la Voie lactée hors bulbe ; naines à ~1 kpc (D ≈ 1) ; centres de naines non (D = 11–370) | **CONDITIONNELLE** |
| 300 eV | idem | idem | idem ; ka ≫ 1, n a³ ~ 1–100 | centres de naines peu denses (type DDO 154 : D ≈ 0,1–0,5) ; centres denses encore condensés (D ≈ 5–30) | **CONDITIONNELLE** |

**Condition commune** : l'état cosmologique de la charge. La v26 le fixe dans le texte (production hors équilibre de type Affleck–Dine, jamais thermalisée, λ = 0 dans le fond) mais ne l'a calculé que pour mc² ~ 1 eV. Si cette production tient à la masse visée → **OUVERTE** vis-à-vis des données (O1, O2 ; O3 sans donnée qui tranche). Si la charge était une relique thermique → **FERMÉE** pour les quatre masses (Lyman-α).

**Aucune contrainte [OBS] connue n'exclut 10–300 eV** sous l'hypothèse de la v26 (condensat non thermique). Les obstacles sont [CONS] : sous la construction v26 écrite (soutien complet), une charge non dégénérée ne réalise pas la loi (1116) ; il faut donc la construction du « halo polarisé tiède » avant que le test observationnel décisif (formes X des elliptiques, fusions, SPARC des bulbes) puisse être fait. **Fenêtre relevée la plus large compatible avec les données : 10–300 eV (et au-delà), conditionnellement**. Seule ~100–300 eV (et plutôt ≳ 300–500 eV pour les centres denses) sert le but « centre des naines tiède ».

---

## O1 [OBS] Cosmologie

**Ce qui fixe l'état dans la v26.** Annexe « Secteur primordial » : n_c/s ≃ 0,44 (1 eV/mc²) ; « le condensat doit être produit hors équilibre, dans un état cohérent de charge nette, jamais thermalisé, ce qui est naturel pour un champ couplé seulement à la gravitation » [D] ; mécanisme d'Affleck–Dine [Ca], oscillation à T_osc ≃ 15 TeV (mc²/eV)^{1/2}, termes non quadratiques réduits de 10¹⁸⁰ aujourd'hui ; λ₄ = 0. Dans le fond, λ = 0 annule le contact (g ∝ λ³). Il n'existe donc **aucun canal de thermalisation cosmologique** : l'état est un condensat non thermique, poussière froide exacte au-delà de la longueur de Jeans quantique.

**Conséquences, sous cette hypothèse :**
- **Lyman-α** : les bornes « reliques thermiques chaudes » (m_th ≳ quelques keV, de mémoire ~3–5 keV, Iršič et al. 2017) portent sur la vitesse d'agitation primordiale ; un condensat cohérent n'en a pas. La seule échelle est la longueur de Jeans quantique, (π³ħ²/Gρ̄m²)^{1/4} : 6,7 kpc à 2e-20 eV (c'est la borne basse de l'article), **3e-10 kpc à 10 eV, 5e-11 kpc à 300 eV**. Sans objet.
- **N_eff / BBN** : la charge est non relativiste dès T_osc = 47 TeV (10 eV) à 260 TeV (300 eV) ; ρ_Ψ/ρ_rad ~ 1e-14 à T_osc (article). ΔN_eff ≈ 0. Sans objet.
- **Tremaine–Gunn** : borne de Pauli, propre aux fermions ; Ψ est un boson. L'analogue (densité d'espace des phases ≤ densité primordiale, Liouville) est inopérant puisque la densité primordiale d'un condensat est quasi infinie. Sans objet.
- **Satisfaction du n/s requis** : 4,4e-2 (10 eV) à 1,5e-3 (300 eV), toujours ≫ asymétrie baryonique ; dans la forme de l'article, n/s ~ ε(M_UV/M_Pl)^{3/2} est à peu près indépendant de m (estimation V), d'où M_UV plus bas d'un facteur ~(m/1 eV)^{2/3} ≈ 5–45. Absence de Q-balls et de fragmentation **à revérifier** à ces m [CONS].

**Variante relique thermique (ce n'est pas la v26)** : un boson complexe découplé relativiste donne le bon n/s si g*s_dec = 12,6 / 38 / 126 / 379 pour 10 / 30 / 100 / 300 eV (au-dessus de 100 eV, surproduction sans dilution dans le Modèle standard) ; ΔN_eff = 0,9 / 0,2 / 0,04 / 0,01. Surtout, ce serait de la matière noire chaude ou tiède de 10–300 eV, exclue de loin par Lyman-α (de mémoire, m_th ≳ 3–5 keV). **FERMÉE pour toute la grille.** À noter : la phrase de l'article « un boson thermique découplé n'en fournit qu'une fraction » n'est vraie que pour m ≲ 1–10 eV ; à relever m, il faut la remplacer par l'argument Lyman-α [CONS, texte].

**Point fin.** L'état *dans les galaxies* ne dépend pas de l'état cosmologique : en phase polarisée la charge entre par la paroi à ~√2 σ*, collisionne (σ/m énorme) et se thermalise localement ; sa dégénérescence est fixée par (ρ, T) locaux (O5). L'état cosmologique ne sert qu'à O1, mais il y est décisif.

## O2 [OBS] Amas et collisions

- Amas (et cœurs d'amas) non polarisables dans la v26 : λ = 0, σ = 0. Boulet (< 0,7–1,25 cm²/g), doubles reliques (< 0,22), formes (σ/m = 0,1 permis) **satisfaits pour tout m** : le contact n'y existe pas, quel que soit m.
- **Membres d'amas** (article l. 211) : les galaxies membres au-dessus de V ≃ 30–55 km/s sont polarisées, leur charge est un fluide. Si le contact est « commun » (la charge de l'amas qui traverse le domaine d'un membre y diffuse), le domaine d'un membre est opaque au flux de l'amas : estimation V, pression dynamique ρ_cl v² ≫ liaison du halo du membre (ordre 20× pour ρ_cl = 1e6 M☉/kpc³, v = 1000 km/s, R = 30 kpc, M = 1e11 M☉) → décapage. Mais c'est déjà vrai dans la fenêtre actuelle (opaque dès σ/m ~ 1e5, m ~ 1e-2 eV) ; **ce n'est pas une conséquence du relèvement de m**. Fourche de construction déjà notée « O » dans l'article (contact propre au domaine vs commun). Si le contact ne lit que la charge propre du domaine (lecture naturelle de X = P_v + Σλ_k P_c,k), pas d'effet.
- **Centre polarisé de 1131 (15–42 kpc)**, s'il était adopté (il est NON ADMISSIBLE) : il serait un fluide. Fraction de masse en jeu (NFW, c = 4–6) : 1,7–4,4 % de M(< 250 kpc), 6–19 % de M(< 100 kpc). Même entièrement arrachée, une composante fluide de quelques % reste sous la sensibilité du test masse/lumière du Boulet (de mémoire, perte ≲ 20–30 %). De plus, en régime fluide non dégénéré, 1131(ii) a montré qu'il ne fait pas de cœur sans mélange d'entropie. **Ne change pas le verdict.**

## O3 [OBS] Phase polarisée (galaxies)

Chiffres (out_micro.txt), κ = 0,1 kpc², λ = 1 :

| m (eV) | a (m) | σ/m Born (cm²/g) | ka (v = 50 / 200 / 1000 km/s) | σ/m plafonné unitarité (v = 200) | libre parcours (0,01 M☉/pc³) |
|---|---|---|---|---|---|
| 10 | 3,2e-9 | 1,5e20 | 1e-5 / 5e-5 / 3e-4 | 1,5e20 | 100 m |
| 30 | 8,7e-8 | 3,6e22 | 1e-3 / 4e-3 / 2e-2 | 3,6e22 | 0,4 m |
| 100 | 3,2e-6 | 1,5e25 | 0,14 / 0,55 / 2,7 | 1,1e25 | 1 mm |
| 300 | 8,7e-5 | 3,6e27 | 11 / 44 / 220 | 1,8e24 | 8 mm |

(1096 retrouvé : σ/m = 1,48e15 (m/eV)⁵ ; ka ≤ 6e-8 à 1,8 eV.)

**Constat V nouveau** : ka = 1 vers 80–160 eV, et le paramètre de gaz n a³ atteint 1e-4–1e-2 à 100 eV, **0,8–85 à 300 eV** (ρ = 0,01–1 M☉/pc³). Au-dessus de ~100 eV, l'identification « g ↔ diffusion en onde s de Born » (hypothèse [P] de l'article) sort de son domaine : la section efficace sature (≤ 8π/k²) et le gaz n'est plus dilué. La charge reste un fluide (libre parcours ≤ cm), mais son équation d'état microscopique n'est plus le champ moyen [CONS].

**L'essentiel pour O3** : la charge polarisée est **déjà un fluide collisionnel dans la fenêtre actuelle** (σ/m ≥ 1e5 cm²/g au-dessus de 1e-2 eV, article). Relever m ne change pas la collisionnalité, il change l'état : superfluide au repos (c_s ~ 1–11 km/s) → fluide normal tiède (c_s ~ σ ~ V). Donc :
- **Fusions de deux galaxies polarisées** : décalage charge/étoiles et chocs dans les deux cas ; prédiction déjà ouverte dans l'article. Je ne connais **aucune mesure publiée** de décalage masse sombre/étoiles dans des fusions galaxie–galaxie (domaines polarisés, V ≲ 300 km/s) assez précise pour trancher. Les systèmes de type « Boulet » mesurés sont des amas ou groupes massifs (non polarisables). Piste possible, de mémoire et non vérifiée : le scénario « bullet dwarf » des galaxies pauvres en matière noire NGC 1052-DF2/DF4 (van Dokkum et al. 2022) suppose une matière noire qui traverse ; avec une charge fluide, elle resterait avec le gaz. Test indicatif, dépendant du modèle.
- **Formes des halos d'elliptiques (McDaniel et al. 2021)** : c'est **le seul test qui discrimine le relèvement de m**. Une charge froide à la loi a la forme de la densité fantôme (fixée par les baryons), d'où le « pas de contrainte nouvelle » de 1096. Une charge tiède non dégénérée est un fluide à pression isotrope, barotrope : ses isodensités suivent les équipotentielles, comme un SIDM à σ/m → ∞, donc plus rondes. Les elliptiques X de l'article (NGC 720, 1521, 4125, 6482 ; V ~ 250–300 km/s) deviennent non dégénérées à ≳ 20–45 eV (≳ 35–80 eV vers 3 kpc ; bulbes ~ 60–230 eV). La borne de McDaniel et al. sur σ/m n'est pas fournie ici ; je ne la cite pas de mémoire. **À calculer** dès que la construction tiède existe : ellipticité des isophotes X prédite par une charge barotrope vs observée. Non décisif aujourd'hui.
- **Satellites** : poussière (λ = 0) dans le domaine de l'hôte (article l. 215), non concernés — sauf la fourche « contact commun » (voir O2), indépendante de m.
- **Échauffement sans refroidissement** : un fluide normal chauffé par barres, satellites et fusions ne rayonne pas ; la chaleur ne sort que par évaporation à la paroi ou conduction (supprimée, libre parcours ≪ taille). τ ne peut que croître. Conséquence [CONS] pour la loi (voir O4), pas une donnée.

## O4 [CONS] Contraintes de construction

| Contrainte | Origine | Si la charge polarisée est tiède et non condensée |
|---|---|---|
| **m ≲ 1,8 eV** (« condensation de la charge des groupes », Voie de Bose) | [CONS] : exactitude de la loi par un condensat au repos + normale uniforme sans force | **Tombe** (c'est exactement ce qu'on abandonne). Mais elle est remplacée par l'exigence d'une nouvelle construction (ci-dessous). |
| **Fenêtre 1111 (6e-3–1,2e-2 eV)** : évaporation rapide de la chaleur | [CONS] : la charge doit finir au repos | **Tombe** en tant que fenêtre. Le théorème H, la convexité et l'unicité de la loi à λ = 1 (T1–T3) restent formellement, mais l'équilibre de Bose–Einstein non dégénéré n'est plus « condensat à la loi » : l'état final est un gaz tiède dont l'équilibre n'est pas la loi sous soutien complet. Le goulot g_b (≤ 150 kpc) reste. |
| **Poussée de flux ∝ m⁵ (1117)** | [CONS] : condensat opaque poussé par la normale chaude | **Tombe** sous cette forme (plus de condensat séparé). Remplacée par : la chaleur injectée s'accumule dans un fluide qui ne rayonne pas (τ croît). **Reste** comme problème d'énergie. |
| **Thermalisation 1096 (m ≳ 4e-3 eV)** | [CONS]+[P] | **Satisfaite** a fortiori. La réserve de localité (contact local à l'échelle de de Broglie) **reste et s'aggrave** : ka ≳ 1 et n a³ ≳ 1 au-dessus de ~100 eV. |
| **Rayon de Thomas–Fermi π√κ ≈ 1 kpc (1131)** | [CONS] : polytrope n = 1 de la pression de contact 2πGκρ² | Le **coefficient est indépendant de m** et ne demande pas de condensat : la pression de cohésion survit dans un gaz (rapport cohésion/thermique 2πGκρ/σ² : 0,1–1,2 dans les naines, ~1e-3 dans la Voie lactée). Deux réserves : (i) pour un gaz de Bose non condensé, l'échange double l'énergie d'interaction (Hartree–Fock : g n² au lieu de g n²/2), soit κ_eff = 2κ si le contact est microscopique (de mémoire, résultat standard) → κ à réajuster sur SPARC ; (ii) au-dessus de ~100 eV le champ moyen n'est plus valide (n a³ ≳ 1). La « boule de 1 kpc » de l'excès non soutenu (1131) disparaît : l'excès est tenu par la pression thermique. |
| **τ < 0,03 (SPARC sous soutien complet)** | [CONS] (1116 : « propre à cette construction ») | **Incompatible** avec σ ≈ V/√2 (τ = 1) sous la v26 écrite : sans condensat, la charge chaude n'est tenue que par les baryons, aucun équilibre de masse finie (1116 Q1). **Bloquant** : le halo tiède exige une nouvelle forme du soutien (rotors revus, décision de l'auteur). |
| **Thermostat** (1116, 1130) | [CONS] | **Reste** : rien ne règle σ sur V ; l'entropie est héritée (paroi, chocs). |
| **Production Affleck–Dine** | [Ca] à ~1 eV | **À refaire** à 10–300 eV (M_UV, Q-balls, fragmentation). Texte « relique thermique = fraction » à corriger. |
| Borne basse 2e-20 eV (Lyman-α, Jeans quantique) | [OBS] | Sans effet. |
| Lissage ℓ_Ψ ≫ ħ/mσ | [CONS] | Plus facile (ħ/mσ ~ 1e-5 m). |

## O5 [OBS+CONS] Cohérence : où la charge est-elle non dégénérée ?

D = n λ_T³, kT = mσ², σ = V/√2, densités de la loi (isotherme ρ = V²/4πGr² ou valeurs typiques). Masse où D = 2,6 (fin du condensat) et D = 0,1 (non dégénéré net) ; D ∝ m⁻⁴ (out_degen.txt) :

| Lieu | ρ (M☉/kpc³) | σ (km/s) | m(D = 2,6) | m(D = 0,1) | D à 10 / 30 / 100 / 300 eV |
|---|---|---|---|---|---|
| Cœur d'amas (1130) | 1e7–3e8 | 600–900 | 5–16 eV | 11–36 eV | 0,2–17 / 2e-3–0,2 / … |
| Voie lactée, corotation 6,6 kpc | 1,3e7 | 163 | 19,5 | 44 | 37 / 0,46 / 4e-3 / 5e-5 |
| Voie lactée, 30 kpc | 8,2e5 | 141 | 11 | 25 | 3,6 / 0,04 / … |
| Voie lactée, 100 kpc | 7,4e4 | 141 | 6 | 13 | 0,3 / 4e-3 / … |
| Naine, 1 kpc (V = 50) | 4,6e7 | 35 | 84 | 190 | 1e4 / 160 / 1,3 / 0,016 |
| Centre type DDO 154 | 3e7 | 15 | 143 | 324 | 1e5 / 1400 / 11 / 0,14 |
| Centre de naine 0,1 M☉/pc³ | 1e8 | 15 | 194 | 438 | … / 37 / 0,45 |
| Centre dense 0,3 M☉/pc³ | 3e8 | 10 | 345 | 780 | … / 370 / 4,6 |

Accord avec 1130 (9–33 eV amas, 19 eV corotation, 65–260 eV naines) à un facteur ~1,3 près selon les densités retenues.

- **10 eV** : rien d'utile ne se décondense (seulement λ = 0 dans les amas, et l'extérieur de la Voie lactée).
- **30 eV** : la Voie lactée devient tiède à la corotation (D ≈ 0,5) — c'est la masse minimale pour la piste « barres » ; naines toujours condensées.
- **100 eV** : la Voie lactée entière (hors bulbe) est tiède ; naines tièdes vers 1 kpc, centres encore condensés.
- **300 eV** : centres de naines peu denses (DDO 154) tièdes ; les plus denses (≥ 0,3 M☉/pc³, σ ≈ 10 km/s) restent condensés jusqu'à ~350–800 eV. Avec la cohésion, les densités centrales sont plafonnées (relation de Donato ρ₀r₀ ≈ 140 M☉/pc² → ρ₀ ≈ 0,14–0,3 M☉/pc³ pour r₀ = 0,5–1 kpc), donc **~300 eV est le seuil réaliste, ~500 eV pour une marge**.

**Existe-t-il un m qui rende tiède le centre des naines sans contredire O1–O3 ?** Oui pour les données, conditionnellement : **m ≈ 300 eV (≳ 200 eV pour les naines typiques)**, sans conflit O1 (si non thermique), O2 (λ = 0) ni O3 (aucune donnée tranchante connue). Mais à cette masse : (i) le régime microscopique du contact est hors validité (ka ≫ 1, n a³ ≳ 1) ; (ii) toutes les galaxies, bulbes compris (≳ 60–230 eV), sont tièdes, et 1116 a montré qu'une charge isotherme en gravité complète échoue dans les bulbes compacts et prédit une bosse de transition absente de SPARC — résultat [OBS] *pour cette construction-là* ; la construction tiède à venir devra l'éviter ; (iii) le test X des elliptiques (McDaniel) devient pertinent.

## Hypothèse clé non tranchée

**L'état cosmologique de la charge**, et plus précisément : la production non thermique (Affleck–Dine) tient-elle à 10–300 eV, sans Q-balls ni fragmentation et sans population relativiste ? La v26 l'affirme dans son principe ([D] : hors équilibre, couplage gravitationnel seul, λ = 0 dans le fond) mais ne l'a calculée qu'à ~1 eV ([Ca]). Si oui, aucune donnée cosmologique ne borne m par le haut dans cette plage ; si la charge devait être thermique, la fenêtre est fermée (Lyman-α).

En second rang (construction, pas données) : **la forme du soutien** qui permettrait à une charge non dégénérée de porter la loi (sans quoi τ = 1 détruit la loi sous la v26 écrite), et **la fourche « contact propre au domaine / commun »**, déjà ouverte et indépendante de m.

## Mémoire / hors des sources fournies
Borne Lyman-α des reliques thermiques (~3–5 keV, Iršič et al. 2017) ; Tremaine–Gunn propre aux fermions ; facteur 2 d'échange de Hartree–Fock pour un gaz de Bose non condensé ; sensibilité du test masse/lumière du Boulet (~20–30 % de perte) ; masse du sous-amas du Boulet (~1–2e14 M☉) ; scénario « bullet dwarf » de DF2/DF4 (van Dokkum et al. 2022) ; densités typiques des centres de naines et de la Voie lactée. La valeur numérique de la borne de McDaniel et al. 2021 n'est pas utilisée.
