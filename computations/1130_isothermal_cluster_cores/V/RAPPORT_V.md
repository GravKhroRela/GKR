# Dossier 1130 — Rapport du vérificateur V

11 déc. 2026. V n'a pas lu E/. Sources lues : PROTOCOLE.md, l'addendum C6 du coordinateur (reçu avant les résultats), 1127/V et 1128/V (code), BILAN 1116, 1117, 1122, 1123, 1129, et article_v26_2/gkr_v26_2.tex (l. 80, 345, 400, 416–424, 450).

Scripts (python3 -I, numpy/scipy, dans V/) :
- `model.py` : copie de 1127/V (NFW de Dutton & Macciò à z = 0,25 et h = 0,7, Hernquist avec a = R_e/1,8153) ;
- `iso.py` : sphère isotherme dans le potentiel charge + BCG, raccord en r1, ajustements, dispersion de la BCG ;
- `v1130.py` → `res_v1130.json` (grille complète) ;
- `a1130.py` → `out_v1130.txt` (tables et verdicts) ;
- `c6_extra.py` → `out_c6.txt` (C6 structurel, unicité) ;
- `b1130.py` → `out_b1130.txt` (partie B).

## Verdict

| Partie | Résultat |
|---|---|
| **A(a)** (σ_c libre, 200–500 km/s) | **NON.** Au meilleur σ_c = 500 km/s (bord de la plage) : C4 PARTIEL, C2 PARTIEL, C3 NON. Aucun σ_c de la plage ne passe, même en PARTIEL. |
| **A(b)** (σ_c = σ de la BCG, sans paramètre) | **NON** sur C2, C3 et C4. ⟨γ_tot⟩ = 1,42, ⟨β⟩ = 0,96, ⟨log r_core⟩ = −1,5 (pas de cœur). |
| C5 | OUI pour (b), et pour (a) jusqu'à 600 km/s. |
| **C6** (domaine polarisé : q < a0 pour r < r1) | **NON en tout point, pour toute règle et tout σ_c.** C'est structurel : le raccord en masse impose q(r1) = q_NFW(r1) ≥ 1,19 a0 pour r1 ≤ 200 kpc. C5 et C6 sont incompatibles. |
| **B** | **NON.** Charge fortement dégénérée pour toute m de la fenêtre (m_crit = 8–32 eV au cœur des amas). La phase y est figée, donc sans collisions. Même à λ = 1, on serait en régime fluide sans conduction utile. Aucun thermostat admissible. |

**Verdict global : NON.** Le test sans paramètre A(b) échoue, et l'hypothèse « domaine polarisé au centre » est exclue par C6 avant même le test des données.

## Contrôles numériques (out_v1130.txt, en-tête)

| Contrôle | Résultat | Attendu |
|---|---|---|
| Sphère isotherme sans BCG, ρr²·4πG/2σ² à 3e4 kpc | 0,987 | → 1 (limite de la sphère isotherme singulière) |
| ρ(r_King)/ρ0 | 0,345 | ≈ 0,33 |
| Résidu de l'équation de Jeans hydrostatique, 0,1–200 kpc | ≤ 6e-6 | 0 |
| Continuité en r1 : Δln ρ, Δln M | ≤ 4e-6 | 0 |
| Ajustement d'un NFW pur | β = 1,000, log r_c → borne −3 | β = 1 |
| Ajustement d'une gNFW de β = 0,5 | 0,500 | 0,5 |
| Ajustement d'une cNFW de r_c = 13,8 kpc | log r_c = 1,140 | 1,140 |

**Unicité.** Dans toute la plage du protocole (558 cas), le raccord a **une seule solution** (ρ0, r1). La racine se trouve juste au-dessus de l'apparition de la paire de croisements densité iso/NFW. Le balayage la localise par bisection, car un balayage grossier la manquait.

## Partie A

Le modèle suit exactement le protocole :
- charge isotherme maxwellienne de σ_c uniforme pour r < r1, dans le potentiel charge + BCG (les coquilles extérieures n'ajoutent qu'une constante) ;
- (1 − 0,156) × NFW figé au-delà de r1 ;
- densité et masse continues en r1 ;
- gaz omis, comme le prévoit le protocole.

Grandeurs mesurées :
- γ_tot : ajustement de ρ_charge + ρ_BCG sur 0,003–0,03 r200 ;
- β (gNFW) et r_core (cNFW) : ajustement de ρ_charge sur 3–100 kpc, avec r_s fixé au NFW (326, 483 et 650 kpc).

### A(a) : moyennes sur les 18 points en fonction de σ_c (extrait ; table complète dans out_v1130.txt)

| σ_c [km/s] | ⟨r1⟩ (min–max) [kpc] | ⟨ρ0⟩ [M☉/kpc³] | ⟨γ_tot⟩ | C4 | ⟨β⟩ | C2 | ⟨log r_c⟩ | C3 | Pire | C5 | q_max/a0 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 200 | 2,1 (0,5–5,0) | 1,1e9 | 1,422 | NON | 1,002 | NON | −3,0 | NON | NON | OUI | 2,24–3,25 |
| 300 | 5,7 (1,3–13,7) | 4,6e8 | 1,426 | NON | 1,002 | NON | −2,56 | NON | NON | OUI | 2,17–3,25 |
| 400 | 13,4 (2,7–31,6) | 2,3e8 | 1,405 | NON | 0,940 | NON | −1,06 | NON | NON | OUI | 2,04–3,24 |
| 450 | 20,1 (3,8–46,4) | 1,6e8 | 1,371 | NON | 0,876 | NON | −0,33 | NON | NON | OUI | 1,94–3,23 |
| 480 | 25,6 | 1,4e8 | 1,345 | NON | 0,828 | PARTIEL | −0,10 | NON | NON | OUI | 1,88–3,22 |
| **500** | 30,1 (5,4–67,7) | 1,2e8 | 1,327 | PARTIEL | 0,792 | PARTIEL | 0,02 | NON | **NON** | OUI | 1,83–3,22 |
| *550* | 45,1 (8,0–99,8) | 8,7e7 | 1,284 | PARTIEL | 0,688 | PARTIEL | 0,27 | NON | NON | OUI | 1,68–3,20 |
| *600* | 68,5 (12,8–154) | 6,3e7 | 1,256 | PARTIEL | 0,573 | OUI | 0,94 | OUI | PARTIEL | OUI | 1,49–3,17 |
| *650* | 116,5 (23–282) | 4,2e7 | 1,263 | PARTIEL | 0,447 | OUI | 1,30 | OUI | PARTIEL | NON | 1,21–3,12 |
| *700* | 437 (43–1242) | 2,8e7 | 1,257 | PARTIEL | 0,339 | OUI | 1,56 | PARTIEL | PARTIEL | NON | 1,18–3,01 |

Les lignes en italique sortent de la plage du protocole : elles sont diagnostiques et n'entrent pas dans le verdict. Au-delà de 700 km/s apparaissent plusieurs branches et des points sans solution (12 sur 18 à partir de 800 km/s) : V ne les exploite pas.

**Verdict A(a) : NON.**
- Le meilleur σ_c est 500 km/s, au bord de la plage. Le pire critère y est C3 : log r_core = 0,02, écart 1,12.
- Plage où tous les critères sont au moins PARTIEL : **aucune** dans 200–500. Hors protocole, 600–700 km/s.
- Plage par critère :
  - β ≥ PARTIEL dès 480 km/s ;
  - γ_tot ≥ PARTIEL dès 490 km/s ;
  - r_core ≥ PARTIEL seulement à 600–700 km/s.
- Point par point, à 500 km/s : 2 OUI, 3 PARTIEL et 13 NON sur 18. Les OUI sont 0,4e15/0,7e12/20 kpc et 0,4e15/1,5e12/40 kpc, avec r1 = 53–60 kpc.
- Les trois BCG compactes (M* = 3e12, R_e = 20 kpc) n'ont **jamais** de cœur dans 200–500 km/s (r1 ≤ 6 kpc, β = 1,00).
- Table point par point du meilleur σ_c : dans out_v1130.txt.

**Pourquoi.** L'isotherme ne peut se raccorder au NFW qu'à un rayon où la dispersion propre du NFW, approfondie par la BCG, vaut σ_c. Pour un amas de 0,4 à 2e15 M☉, cela ne donne un cœur de 10–20 kpc que pour σ_c ≈ 600–650 km/s. À 300–400 km/s, le raccord tombe à r1 = 1–30 kpc et la charge reste en cuspide. La BCG comprime encore le cœur : c'est l'effet connu des baryons sur les cœurs isothermes.

### A(b) : σ_c = dispersion de la BCG

On prend σ_los moyenné en luminosité dans l'ouverture R < R_e, avec un Jeans isotrope dans le potentiel BCG + NFW complet.

| M200 | M* | R_e | σ_ap (BCG + NFW) | σ_3D (r < R_e) | σ_ap (BCG + (1−f_b) NFW) | σ_ap (BCG seule) | σ autocohérent | r1 | ρ0 | γ_tot | β | log r_c | q_max/a0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0,4e15 | 0,7e12 | 20 | 281 | 267 | 265 | 151 | 264 | 5,8 | 2,5e8 | 1,439 | 1,015 | −3,00 | 2,23 |
| 0,4e15 | 0,7e12 | 40 | 336 | 316 | 311 | 107 | 310 | 18,7 | 6,2e7 | 1,178 | 0,878 | 0,33 | 2,13 |
| 0,4e15 | 1,5e12 | 20 | 324 | 315 | 310 | 221 | 310 | 3,8 | 3,9e8 | 1,648 | 1,004 | −3,00 | 2,25 |
| 0,4e15 | 1,5e12 | 40 | 355 | 337 | 332 | 156 | 331 | 14,7 | 9,1e7 | 1,364 | 0,946 | −0,03 | 2,16 |
| 0,4e15 | 3e12 | 20 | 392 | 390 | 381 | 312 | 381 | 2,7 | 5,4e8 | 1,875 | 1,000 | −3,00 | 2,26 |
| 0,4e15 | 3e12 | 40 | 387 | 374 | 366 | 221 | 366 | 10,4 | 1,4e8 | 1,537 | 0,996 | −0,82 | 2,20 |
| 1e15 | 0,7e12 | 20 | 306 | 289 | 288 | 151 | 287 | 6,6 | 2,6e8 | 1,319 | 1,015 | −3,00 | 2,74 |
| 1e15 | 0,7e12 | 40 | 379 | 352 | 350 | 107 | 349 | 20,0 | 6,7e7 | 1,177 | 0,857 | 0,42 | 2,65 |
| 1e15 | 1,5e12 | 20 | 346 | 334 | 330 | 221 | 330 | 4,3 | 4,2e8 | 1,496 | 1,007 | −3,00 | 2,76 |
| 1e15 | 1,5e12 | 40 | 395 | 372 | 368 | 156 | 367 | 16,5 | 9,5e7 | 1,316 | 0,921 | 0,14 | 2,67 |
| 1e15 | 3e12 | 20 | 411 | 405 | 397 | 312 | 397 | 3,0 | 6,0e8 | 1,714 | 1,000 | −3,00 | 2,77 |
| 1e15 | 3e12 | 40 | 425 | 405 | 400 | 221 | 400 | 12,1 | 1,5e8 | 1,468 | 0,979 | −0,38 | 2,70 |
| 2e15 | 0,7e12 | 20 | 328 | 307 | 307 | 151 | 306 | 7,2 | 2,8e8 | 1,240 | 1,014 | −3,00 | 3,21 |
| 2e15 | 0,7e12 | 40 | 413 | 382 | 382 | 107 | 380 | 20,7 | 7,3e7 | 1,174 | 0,843 | 0,47 | 3,12 |
| 2e15 | 1,5e12 | 20 | 365 | 349 | 347 | 221 | 346 | 4,8 | 4,4e8 | 1,380 | 1,010 | −3,00 | 3,22 |
| 2e15 | 1,5e12 | 40 | 429 | 400 | 399 | 156 | 398 | 17,7 | 1,0e8 | 1,274 | 0,903 | 0,24 | 3,14 |
| 2e15 | 3e12 | 20 | 427 | 418 | 411 | 312 | 411 | 3,3 | 6,4e8 | 1,569 | 1,001 | −3,00 | 3,23 |
| 2e15 | 3e12 | 40 | 456 | 432 | 428 | 221 | 428 | 13,4 | 1,5e8 | 1,398 | 0,965 | −0,18 | 3,17 |

Les colonnes r1 à q_max/a0 utilisent σ_ap (BCG + NFW). Moyennes sur la grille :

| Variante de σ_BCG | ⟨σ⟩ [km/s] | ⟨γ_tot⟩ (écart) | C4 | ⟨β⟩ (écart) | C2 | ⟨log r_c⟩ (écart) | C3 | Verdict |
|---|---|---|---|---|---|---|---|---|
| **Référence : ouverture, BCG + NFW** | 375 | 1,420 (0,26) | NON | 0,964 (0,46) | NON | −1,49 (2,63) | NON | **NON** |
| BCG + (1−f_b) NFW | 354 | 1,427 (0,27) | NON | 0,981 (0,48) | NON | −1,74 | NON | NON |
| Autocohérent (BCG + charge finale) | 353 | 1,427 (0,27) | NON | 0,982 (0,48) | NON | −1,75 | NON | NON |

- Par masse, dans la référence : γ_tot = 1,51, 1,42 et 1,34 ; β = 0,97, 0,96 et 0,96 (pour 0,4, 1 et 2e15).
- r1 = 2,7–20,7 kpc, donc C5 OUI.
- Les σ_BCG obtenus (281–456 km/s) tombent dans la zone où A(a) donne déjà NON. Il leur manque environ 200–300 km/s pour faire un cœur de 10–20 kpc.

### C6 : lecture « domaine polarisé » (addendum du coordinateur)

- q_max/a0 (champ de la seule charge, sur r < r1) vaut **1,83–3,25 en tout point de la plage du protocole, pour (a) comme pour (b)** ; jusqu'à 1,18 au mieux à 700 km/s. Le maximum est atteint en r1 ou juste en dessous.
- **Raison structurelle.** La continuité de la masse impose q(r1) = G M_NFW,c(r1)/r1². Pour la charge NFW figée seule, q/a0 vaut :

| M200 | 1 kpc | 10 kpc | 50 kpc | 100 kpc | 200 kpc | q = a0 à |
|---|---|---|---|---|---|---|
| 0,4e15 | 2,28 | 2,20 | 1,89 | 1,59 | 1,19 | 271 kpc |
| 1e15 | 2,79 | 2,72 | 2,45 | 2,17 | 1,75 | 536 kpc |
| 2e15 | 3,25 | 3,19 | 2,95 | 2,69 | 2,27 | 877 kpc |

  Un domaine polarisé (q < a0 pour tout r < r1) demande donc r1 ≥ 271–877 kpc, ce qui contredit C5 (r1 ≤ 200 kpc). **C5 et C6 sont incompatibles pour toute règle de σ_c.**
- **Densité maximale d'un cœur uniforme de rayon R compatible avec q < a0** : ρ_max = 3a0/(4πG R), M_max(<R) = a0 R²/G.

| R | ρ_max [M☉/kpc³] | M_max(<R) [M☉] |
|---|---|---|
| 10 kpc | 1,9e7 | 8,1e10 |
| 15 kpc | 1,3e7 | 1,8e11 |
| 20 kpc | 9,7e6 | 3,2e11 |

  Les cœurs trouvés ont ρ0 = 3e7–3e9 (et ~6e7 pour les seuls cas qui passent, à 600 km/s). L'estimation de l'auteur (ρ0 ≈ 1e8, r_c ≈ 15 kpc, BILAN 1129) dépasse ρ_max d'un facteur 5 à 10. Même la masse de charge NFW sous 10 kpc (1,8–2,6e11 M☉) dépasse M_max(10 kpc) d'un facteur 2 à 3.
- **Verdict C6 : NON partout.**

## Partie B (out_b1130.txt)

### B1 : dégénérescence

D = ρh³/[(2π)^{3/2} m⁴ σ³]. m_crit est la masse au-dessus de laquelle D < 2,612.

| Site | ρ [M☉/kpc³] | σ [km/s] | m_crit [eV] | D(2e-20 eV) | D(6e-3) | D(1e-2) | D(0,3) | D(1,8) |
|---|---|---|---|---|---|---|---|---|
| Cœur d'amas | 1e7 | 450 | 8,5 | 8e82 | 1e13 | 1,4e12 | 1,7e6 | 1,3e3 |
| Cœur d'amas | 1e7 | 300 | 11,5 | 3e83 | 3,5e13 | 4,6e12 | 5,7e6 | 4,4e3 |
| Cœur d'amas | 1e8 | 450 | 15,1 | 8e83 | 1e14 | 1,4e13 | 1,7e7 | 1,3e4 |
| Cœur d'amas | 1e8 | 300 | 20,5 | 3e84 | 3,5e14 | 4,6e13 | 5,7e7 | 4,4e4 |
| Solution isotherme (6e8, 300) | 6e8 | 300 | 32 | 2e85 | 2e15 | 3e14 | 3e8 | 2,6e5 |
| Voie lactée, corotation, σ/V = 0,7 | 9e6 | 150 | 19 | 2e84 | 2,5e14 | 3,3e13 | 4e7 | 3e4 |
| Voie lactée, corotation, σ/V = 0,12 | 9e6 | 26 | 70 | 4e86 | 5e16 | 6e15 | 8e9 | 6e6 |
| Centre de naine | 1e8 | 10–20 | 156–262 | ≥1e88 | ≥1e18 | ≥1e17 | ≥2e11 | ≥1e8 |

- **m_crit = 8–32 eV au cœur des amas** et 19–260 eV au centre des galaxies, toujours **≥ 5 fois au-dessus de la borne haute de la fenêtre (1,8 eV)**.
- Dans toute la fenêtre, D ≥ 1,3e3 : la distribution de Maxwell supposée en A n'est pas l'équilibre de la charge.
- Avec collisions, l'équilibre est un condensat de Bose au repos en masse (1117) et le plus condensé au centre (1123). C'est l'inverse d'une charge tiède.

### B2 : collisions

σ/m = 1,48e15 (m/eV)⁵ λ⁶ cm²/g ; v_rel = 4σ/√π ; t_H = 13,8 Gyr ; t_cond ≈ 3 r_c²/(ℓ σ), avec r_c = 15 kpc.

| m [eV] | λ | ρ, σ | σ/m [cm²/g] | t_coll | N_coll(t_H) | ℓ_libre [kpc] | Kn = ℓ/ℓ_Jeans | t_cond [Gyr] |
|---|---|---|---|---|---|---|---|---|
| 6e-3 | 1 | 1e7, 450 | 1,15e4 | 4e4 ans | 3,5e5 | 0,042 | 2e-3 | 35 |
| 6e-3 | 1 | 1e8, 450 | 1,15e4 | 4e3 ans | 3,5e6 | 4e-3 | 7e-4 | 350 |
| 1e-2 | 1 | 1e7, 450 | 1,5e5 | 3e3 ans | 4,4e6 | 3e-3 | 2e-4 | 450 |
| 1e-2 | 1 | 1e8, 450 | 1,5e5 | 300 ans | 4,4e7 | 3e-4 | 5e-5 | 4,5e3 |
| 1,8 | 1 | 1e7–1e9 | 2,8e16 | 2e-10–2e-8 ans | 8e17–7e19 | 2e-16–2e-14 | ≤1e-15 | ≥9e13 |
| toutes | 0 (figée) | — | 0 | ∞ | 0 | ∞ | ∞ | ∞ |

- **Au cœur des amas, la phase est figée** (q > a0, C6). On a donc λ = 0 et le contact s'annule exactement (article l. 422) : aucune collision. La relaxation par granules d'onde prend ≥ 1e20 ans (2e-20 eV) et 1e70 ans (1e-3 eV), selon l'échelle de Hui et al. 2017 citée de mémoire. Le régime est **sans collisions** : rien ne thermalise, et le cœur garde la cuspide de CDM (1127).
- **Si le domaine était polarisé (λ = 1) :**
  - régime fluide profond, Kn ≤ 2e-3, avec 3e5 à 1e20 collisions par temps de Hubble ;
  - les collisions rendent la distribution localement d'équilibre ; avec D ≫ 1, cet équilibre est un condensat, pas une Maxwell tiède ;
  - un cœur *globalement* isotherme demande la conduction de la chaleur sur 15 kpc ; en régime fluide, elle prend t_cond = 35 Gyr (au mieux, 6e-3 eV, 1e7 M☉/kpc³) jusqu'à ≥ 1e14 Gyr, toujours > t_H ;
  - le fluide garderait donc le profil d'entropie hérité, croissant vers l'extérieur et convectivement stable, au lieu de devenir isotherme ;
  - un cœur isotherme stable sur 10 Gyr (régime de type SIDM, Kn ~ 1, σ/m ~ 0,1–1 cm²/g) demanderait un λ intermédiaire : 0,14–0,21 (6e-3 eV), 0,09–0,14 (1e-2 eV) et 1,2–1,8e-3 (1,8 eV). Un tel λ est réglé finement et n'existe dans la v26 que dans des couches de transition.
- **Réponse à B2 : NON.** Aucun des régimes accessibles (figé et sans collisions, ou polarisé, fluide et dégénéré) ne donne un cœur isotherme maxwellien stable sur 10 Gyr.

### B3 : ce qui pourrait fixer σ_c sur les baryons

**Voies déjà fermées :**

| Voie | Dossier | Raison |
|---|---|---|
| Rotors | 1116 Q2, 1122 | Pas de degré de liberté thermique, statiques. |
| Force qui ne dépend que de la densité | 1116 Q2 | Liouville : σ reste celui de l'histoire. |
| Évaporation | 1116 Q2 | Règle σ sur σ* = 248 km/s, constante universelle. Ce σ, appliqué ici, tombe dans la zone NON de A(a) : r1 = 1–9 kpc à 250 km/s. |
| Paroi | 1116 Q2 | Tully–Fisher en masse de charge, pas en masse baryonique. |
| Collisions avec condensation | 1117, 1123 | Repos en masse par dégénérescence, et condensat le plus froid au centre. Lever la dégénérescence demande m ≳ 20–30 eV (ici 8–32 eV), hors fenêtre, et la loi est perdue. |
| Baryons comme puits ou source | 1122, article l. 400 | Couplage direct interdit (couplage des baryons à la seule métrique, borne du fond diffus) ; aucune voie sans collisions (Liouville). |
| Chauffage par les trous noirs centraux | 1129 | N'agit que sous ~5 kpc. |

**Ce qui reste ouvert :**
1. **Échanges gravitationnels avec les galaxies** (friction dynamique des membres, relaxation violente à l'assemblage de la BCG). Ils sont admissibles, mais ce sont ceux de ΛCDM. Ils fixent une énergie, pas une température égale à σ_BCG. Ils n'exigent aucune polarisation et ne relèvent pas de l'hypothèse testée.
2. **Remarque de V.** Même si σ_c = σ_* exactement, deux composantes isothermes dans le même potentiel avec le même σ ont ρ_c ∝ ρ_* : la charge suivrait la lumière de la BCG, qui est en cuspide. De toute façon, A(b) montre que σ_BCG est trop bas d'environ 200–300 km/s.
3. **Un terme nouveau de l'action** qui couple la température cinétique de la charge à celle des étoiles. Il devrait lire les vitesses, ce qui est contraire au principe d'équivalence et à la construction (1116).

**Verdict B : NON.** La charge tiède n'est pas compatible avec la v26 telle quelle. **Verrous précis, par ordre :**
1. **C6.** Le champ de la charge des amas dépasse a0 jusqu'à 270–880 kpc ; le centre ne peut pas être un domaine polarisé, donc λ = 0, sans collisions ni thermostat.
2. **Dégénérescence de Bose.** m_crit ≥ 8 eV ≫ 1,8 eV : là où il y a des collisions, la charge se condense au repos au lieu d'être tiède.
3. **Pas de thermostat** qui règle σ_c sur les baryons sans lire les vitesses.

## Problèmes de protocole

1. **La plage de σ_c (200–500 km/s) tronque l'optimum.** Le meilleur σ_c est au bord (500). Les cœurs de 10–20 kpc demandent 600–650 km/s. Hors plage, A(a) donnerait PARTIEL, mais C5 échoue dès 650 km/s et C6 partout. Le verdict A(a) est donc NON par construction de la plage ; il ne deviendrait pas OUI en l'élargissant.
2. **C5 et C6 sont incompatibles** avec un raccord en masse sur un NFW figé de ces masses (voir C6). L'hypothèse « domaine polarisé » aurait dû être confrontée au champ de la charge avant le test des données. Le protocole initial ne le faisait pas ; l'addendum C6 le corrige.
3. **r_s fixé dans les ajustements** (326–650 kpc), alors que Newman le laisse libre. Quand le cœur fait moins de 3 kpc, l'ajustement cNFW va sur la borne log r_c = −3 : le NON est le même quelle que soit la borne.
4. **Gaz omis** du potentiel : l'inclure comprimerait encore le cœur, ce qui va contre l'hypothèse.
5. **Grille de BCG non appariée** aux amas de Newman (déjà signalé en 1127). Les trois BCG compactes (3e12 M☉, 20 kpc) n'ont jamais de cœur.
6. **Définition de σ_BCG.** L'ouverture projetée donne σ_3D + 0–30 km/s, et la version autocohérente −20 km/s. Le verdict ne change pas.
7. **Au-delà de 700 km/s**, il y a des branches multiples (2–3 solutions) ou aucune solution. Elles ne sont pas utilisées : le protocole ne dit pas quelle branche choisir.
8. **B2.** Les contraintes SIDM sur les amas (σ/m ~ 0,1–1 cm²/g) sont citées de mémoire, sans web.
