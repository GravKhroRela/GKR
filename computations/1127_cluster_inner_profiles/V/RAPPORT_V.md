# Dossier 1127 — Rapport du vérificateur V

11 déc. 2026. V n'a pas lu E/. Sources lues : PROTOCOLE.md, dossier_1124/BILAN.md, article_v26_2/gkr_v26_2.tex.
Scripts (python3 -I, numpy/scipy) : `model.py` (modèle), `v1127.py` (grille, tables → `out_v1127.txt`), `q1_premise.py` (prémisse → `out_q1.txt`), `q3_extra.py` (gaz dans la composante sombre, champ de la BCG → `out_q3.txt`).

**Verdict (variante ii) : NON.** C1 donne NON (⟨γ_tot⟩ = 1,50, écart 0,34) et C2 donne NON (⟨β⟩ = 1,29, écart 0,79). Les variantes (i) et (iii) donnent aussi NON sur C1 et sur C2. C2 donne NON en chaque point de la grille, pour les trois variantes, et aussi avec un β ajusté par une gNFW à la manière de Newman.

## 1. Prémisse analytique

| Point | Constat | Source |
|---|---|---|
| Cœur non polarisable | Le champ de la seule charge reste au-dessus de a0 (1,132e-10 m/s²) partout sous 100 kpc, centre compris. Minimum de g_c/a0 : 1,6 (0,4e15), 2,2 (1e15), 2,7 (2e15). g_c = a0 vers 270, 535 et 875 kpc (1124 : 475 kpc pour 1e15, avec une autre cosmologie et un autre c). Comme U_1 est infini au-delà de a0, la phase est forcée non polarisable. | out_v1127 |
| Contact | g = 4πGκλ³m² = 0 pour λ = 0. Le canal s'éteint exactement (annexe « Collisions de deux quanta »). λ4 = 0 par choix. Il ne reste aucune collision. | article l. 80, 419–421 |
| Longueur de Jeans quantique | 2π(ħ²/16πGρm²)^¼. Pour m = 6e-3 eV : 4e-10 kpc à ρ = 3e7 M☉/kpc³ (10 kpc) et 1,4e-10 kpc à 2e9 (1 kpc, contracté). Pour m = 1,8 eV : 2e-11 et 8e-12 kpc. Même à la borne basse de l'article (2e-20 eV), on n'a que 0,08–0,5 kpc. | out_q1 |
| Autres échelles d'onde | Soliton central (relation de Schive) : ≤ 3e-22 kpc pour m ≥ 6e-3 eV. Relaxation gravitationnelle par granules : ≥ 1e70 ans. Occupation nλ³ de 6e3 (1,8 eV) à 5e13 (6e-3 eV) : la description en champ classique tient. | out_q1 |
| Équation | En phase non polarisable, l'article écrit Schrödinger–Poisson d'une poussière froide (l. 161). Le terme L_TΨ ne fait que renormaliser l'inertie et la masse à O(γ = 1e-7). σ*² W†[λ] et S ∝ λ s'annulent. | article |

**Conclusion.** Dans le cœur, à r ≥ 1 kpc, la charge est une matière froide sans collisions, au même titre que CDM, à mieux que 1e-7 près. La prémisse du protocole est vérifiée.

**Points qui pourraient faire différer la v26 de CDM au cœur (signalés, non chiffrés) :**
1. **Domaine de la BCG (O, question de 1124).** Le protocole dit que l'étiquetage « ne change pas la masse enclose, seulement l'état ». Ce n'est vrai que si le domaine de la BCG reste non polarisable.
   - S'il était polarisé (lecture E de 1124 : charge propre distincte), la charge de ce domaine serait au repos et soutenue. La loi n'y tolère que la charge fantôme, et « une charge en excès reste au bord » (annexe, convergence).
   - Le profil de charge sous ~10–20 kpc ne serait alors plus une cuspide CDM. L'écart irait dans le sens d'un cœur, donc vers les données.
   - Le champ stellaire de la BCG vaut 0,5–14 a0 entre 5 et 20 kpc sur la grille (out_q3). Le champ de la charge concentrique vaut ≥ 1,6 a0. Dans la lecture V de 1124 (Gauss), la BCG est donc non polarisable et la prémisse tient.
   - **C'est le seul canal interne à l'action qui pourrait changer β, et il dépend du postulat d'étiquetage non tranché.**
2. **Histoire de la charge accrétée.** Une partie de la charge de l'amas a été au repos et condensée dans des domaines polarisés avant sa chute. Elle est plus froide que CDM, ce qui est sans effet sur la cuspide. En revanche, ses sous-structures ont la forme de la loi plutôt que celle de NFW, et le chauffage par friction dynamique des galaxies qui tombent (mécanisme invoqué en ΛCDM pour aplatir les cœurs d'amas) peut différer quantitativement. Ce point est hors du modèle du protocole.
3. **Effondrement d'une charge privée de soutien.** Ouvert depuis 1107 (réserve de 1124). Effet du second ordre sur la masse enclose.

## 2. Modèle

- **Cosmologie et halo.** h = 0,7, Ω_m = 0,30, z = 0,25. c200 de Dutton & Macciò 2014 (NFW, 200c, masse en h⁻¹M☉) : c = 4,28, 3,93 et 3,68 pour 0,4, 1 et 2e15. r200 = 1398, 1897 et 2390 kpc. La fenêtre 0,003–0,03 r200 couvre donc 4–42, 6–57 et 7–72 kpc.
- **Charge.** État initial : (1 − 0,156) × NFW.
- **Baryons finaux dans la contraction.** BCG de Hernquist (a = R_e/1,8153), plus le reste des baryons, (f_b − M*/M200) avec la forme du NFW initial. Ce reste est non compté dans ρ_tot, conformément au protocole (gaz négligé).
- **Variantes.**
  - (i) aucune ;
  - (ii) Gnedin 2004 : r̄ = A r200 (r/r200)^w, A = 0,85, w = 0,8, condition r_i M_i(r̄_i) = r_f M_f(r̄_f) ;
  - (iii) Blumenthal.
  
  Test d'identité : sans condensation baryonique, r_f = r_i à 3e-8 près.
- **Grandeurs calculées.**
  - γ_tot : ajustement linéaire de ln ρ_tot (charge + BCG) contre ln r, sur 200 points log-espacés de 0,003 à 0,03 r200.
  - β_charge : −Δln ρ_c/Δln r entre 5 et 20 kpc, c'est-à-dire la moyenne en ln r de la pente locale.
  - En contrôle : β d'un ajustement gNFW de ρ_c sur 3 kpc–r200, avec r_s libre.

## 3. Résultats

### Variante (ii), Gnedin A = 0,85, w = 0,8 (variante du verdict)
| M200 | M* | R_e | γ_tot | β_charge local 5–20 kpc | β gNFW ajusté | r_s ajusté [kpc] | M*/(M*+M_c) à 0,03 r200 |
|---|---|---|---|---|---|---|---|
| 0,4e15 | 0,7e12 | 20 | 1,522 | 1,279 | 1,174 | 429 | 0,13 |
| 0,4e15 | 0,7e12 | 40 | 1,324 | 1,190 | 1,110 | 380 | 0,09 |
| 0,4e15 | 1,5e12 | 20 | 1,739 | 1,405 | 1,279 | 510 | 0,22 |
| 0,4e15 | 1,5e12 | 40 | 1,471 | 1,278 | 1,189 | 426 | 0,17 |
| 0,4e15 | 3e12 | 20 | 1,941 | 1,530 | 1,396 | 621 | 0,34 |
| 0,4e15 | 3e12 | 40 | 1,623 | 1,375 | 1,286 | 486 | 0,27 |
| 1e15 | 0,7e12 | 20 | 1,385 | 1,220 | 1,124 | 599 | 0,07 |
| 1e15 | 0,7e12 | 40 | 1,257 | 1,147 | 1,079 | 547 | 0,05 |
| 1e15 | 1,5e12 | 20 | 1,584 | 1,336 | 1,208 | 698 | 0,13 |
| 1e15 | 1,5e12 | 40 | 1,391 | 1,226 | 1,141 | 605 | 0,10 |
| 1e15 | 3e12 | 20 | 1,801 | 1,461 | 1,307 | 843 | 0,22 |
| 1e15 | 3e12 | 40 | 1,553 | 1,321 | 1,222 | 691 | 0,18 |
| 2e15 | 0,7e12 | 20 | 1,290 | 1,182 | 1,095 | 775 | 0,04 |
| 2e15 | 0,7e12 | 40 | 1,208 | 1,121 | 1,061 | 722 | 0,03 |
| 2e15 | 1,5e12 | 20 | 1,454 | 1,289 | 1,165 | 888 | 0,08 |
| 2e15 | 1,5e12 | 40 | 1,321 | 1,193 | 1,112 | 790 | 0,07 |
| 2e15 | 3e12 | 20 | 1,656 | 1,411 | 1,250 | 1058 | 0,15 |
| 2e15 | 3e12 | 40 | 1,471 | 1,284 | 1,181 | 894 | 0,12 |

Moyennes par masse : γ_tot = 1,60, 1,50 et 1,40 ; β = 1,34, 1,29 et 1,25 (pour 0,4, 1 et 2e15).

Les tables complètes des variantes (i) et (iii) sont dans `out_v1127.txt`.
- En (i), β local vaut 1,033–1,064 (NFW pur, gNFW ajusté = 1,000) et γ_tot vaut 1,168–1,875.
- En (iii), γ_tot vaut 1,254–1,969 et β vaut 1,167–1,620.

### Synthèse et verdicts (moyennes sur les 18 points de la grille)
| Variante | ⟨γ_tot⟩ (min–max) | écart à 1,16 | C1 | ⟨β_charge⟩ (min–max) | écart à 0,50 | C2 | β gNFW (min–max) | points OUI/PARTIEL sur C1 |
|---|---|---|---|---|---|---|---|---|
| (i) aucune | 1,422 (1,168–1,875) | 0,262 | NON | 1,047 (1,033–1,064) | 0,547 | NON | 1,000 | 4 / 7 sur 18 |
| **(ii) Gnedin** | **1,499 (1,208–1,941)** | **0,339** | **NON** | **1,291 (1,121–1,530)** | **0,791** | **NON** | 1,188 (1,061–1,396) | 1 / 5 sur 18 |
| (iii) Blumenthal | 1,562 (1,254–1,969) | 0,402 | NON | 1,375 (1,167–1,620) | 0,875 | NON | 1,278 (1,103–1,524) | 0 / 2 sur 18 |

- Intervalle sur les variantes : ⟨γ_tot⟩ = 1,42–1,56 et ⟨β⟩ = 1,05–1,38.
- **Verdict (le plus défavorable de C1 et C2) : NON**, dans les trois variantes.
- Le point le plus favorable de (ii) (2e15, 0,7e12 M☉, R_e = 40 kpc) donne γ = 1,21, soit un OUI isolé sur C1, mais β = 1,12, soit NON sur C2.

### Sensibilité au gaz intra-amas
Modèle β (β = 2/3), avec M_gas(<R500) = 0,12 M500. Le gaz entre dans la contraction et dans ρ_tot ; le reste des baryons (étoiles des satellites) garde la forme NFW.

| Variante | r_c/R500 | ⟨γ_tot⟩ (min–max) | Δγ par rapport au cas sans gaz | M_gas/M_tot à 0,03 r200 | à 0,003 r200 |
|---|---|---|---|---|---|
| (i) | 0,05 | 1,361 (1,104–1,823) | −0,061 | 0,06–0,12 | 0,002–0,013 |
| (i) | 0,10 | 1,398 | −0,024 | 0,02–0,04 | ≤ 0,004 |
| (i) | 0,20 | 1,414 | −0,008 | 0,01–0,02 | ≤ 0,001 |
| (ii) | 0,05 | 1,412 (1,089–1,891) | −0,087 | 0,05–0,11 | 0,001–0,012 |
| (ii) | 0,10 | 1,486 (1,151–1,952) | −0,014 | 0,02–0,05 | ≤ 0,004 |
| (ii) | 0,20 | 1,540 | +0,041 | 0,01–0,02 | ≤ 0,001 |
| (iii) | 0,05 | 1,487 | −0,074 | 0,05–0,11 | ≤ 0,011 |
| (iii) | 0,10 | 1,571 | +0,010 | 0,02–0,05 | ≤ 0,003 |
| (iii) | 0,20 | 1,616 | +0,054 | 0,01–0,02 | ≤ 0,001 |

- Le gaz fait au plus 2 à 12 % de la masse à 0,03 r200 et moins de 1,3 % à 0,003 r200.
- Il déplace ⟨γ_tot⟩ de −0,09 à +0,05. Le signe dépend de r_c : un gaz cœuré aplatit ρ_tot, mais son poids dans la contraction la renforce.
- Il ne change aucun verdict : le meilleur cas, (ii) avec r_c = 0,05 R500, donne un écart de 0,25 et reste NON.
- β_charge bouge de −0,03 à +0,05. Si l'on compte le gaz dans la composante « sombre » (charge + gaz), β vaut 1,22 (r_c = 0,05) ou 1,30 (r_c = 0,10) en (ii) : toujours NON.

### Autres sensibilités (variante ii, moyennes sur la grille)
| Test | ⟨γ_tot⟩ | ⟨β⟩ |
|---|---|---|
| Référence (A = 0,85, w = 0,8) | 1,499 | 1,291 |
| A = 1,6, w = 0,8 (Gnedin et al. 2011) | 1,462 | 1,198 |
| A = 0,85, w = 0,6 | 1,443 | 1,135 |
| c200 × 1,3 | 1,451 | 1,262 |
| c200 / 1,3 | 1,555 | 1,325 |
| γ ajusté sur M_tot(<r) au lieu de ρ_tot | 1,495 | — |
| NFW pur, sans BCG | 1,081 | 1,047 |

Aucune de ces sensibilités ne ramène C1 ou C2 sous 0,18 ou 0,34.

## 4. Problèmes de protocole

1. **Pente locale contre β ajusté (C2).** Le β de Newman est la pente asymptotique d'une gNFW ajustée conjointement avec r_s, et il est dégénéré avec le M/L stellaire. Une gNFW de β = 0,5 avec r_s ~ 150 kpc a une pente locale moyenne d'environ 0,65 sur 5–20 kpc. Comparer la pente locale à 0,50 pénalise donc la prédiction de ~0,1–0,2. En contrôle, V a aussi ajusté une gNFW (β = 1,06–1,40 en ii, 1,00 en i) : **le NON sur C2 ne dépend pas de ce choix.** Le protocole devrait fixer une seule définition (de préférence un β gNFW ajusté sur les mêmes rayons que Newman, avec r_s libre).
2. **Grille de BCG non appariée aux 7 amas de Newman.** γ_tot est dominé par M*/R_e : sur la grille, il va de 1,17 à 1,94 en (i), alors que la dispersion observée est < 0,13. La moyenne sur une grille uniforme {0,7 ; 1,5 ; 3}e12 × {20 ; 40} kpc donne autant de poids aux BCG très compactes (3e12 M☉ dans 20 kpc) qu'aux autres. Un test propre utiliserait, amas par amas, les M* et R_e ajustés par Newman avec le même IMF. Cela ne sauverait pas C2 : β ≥ 1,03 en tout point.
3. **Les variantes ne contiennent que de la contraction.** Il n'y a aucune variante d'expansion : rétroaction AGN, chauffage par friction dynamique des satellites, assemblage de la BCG par fusions sèches. La charge du cœur étant de la CDM (section 1), **le test du protocole est exactement celui de « ΛCDM + contraction adiabatique sans rétroaction »**. Ce modèle est connu pour être trop pentu face à Newman ; Newman et al. 2013b le discutent eux-mêmes (rappel de mémoire, non vérifié ici, pas de web). Le NON est donc un échec partagé avec ΛCDM dans la même approximation, et il n'est pas discriminant. La v26 hérite des mêmes échappatoires que ΛCDM, au point 2 de la section 1 près. Le protocole aurait dû le dire avant le calcul. Le verdict reste NON selon les critères fixés.
4. **Contenu de la composante « sombre » de Newman.** Il est probable qu'elle contienne aussi le gaz chaud (de mémoire, à vérifier). V donne β de charge + gaz : cela ne change pas le verdict.
5. **Dutton & Macciò 2014** est calibré en cosmologie Planck (h = 0,671), alors que le protocole impose h = 0,7. Les masses ont été converties en h⁻¹M☉ avec h = 0,7. L'effet sur c est de l'ordre de 1 % et négligeable.
6. **Phrase « ne change pas la masse enclose ».** Elle n'est vraie que si le domaine de la BCG est non polarisable (voir section 1, point 1). C'est à préciser dans la prédiction.
