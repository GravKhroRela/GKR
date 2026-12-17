# 1193 — BILAN : la règle du complément contre les observations

17 décembre 2026. E : E/ANALYTIQUE.md, e1193.py, e1193_q2q4.py, e1193_sparc.csv. V : V/V_1193.md (code indépendant, n'a pas lu E). Règle posée : g = g_b + max(p⋆(g_b), g_c), charge NFW prédite depuis M* (Moster 2013, Dutton & Macciò 2014), dilution D.

## Verdict : la règle ne tient pas avec la charge de ΛCDM ; elle tient avec une charge environ 2 fois moins forte, que rien ne fournit (E = V sur les chiffres ; V corrige E sur la formation)

| Critère | Retenu | Contenu |
|---|---|---|
| C1 SPARC | **PARTIEL, avec réserve** | 153 galaxies. D = 1 : 20 % à 5 % de la loi (E = V). D minimal médian 1,36 (≤ 2, d'où PARTIEL à la lettre), mais 80 % des galaxies demandent **D = 2,27** (V) ; q90 = 3,1. Les plus touchées : naines riches en gaz (DDO 064 : 8,3) et spirales massives à halos de groupe dans la relation de Moster. Tully–Fisher : pente 3,87 → 3,40 et dispersion 0,024 → 0,056 dex avec D = 1 (V) ; pente 3,68 avec D = 2. L'écart naît vers 0,1 r_s, où le plateau central du NFW dépasse le supplément. |
| C2 relais vers les amas | **NON avec D = 1** | Seuil à peu près bon (la charge dépasse la loi à R500 dès M200 ≈ 3e12, V) mais amplitude de l'excès 3–5 fois la masse de gaz contre ~0,4–0,5 visé (7 à 11 fois trop, V) ; du bon ordre pour D ≈ 1,6–2. Géométrie : la charge domine une zone intérieure, la loi reprend à l'extérieur. Structurel [D, V] : p⋆ < a0, donc la charge l'emporte dès que g_c > a0. Naines sans gaz chaud : charge dominante à R500 (×1,4–4,5). |
| C3 grandes échelles | **condition, non bloquante si respectée** | [D, V] l'appoint l'emporte sur la charge ssi δ·r < 2a0Ω_b/(Ω_c²H0²) ≈ 1,1 Gpc : sans parois, il dominerait toutes les perturbations linéaires actuelles (×3 à ×30, dès z ≈ 70–270). À la recombinaison, la charge domine : CMB = ΛCDM. Il faut des domaines bornés aux structures effondrées, non percolants, absents du milieu linéaire pour z ≲ 300 (posé). |
| C4 au-delà du halo | **paroi à 450 kpc réfutée** | Sans paroi : vitesse plate à la valeur de Tully–Fisher jusqu'à 1 Mpc (sauf Voie lactée avec D = 1 : +30 % à 100 kpc). Paroi à 450 kpc : chute de 25–55 % à 1 Mpc. Les lentilles plates jusqu'à ~1 Mpc demandent une paroi à ≳ 1 Mpc ou pas de paroi. |
| Q5 formation | **contre la dilution** (V corrige E) | E affirmait que la charge serait moins concentrée que dans ΛCDM. **C'est faux** : le champ de la règle vaut partout au moins celui de ΛCDM (max(p⋆, g_c) ≥ g_c), donc la charge est au moins aussi concentrée [D, V] ; la contraction adiabatique fait dépasser le supplément d'un facteur 1,5–3 au centre. Seul un mécanisme extérieur à la règle peut diluer la charge. |

**Dilution exigée : D ≈ 2 à 2,3** (≈ 1,7–1,9 si la charge vaut 0,84 du halo), commune à SPARC, aux amas et aux lentilles. C'est une coïncidence numérique, pas une démonstration.

## Exploration (E seul, après V, hors protocole) : variante « les rotors absorbent la charge jusqu'à a0 »
g = g_b + p⋆(g_b) + max(0, g_c − a0), motivée par la propriété structurelle p⋆ < a0 (la polarisation sature à a0).
- SPARC, D = 1 : **94 %** des galaxies à 5 % de la loi (écart q90 1,3 %) ; restent les spirales massives à halos de groupe (UGC 2487 : 40 %).
- Amas : la charge ne compte que dans un cœur où g_c > a0 (8 kpc à 1e13, 105 kpc à 1e14, 600 kpc = 0,45 R500 à 1e15) ; à R500 aucun excès ; masse totale = 0,58–0,91 de ΛCDM : on retrouve le déficit de la loi seule dans les amas.
Les deux variantes encadrent les données : la règle du maximum sert les amas, l'absorption jusqu'à a0 sert les galaxies.

## Ce que le dossier ne doit pas affirmer
1. Que D = 1 est compatible avec SPARC.
2. Que C1 est passé sans la réserve des 80 % (D = 2,27).
3. Que la charge prend le relais « au-delà d'un rayon ».
4. Que l'excès des amas est du bon ordre avec D = 1.
5. Que D ≈ 2 est expliqué ou que la formation dilue la charge (elle la concentre).
6. Que les grandes échelles sont comme ΛCDM sans l'hypothèse de domaines bornés.
7. Qu'une paroi à 450 kpc est compatible avec les lentilles plates jusqu'à 1 Mpc.
8. Que la carte cible, Mistele et al. 2024 et les fractions de gaz ont été vérifiés (cités de mémoire ou par résumé ; posés sous 1e13 M☉).
9. Que la variante « absorption jusqu'à a0 » est vérifiée par V (exploration E seule).
