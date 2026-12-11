# Dossier 1128 — Domaine polarisé de la galaxie centrale d'un amas : un cœur ? (analytique d'abord)

Écrit le 11 déc. 2026, avant tout calcul. E = Claude (E/), V = vérificateur indépendant (V/, ne lit jamais E/). Seul juge : les observations.

## Contexte
- 1127 : le cœur figé d'un amas, une matière froide sans collisions plus la BCG, est trop pentu face à Newman+13 (NON).
- Piste : la BCG, polarisée avant l'assemblage de l'amas (galaxie polarisée dès z ≳ 7, 1112), garde-t-elle un domaine polarisé au centre (1124, lecture « membre ») ? Si oui, que devient la charge de l'amas qui le traverse ?
- La v26 laisse ouvert l'étiquetage de la charge de passage (1124). Deux lectures, toutes deux examinées :
  - **R1** — la charge figée de l'amas qui traverse le domaine n'appartient pas au domaine : elle n'est ni soutenue ni en contact (contact croisé ∝ λ_sλ_h = 0). Le domaine ajoute sa propre charge fantôme à la cuspide de l'amas.
  - **R2** — toute charge présente dans le domaine en fait partie (soutien et contact à λ = 1). Elle y est thermalisée par contact, puis refroidie et condensée (radiateur de 1111/1117). Au repos, elle suit la loi de source g_b (BCG + gaz ; la charge figée extérieure, en coquille, ne crée pas de champ à l'intérieur), et tout excès au-delà du fantôme est expulsé (convexité).

## Analyse attendue (R2)
- Dans le domaine : q = ψ(g_b) ≤ a0, ρ_c = ρ_fantôme.
- Bord du domaine : Δ(r) = 𝒰1(q)/4πG − ρ_fantôme σ*² + pen = 0. Près de la loi d'aire (q ≈ a0, ρ ≈ a0/2πGr), cela donne r_d ≈ (12/13)σ*²/a0 ≈ 16 kpc, indépendant de la masse de l'amas.
- Hors du domaine : charge figée NFW (1 − f_b), inchangée (variante principale), ou appauvrie des orbites qui entrent dans le domaine (variante).

## Modèle
- NFW de Dutton & Macciò (z = 0,25, h = 0,7), M200 ∈ {0,4 ; 1 ; 2}e15.
- BCG Hernquist, M_* ∈ {0,7 ; 1,5 ; 3}e12, R_e ∈ {20 ; 40} kpc.
- Gaz : modèle β, f_gas(R500) = 0,12, r_c = 0,1 R500, β = 2/3.
- Loi : 𝒱'(q) = g_b. Constantes et 𝒰1 comme dans l'article. pen = 12,6 ρ̄_c σ*².

## Observations (Newman+13a,b)
⟨γ_tot⟩ = 1,16 ± 0,05 +0,05/−0,07 sur r/r200 = 0,003–0,03 ; composante sombre : ⟨β⟩ = 0,50 ± 0,10 +0,14/−0,13 (loi de puissance interne), ⟨log r_core/kpc⟩ = 1,14 ± 0,13 +0,14/−0,22 (NFW à cœur).

## Ajustements
Sur la densité de la charge entre 3 et 100 kpc, en moindres carrés logarithmiques, r_s fixé au NFW :
- gNFW ρ ∝ (r/r_s)^−β (1 + r/r_s)^(β−3) → β ;
- cNFW ρ ∝ [(r_core + r)(r_s + r)²]^−1 → r_core.

γ_tot : densité totale, ajustement log–log sur 0,003–0,03 r200.

## Critères (fixés)
- C1 (existence, R2) : r_d existe, avec q < a0 partout dans le domaine, pour toute la grille. Le temps de thermalisation par contact dans le domaine est < 1 Gyr pour m = 6e-3 eV.
- C2 : |β − 0,50| ≤ 0,17 OUI ; ≤ 0,34 PARTIEL ; sinon NON (moyenne sur la grille ; intervalle rapporté).
- C3 : |log r_core − 1,14| ≤ 0,22 OUI ; ≤ 0,44 PARTIEL ; sinon NON.
- C4 : |γ_tot − 1,16| ≤ 0,09 OUI ; ≤ 0,18 PARTIEL ; sinon NON.
- Verdict R2 : le plus défavorable de C2–C4, sous C1. R1 : mêmes critères (rapportés).
- Conséquence : le choix entre R1 et R2 est un postulat d'étiquetage. Il revient à l'auteur. Le BILAN dira si R2 change les résultats de 1124 et 1126.
