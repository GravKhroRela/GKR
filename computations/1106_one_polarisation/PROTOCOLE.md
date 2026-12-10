# 1106 — Une seule polarisation par milieu : la charge d'un satellite reste-t-elle une poussière ?

Écrit avant tout calcul, le 10 décembre 2026 (« va y » de l'auteur).

## Énoncé visé (auteur)
« À l'intérieur du domaine polarisé d'une galaxie, la charge d'un satellite ne peut pas former son propre domaine polarisé. Elle reste une poussière ordinaire, liée par sa propre gravité, qui tombe avec ses étoiles. » But : le démontrer analytiquement, ou dire sous quelle hypothèse il est vrai.

## Cadre (v26)
Énergie locale de sélection d'un domaine seul : E(λ) = λ(𝒰1(q) + B_q − ρσ*²) − B_qλ² + Π(λ), avec B_q = q²/8πG, 𝒰1 ≥ B_q (normalisation de 1098), et Π la pénalité relaxée.
Lecture : la chaleur latente −ρσ*²λ est le gain ; la partie e(λ) = λ𝒰1(q) + B_qλ(1−λ) ≥ 0 est le coût de polarisation propre à la charge du domaine.

## Postulats examinés
- **P0 (v26 telle quelle)** : chaque domaine k a son λ_k et sa chaleur latente −ρ_kσ*²λ_k. Les fractions partagent les mêmes rotors : Σλ_k ≤ 1.
- **P1 (chaleur latente du milieu)** : la chaleur latente vaut −ρ_totσ*²λ, avec λ = Σλ_k la fraction de rotors actifs du milieu. Elle est libérée une seule fois. Un rotor actif doit polariser la charge d'un domaine (dans un domaine borné, P_vac = 0), donc Σλ_k = λ. La répartition des rotors actifs entre les domaines minimise Σ_k e_k(λ_k).
- **P2 (rotors liés au domaine qui les a activés)** : règle d'histoire, sans énergie.

## Questions
- Q1 (D). Sous P0, au cœur d'un satellite dans l'hôte : qui prend les rotors ? On s'attend à ce que le satellite, plus dense, les prenne (comme en 1098).
- Q2 (D). Sous P1 :
  - montrer que Σ_k e_k, concave en chaque λ_k, est minimisée aux extrêmes, de sorte qu'un seul domaine prend les rotors en un point : celui dont le coût 𝒰1(q_k) est le plus faible ;
  - écrire la condition pour que la charge du satellite reste une poussière : 𝒰1(q_s) > 𝒰1(q_h) ;
  - vérifier qu'une galaxie isolée (un seul domaine) garde la sélection de la v26.
- Q3 (Ca). Sous P1, pour les 8 sphéroïdes (`dsph_847.csv`) et le Grand Nuage :
  - rayon r_× où le champ propre de la charge du satellite égale le champ de la charge de l'hôte ;
  - masse de charge restée poussière dans r_× ;
  - réflexe du Grand Nuage à l'échelle de l'article (21–25 km/s pour 1,4e11 M⊙ attachés).
  Hôte isotherme à 200 km/s ; satellites isothermes à V² = 3σ² ; Grand Nuage à 92 km/s.
- Q4. Si P1 ne suffit pas, que faut-il, et P2 est-il nécessaire ?

## Critères
- OUI : sous un postulat écrit (P1 ou P2), on démontre que la charge des satellites est une poussière jusqu'à leur rayon de marée, et le réflexe du Grand Nuage atteint au moins 20 km/s.
- PARTIEL : la démonstration ne tient que dans le cœur des satellites.
- NON : aucun postulat simple ne donne l'énoncé.
