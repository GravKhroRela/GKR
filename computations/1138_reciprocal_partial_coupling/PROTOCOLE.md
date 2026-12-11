# Dossier 1138 — Action réciproque à couplage partiel (« inductance mutuelle ») : loi exacte et charge tiède ?

Écrit le 11 déc. 2026, avant tout calcul. Analytique d'abord. E = Claude (E/), V = vérificateur indépendant (V/, ne lit jamais E/). Aucune modification de l'action sans décision de l'auteur : ce dossier cartographie les options.

## Contexte
- v26.2 (éq. L_II) : X = P_vac + Σλ_k P_c,k ; énergie commune U(|X|) ; −P_vac·g_T ; contrainte n_vac = −D·P_vac ≥ 0 (multiplicateur μ_vac) ; proposition : dans un domaine borné, n_vac ≡ 0, et la charge porte tout le fantôme.
- Équilibre froid : 𝒰1'(q) = g, d'où la loi g = g_b + ψ_ph(g).
- Note de l'auteur (11 déc.) :
  - dans la v26, une charge tiède sur le profil de la loi aurait une pression P = −2πGκρ² < 0 ;
  - dans le modèle de force αq (1134), une distribution tiède positive existe, mais sans action réciproque ;
  - une charge tiède ne chauffe pas les rotors.
- Image de l'auteur : l'inductance mutuelle. Une seule énergie avec terme croisé (réciprocité, pas de double comptage), coefficient de couplage k ≤ 1.

## Questions
- **T1 (D).** Dans toute action statique où (i) seule la charge est source du champ fantôme (n_vac = 0) et (ii) le soutien de la charge dérive d'une énergie de son propre champ, U(q) : une charge tiède peut-elle garder la loi exacte ? Pour quels profils σ(r) ?
- **T2 (D).** Couplage mutuel : X = P_vac + k P_c, vide libre (n_vac > 0 permis). Dériver :
  - la loi effective g(g_b, q_c, k) ;
  - le poids ressenti par la charge (gravité moins soutien) ;
  - les conditions pour avoir à la fois la loi exacte, un poids non nul (pression positive pour une charge tiède liée) et un seul comptage.

  Contrainte des données : RAR à 1–3 %.
- **T3 (D).** Neutralité : la condition n_vac ≥ 0 et la proposition n_vac ≡ 0 dans un domaine borné sont-elles compatibles avec un vide porteur ? Que faudrait-il changer (charge de vide négative à la paroi, domaine non borné, autre) ? Conséquences pour la masse vue de l'extérieur (lentilles).
- **T4 (C, ordres de grandeur).** Si une option passe T1–T3, ses conséquences observables :
  - barres (le freinage ne vient que de la charge massive) ;
  - force verticale ;
  - lentilles au-delà de la paroi ;
  - cœurs d'amas.

## Critères
- C1 : T1 démontré (énoncé et preuve). OUI / NON.
- C2 : existe-t-il un k (ou une forme de couplage réciproque) qui donne simultanément la loi exacte à ≤ 1–3 % (RAR), une charge tiède liée (σ²/V² ≳ 0,1) et un seul comptage, sans charge de vide ? OUI / NON / CONDITIONNEL (à quelle condition).
- C3 : la porte « vide porteur » est-elle compatible avec l'action actuelle (n_vac ≥ 0, domaine borné) ? Sinon, quelle est la modification minimale, et est-elle admissible (pas de terme qui n'agirait que dans une phase sans raison physique ; principe d'équivalence de la charge intact) ?
- C4 : prédictions distinctives de l'option retenue, face aux mesures existantes (Chiba 2021 Ω̇ ; Bovy & Rix 2013 K_z ; lentilles KiDS au-delà de 300 kpc ; Newman+13).
