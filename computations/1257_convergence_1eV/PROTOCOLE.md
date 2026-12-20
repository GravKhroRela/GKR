# 1257 — PROTOCOLE : la convergence thermodynamique vers la loi à mc² ≈ 1 eV

Écrit le 20 décembre 2026, avant tout calcul. **Décision de l'auteur : la masse de la charge est mc² ≈ 1 eV.** Or la v27 (annexe « Convergence thermodynamique », issue du dossier 1111, V/bilan_1111.md) donne une fenêtre de masse 6×10⁻³ – 1,2×10⁻² eV pour l'évacuation de la chaleur : au-dessus de ~1,5×10⁻² eV, la chaleur resterait piégée (temps de fuite ∝ m^5,8) ; au-dessus de ~1 eV, la marche retient le gaz normal mais sa fraction devient grande. Il y a donc une incohérence à résoudre. Lire V/CONTEXTE.md, V/bilan_1111.md, V/bilan_1136.md (m ≲ 3,4–4,5 eV), V/ref_V_1252.md (dégénérescence et thermalisation), et la v27 (V/gkr_v27_ref.tex : annexe « Convergence thermodynamique », section Action, masse de la charge, ligne « m non fixée, 2×10⁻²⁰ eV ≲ mc² ≲ 3,4–4,5 eV »).

## Questions
1. **Refaire les comptes de 1111 à 1 eV [D, N].** Collisions (contact de la v27 et section efficace qui en découle ; borne Lyman-α ; gain de Bose), thermalisation, évasion, temps de fuite, fraction normale, goulot macroscopique. La chaleur reste-t-elle piégée à 1 eV ? Avec quelles conséquences pour la loi (charge tiède, fraction normale, empilement) ?
2. **Le mécanisme d'évacuation peut-il être autre [D, I].** À 1 eV : refroidissement par l'expansion, par les rotors (horloge), par évaporation hors du domaine, par rayonnement de phonons ? Chiffrer chacun.
3. **Ce que la loi tolère [C].** Quelle température résiduelle de la charge la loi tolère-t-elle (SPARC, centres, lentilles), compte tenu de 1136 (dégénérescence requise aux grands rayons) ? Est-elle atteinte à 1 eV ?
4. **Synthèse franche et corrections de la v27.** La masse ≈ 1 eV est-elle compatible avec la convergence vers la loi ? Si oui, réécrire le paragraphe « Convergence thermodynamique » et la fenêtre de masse ; sinon, dire ce qui manque. Propositions LaTeX (à soumettre à l'auteur).

## Critères
Statuts ; chiffres vérifiés numériquement (réutiliser /home/claude/gkr/dossier_11xx si présent, sinon refaire) ; références vérifiées en ligne sinon « de mémoire, non vérifié ».

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité.
