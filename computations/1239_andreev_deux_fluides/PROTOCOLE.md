# 1239 — PROTOCOLE : réflexion d'Andreev et deux fluides (source d'activité, étiquetage, pression qui manque)

Écrit le 19 décembre 2026, avant tout calcul. Mandat de l'auteur : « fais tout et trouve une solution » (paroi). Références : v27 (`V/gkr_v27_ref.tex` : « Charge chaude ou tiède » (composante normale f_n sous T_c), « Les étiquettes de domaine » (étiquette au franchissement de la paroi, marche σ*²), annexe « La charge » (voies de refroidissement), question ouverte « La paroi des domaines » avec voies fermées (i)–(ix)) ; rapports 1230, 1232, 1234 (`V/ref_V_*.md`) ; et /home/claude/gkr/dossier_1231 (front de flamme, obstacle thermique : pousser = chauffer). Vocabulaire et interdits : comme 1237.

## Contexte
- 1231 : la charge qui traverse la paroi reçoit σ*² ; une paroi tenue par ce flux chaufferait l'inventaire au-delà de τ = 0,03 en quelques Myr.
- 1232 : le gaz de Fermi polarisé tient son interface par les pressions ; la pression de la charge est bornée par SPARC à 0,15–0,5 Π₀.
- 1234 : la voie C (activité conservée, multiplicateur μ ≤ 0,96 Π₀) tient une paroi au-delà de ~1,25 ℓ, mais aucune source d'activité n'existe (acquisition à la naissance 10–150 fois trop faible).

## Questions
1. **Andreev [D, Ca].** À une interface normal/supraconducteur, un électron d'énergie inférieure au gap entre en formant une paire et renvoie un trou : l'excès d'énergie repart, le condensat ne chauffe pas (vérifier en ligne : Andreev 1964, BTK 1982). Écrire l'analogue GKR pour la charge non étiquetée qui atteint la paroi : qu'est-ce qui joue le gap, la paire, le trou ? L'énergie σ*² peut-elle être renvoyée (vers l'extérieur, vers le champ d'état, vers l'horloge) plutôt que déposée dans la charge ? Si oui : la charge entre froide (obstacle thermique levé ?), et quelle force s'exerce alors sur la paroi (signe, taille) ? Lien avec la règle d'étiquetage au franchissement (question ouverte « Les étiquettes »).
2. **Source d'activité.** La réflexion d'Andreev (ou un mécanisme analogue) crée-t-elle de l'activité conservée au franchissement (voie C de 1234) ? Débit d'activité contre besoin (μ, taille de domaine) ; temps d'établissement.
3. **Deux fluides et effet fontaine [D, Ca].** Modèle de Landau–Tisza pour la charge (composante condensée froide qui porte la loi, composante normale qui porte l'entropie). L'effet thermomécanique ΔP = ρ s ΔT (vérifier) peut-il entretenir une pression statique à travers la paroi (la paroi comme filtre superfluide) ? Qui porte cette pression : si c'est la charge, elle est bornée par SPARC (0,15–0,5 Π₀) ; existe-t-il un porteur qui ne soit pas la charge de la loi (composante normale hors de la zone de la loi, au-delà de r_ex) ? Chiffrer contre le déficit (0,9–15 Π₀).
4. **Ce qui casse** : fond, naines, non-percolation, principe d'équivalence, τ < 0,03, inventaire.
5. **Synthèse franche.**

Critères : verdict par question ; statuts ; chiffres vérifiés ; références vérifiées en ligne. Ne rien forcer.
V : agent indépendant, code dans V/, ne lit jamais E/.
