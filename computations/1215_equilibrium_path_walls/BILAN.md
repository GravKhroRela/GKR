# 1215 — BILAN : la paroi ne tient pas — elle recule en ~1 Gyr ; chemin vers l'équilibre PARTIEL (règle d'accrétion circulaire)

18 décembre 2026, temps limité. E : E/ANALYTIQUE.md. V : V/V_1215.md et trois scripts (n'a pas lu E). V tranche ; E avait vu la circularité de la règle d'accrétion et prévu que le diagnostic de 1114 tiendrait, mais pas le recul rapide.

## Image
Un domaine polarisé est un sac de charge dont l'autogravité est annulée à l'intérieur. Au bord, rien n'annule plus l'attraction de tout ce que contient le sac : la paroi est tirée vers l'intérieur. La tension du champ d'état tire dans le même sens, et la poussière extérieure ne pousse pas. Le sac se vide en un milliard d'années.

## Résultats
- **Q1 — chemin vers l'équilibre : PARTIEL.**
  - Valide [D] : théorème H, capacité calorifique positive, fenêtre mc² ≈ 6e-3–1,2e-2 eV (indépendants du tenseur de 1214 et de G_N) ; convexité exacte avec 4πG_N (avec le G nu, perdue seulement au-delà de 25–30 Mpc) ; l'option B′ de 1214 fournit le nombre conservé N_k que le théorème suppose.
  - **Bloquant [D] : la règle 3 (accrétion) est circulaire.** La charge sans étiquette n'a aucune collision (la cohésion d'un domaine ne lit que sa charge ; contact nul hors domaine) : elle ne peut jamais « s'installer au repos » pour prendre l'étiquette. Le chemin de 1111 ne couvre alors que la charge présente à la naissance du domaine, soit 1 à 25 % de la charge actuelle. Issue possible : prendre l'étiquette au franchissement de la paroi, avec le critère E ≥ Φ(R_w) de 1214, en comptant le coût d'entrée σ*².
  - L'attracteur global n'est la loi que si la paroi tient ; avec une paroi libre, le minimum global est une coquille à la loi d'aire.
  - Temps de mise en place : ω_∥² = 2GM_b/r³ exactement, donc √(2r³/GM_b) = 2/ω_∥ installe la loi jusqu'à 240–295 kpc en 10–13,8 Gyr ; les ~150 kpc de l'article correspondent à une période complète 2π/ω_∥ (110–140 kpc) : chiffre prudent, mais qui ne découle pas de la formule écrite (erreur de facteur √2 dans le BILAN 1111).
- **Q2 — paroi statique : NON [D, N].** Force nette sur l'ensemble paroi + charge du bord, toujours vers l'intérieur : [𝒱(q_L) + g_b(q_b − q_L)]/4πG + q_b²/8πG + Π(1) + P_Ku ; au bord de la charge, 𝒰1(q_b)/4πG + Π(1) + P_Ku. Trois contrôles concordants (différences finies de l'énergie à 1,000001 ; bilan d'impulsion avec le tenseur complet à 1,00000000 ; minimisation directe : « loi + coquille au bord » est le minimum).
  - La contrainte 𝒱(q_b)/4πG de 1213 est tenue par la charge empilée contre la marche ; ce qui n'est tenu par rien : q_b²/8πG (autogravité non compensée hors du domaine), Π(1) et K_u.
  - (a) tension de K_u : tire vers l'intérieur (Laplace), aggrave ; (b) marche de chaleur latente : force interne charge–paroi, ne retient pas l'ensemble ; (c) poussière extérieure : pression nulle ; en dynamique il faudrait 140–440 ρ̄ au bord, ou un apport de 1,4–6,5e11 M☉/Gyr (3 à 15 fois l'accrétion actuelle) ; (d) rien : la paroi recule. Pression thermique du bord : σ ≈ 0,73 V_f requis, impossible pour une charge dégénérée (1117) ; cohésion : pression interne ; hystérésis : n'ancre pas la paroi.
  - Même diagnostic que 1114, en plus net (paroi mince : aucun point d'équilibre) ; les étiquettes n'y changent rien ; le seuil de 12,6 ρ̄ est nécessaire mais pas suffisant.
- **Q3 — paroi mobile : C3 OUI (la loi est atteinte).** Le vide polarisé au-delà de la charge se referme en 2–4 Myr ; la paroi pousse ensuite la charge devant elle à 75–380 km/s (sous 351 km/s, seuil presque atteint pour les galaxies massives) ; paroi à 0,5 r_ex après 0,3–0,7 Gyr ; loi d'aire atteinte (R = 14–52 kpc) après 0,5–1 Gyr ; 7–23 % de la charge évaporée par la chaleur du balayage ; bosse V_c/V_f juste hors de la paroi : 1,4 à mi-chemin, 2,1–2,7 à la fin, **exclue par SPARC**. La loi reste intacte à l'intérieur de la paroi mobile ; au-delà de r_ex, les lentilles voient la même masse totale. Un « mouvement lent fixé par la sélection » n'est pas tenable : le seuil de coexistence ne joue aucun rôle dans le recul.
- Limites : paroi mince, symétrie sphérique, cohésion nulle ; les calculs de 1114 en couche épaisse vont dans le même sens.

## Critères
C1 PARTIEL ; **C2 NON** ; C3 OUI (fortement : la paroi détruit la loi en ~1 Gyr hors de son rayon).

## Erreurs relevées
1. Article : « √(2r³/GM_b) → ~150 kpc » incohérent (facteur √2, BILAN 1111).
2. Protocole Q2 et 1213 : la paroi doit tenir 𝒰1(q_b)/4πG + Π(1) (+ K_u), pas 𝒱(q_b)/4πG ; la partie newtonienne ne se retire que dans le volume, pas à la paroi.
3. Annexe « Parois » de l'article : la paroi à 12,6 ρ̄ n'est que l'équation du champ d'état à charge fixée ; « une paroi libre n'oscille que dans une bande de quelques dizaines de kpc » n'est pas reproduit.
4. Décision du 18 déc. : la règle 3 est circulaire avec la cohésion propre à chaque domaine.

## Verdict
**La tenue des parois est le problème principal de la v26.** Sans ingrédient nouveau, un domaine polarisé se vide en ~1 Gyr et produit des bosses de vitesse exclues par SPARC. La v26.2 le listait déjà comme question ouverte (paroi libre sans équilibre statique) ; 1215 montre que ce n'est pas un détail : sans une contrainte extérieure d'au moins 2,7–4e8 M☉(km/s)²/kpc³ à r_ex, ou une paroi fixée par postulat, la loi ne survit pas au-delà de la loi d'aire.

## Suites possibles (à décider par l'auteur)
1. Dossier dédié : chercher systématiquement une pression vers l'extérieur (vide polarisé au-delà de la paroi, domaine non borné, autre couplage de la chaleur latente, dynamique propre des rotors).
2. Poser la paroi (postulat), en le disant.
3. Écrire la v27 avec cette question en tête des questions ouvertes, chiffrée.
4. Règle 3 : prendre l'étiquette au franchissement de la paroi (critère E ≥ Φ(R_w), coût σ*²).
