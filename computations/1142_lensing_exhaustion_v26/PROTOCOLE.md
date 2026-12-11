# Dossier 1142 — Lentilles faibles et épuisement : recalcul sous la v26.2

Écrit le 11 déc. 2026, avant tout calcul. E = Claude, V = vérificateur indépendant (ne lit jamais E/). Juge : les observations.

## Pourquoi
Les paragraphes « Épuisement » et « Lentilles faibles » de l'article viennent du 1069 (v21). Depuis :
- 1104 : l'inventaire de Kravtsov 2018 donne r_ex = 107–254 kpc, et non 250–540 (les valeurs de l'article demandent des halos deux fois plus massifs) ; les couches de K_u raccourcissent la loi ;
- 1114 : à paroi libre, pas d'équilibre stable à la loi ;
- l'auteur a proposé une solution candidate pour la paroi (note du 10 déc. : énergie de surface W, excitations de surface N, carré orienté du gradient de u), jamais vérifiée.

## Questions
- **Q1 (C).** Inventaire. r_ex (rayon où la charge du domaine, jusqu'à la paroi à 12,55 ρ̄, égale la masse fantôme de la loi) pour M_b de 3e9 à 1e11, avec M200 de Kravtsov 2018 (×1) et ×2, concentration de Dutton–Macciò.
- **Q2 (C).** Lentilles : χ² du modèle « loi jusqu'à r_ex, puis newtonien avec la charge totale du domaine » contre Mistele et al. 2024 (échantillon All, 4 tranches, erreurs statistiques et systématiques quadratiques), sous 300 kpc et jusqu'à 1 Mpc, avec l'inventaire ×1 et ×2. Comparer à la loi seule et aux chiffres de l'article (χ² 73/74 sur 28 points ; 4,6σ au-delà).
- **Q3 (D).** Note de l'auteur sur la paroi : vérifier indépendamment les relations analytiques :
  - annulation de l'aspiration sur la branche saturée ;
  - bilan mince R[B + 𝒰1(q)] + 2g0 T0 = s q_s + L q² ;
  - raideurs K_R et K_j ;
  - largeur 8w/3 avec w = ℓ√(1 + q_s²/q²), ℓ = √κ ;
  - positivité de K_R, K_j pour les cinq configurations indiquées.

  Dire ce que la note ajoute à l'action (nouvelles quantités, nouvelles constantes) et si elle respecte les règles (pas de terme propre à une phase sans raison physique, principe d'équivalence de la charge).

## Critères
- C1 : les chiffres de l'article (r_ex, χ² sous 300 kpc, 4,6σ) tiennent-ils avec l'inventaire de Kravtsov ? OUI / NON (valeurs corrigées).
- C2 : sans solution de paroi, l'accord sous 300 kpc est-il conditionnel (1114) ? Énoncé exact pour l'article.
- C3 : la note de l'auteur est-elle cohérente analytiquement ? OUI / PARTIEL / NON. Ce qui resterait à vérifier.
