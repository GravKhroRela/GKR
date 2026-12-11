# Bilan 1142 — Lentilles faibles et épuisement sous la v26.2

11 déc. 2026. E : E/ANALYTIQUE.md, e1142.py. V : V/RAPPORT_V.md, avec ses scripts (dont une réplique de la configuration du 882). V n'a pas lu E.

## Verdicts (E = V)
- **C1 NON.** Les chiffres de l'article viennent d'un inventaire de charge environ deux fois trop grand.
  - Avec la relation de Kravtsov 2018, r_ex vaut 101–254 kpc pour M_b = 3e9–1e11 (180 kpc pour une Voie lactée), et non 250–540 (360).
  - Cause probable (V) : la relation M_vir de Kravtsov a été appliquée à M_b au lieu de M*. Pour retrouver les r_ex de l'article, il faut multiplier M200 par 1,8 à 2,3.
- **Lentilles** (Mistele+24, All, 32 points sous 300 kpc) :
  - **Inventaire ×1** : sous 300 kpc, la théorie perd face à la loi seule, Δχ² = +10 à +46 selon le gaz chaud, la dispersion des halos et le terme à deux halos (E : +16,5). Au-delà, le déficit vaut 12 à 17σ.
  - **Inventaire ×2** (celui de l'article) : jeu égal sous 300 kpc (Δχ² = −6 à +5) ; au-delà, déficit de 2,7 à 10,6σ.
  - **Contrôle de V** : en reprenant la configuration du 882, on retrouve à peu près les chiffres de l'article.
- **Gaz chaud circumgalactique (V).** Il pèse 0,9 à 1,7 M_b. C'est un baryon (il entre dans g_b), il réduit r_ex de 17 à 38 %, et il fait passer le χ² de la loi sous 300 kpc de 77 à 44. Avec la masse des halos, c'est l'incertitude principale.
- **C2 OUI : l'accord sous 300 kpc est doublement conditionnel.** Il demande des halos environ deux fois plus massifs que Kravtsov, et une loi réalisée au repos jusqu'à r_ex, ce que la v26.2 n'assure pas à paroi libre (1114).
- **C3 PARTIEL** (note de l'auteur sur la paroi).
  - Toutes les relations analytiques sont exactes : annulation de l'aspiration sur la branche saturée, bilan mince, K_R, K_j, largeur 8w/3. La positivité est retrouvée, et elle tient aussi avec l'inventaire de Kravtsov.
  - Mais la note ajoute de nouvelles pièces : énergie de surface, inventaire conservé N avec ζ, constantes μ0, D, L_s, carré orienté.
  - L'égalité s_a = s est imposée à 7,5e-4 près, sans origine.
  - La compensation n'agit que sur la branche saturée, et le traitement du bord extérieur diffère de celui des interfaces internes : la règle « pas de terme propre à une phase » n'est respectée qu'en partie.
  - Le carré orienté rend presque gratuit le bord d'un domaine isolé : les naines « non polarisables » pourraient n'être que métastables, et 1103 serait à refaire.
  - Non vérifié : le calcul épais, les cavités, les modes 3D, les groupes.
  - La paroi ne règle pas le problème des lentilles, qui vient de l'inventaire.

## Pour l'article
- **« Épuisement »** : r_ex ≈ 100–250 kpc avec l'inventaire de Kravtsov.
- **« Lentilles faibles »** : sous 300 kpc, jeu égal seulement avec des halos ~2 fois plus massifs que Kravtsov ; avec Kravtsov, la théorie est sous les données dès 100–250 kpc ; au-delà de 300 kpc, déficit de 3 à 17σ selon l'inventaire. Tout cela suppose une paroi tenue.
- **Question ouverte sur la paroi** : citer la solution de surface proposée (analytiquement cohérente, mais elle ajoute des pièces et reste à valider).
