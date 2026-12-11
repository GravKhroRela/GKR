# BILAN 1125 — X-COP et groupes X avec la sélection v26

11 déc. 2026. Le protocole a été écrit avant calcul. E (E/e1125.py, e1125_diag.py, sorties) et V (V/RAPPORT_V.md, scripts) ont travaillé indépendamment, et leurs chiffres concordent.

**Verdict à la lettre du protocole : NON**, à cause de C1 à R200 seulement. **Sur le fond : aucune contradiction entre la v26 et les données**, mais un test peu discriminant. E et V jugent tous deux le critère C1 à R200 mal posé.

## X-COP (12 amas)
- **C1 jusqu'à R500 : 12/12.** À 0,1, 0,2, 0,5 et 1 R500, les amas sont au-dessus de la loi (rapport 1,3 à 4,6) et l'état non polarisable est stable avec la charge des données, dans toutes les variantes.
- **C1 à R200 : 1–2/12 au-dessus de 1,3.** On trouve M_obs/M_loi = 1,22 ± 0,18 (V) et 0,97–1,51 selon les amas et les variantes (E). L'état non polarisable y reste stable pour 12/12 (Δ_d > 0 partout).
  - **Lecture :** en phase non polarisable, la quantité de charge est libre ; être à moins de 30 % de la loi n'y est pas interdit. Le critère teste la marge de 1,3, pas l'état (V, E). Avec une marge de 1,1, on aurait 11/12.
  - **Fait observationnel :** l'excès de masse des amas sur la loi est concentré dans les cœurs (×2–4 à 0,1 R500 ; ×1,5 à R500 ; ×1,2 à R200).
- **C2 : OUI.** M_dyn/M_HSE = 1,051 ± 0,137 à R500 et 1,058 ± 0,237 à R200 (pentes +0,16 et −0,23 par dex, non significatives), contre 0,673 ± 0,054 si la loi s'appliquait (E = V). **Réserve (V) :** C2 ne fait que vérifier que le budget de baryons se referme sur la fraction cosmique ; il n'est pas propre à la GKR.

## Groupes X (16, Gastaldello 2007)
- **C3 : OUI.** Aucune contradiction robuste (E = V). Deux couples ne sont en contradiction que dans certaines variantes :
  - NGC 2563 à 0,05 R500 : au-dessus de la loi alors que l'état non polarisable est instable dans 4 variantes sur 8 ;
  - RGH 80 à 0,05 R500 : sous la loi dans 1 variante sur 8.
  
  Selon V, les deux disparaissent si le NFW publié ne décrit que la composante sombre.
- **Hystérésis.** Avec la charge fantôme, l'état polarisable est localement stable presque partout. Avec la charge des données, l'état non polarisable l'est aussi. Les cœurs de groupes et d'amas sont donc **bistables** : c'est l'histoire (la sélection dans le halo hérité, 1124) qui fixe l'état, et les données exigent l'état non polarisable.
- **C4 : deux lectures.**
  - **Critère strict** (au-dessus de la loi aux 5 rayons) : passé seulement au-dessus de 6–8e13, ce qui est incompatible avec le seuil de sélection de 1–2,5e13. Le dernier échec est MKW4, à la loi à R500 (rapport 1,14–1,27), pour la même raison qu'en C1.
  - **Stabilité non polarisable seule :** elle n'échoue qu'à 0,05–0,1 R500 pour M500 ≤ 3,3e13. C'est compatible avec le haut de la fenêtre 1–2,5e13.

## Réserves (V)
- Critère « à la loi mais état polarisable instable » : il est mal posé, car une coïncidence est permise en phase figée. Le critère « sous la loi » ignore l'épuisement de la charge.
- Table de Gastaldello : son en-tête la dit « UNRELIABLE », alors que SOURCES.md la déclare vérifiée le 3 déc. (16 groupes identiques à l'article). Le Δ est relatif à ρ_crit(z).
- Deux fichiers X-COP du dépôt divergent (author_xcop_12_clusters.csv contre xcop_eckert19.csv). C'est le second qui a été utilisé.

## Conclusion
La v26 est cohérente avec X-COP et les groupes X : aucune contradiction robuste, et le niveau de masse est retrouvé avec la fraction cosmique. Mais les amas testent surtout la sélection des phases. En phase non polarisable, la quantité de charge n'est pas prédite par la loi. Le test discriminant des amas sera celui des profils internes (1127) et des membres (1126).
