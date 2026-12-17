# 1194 — BILAN : le facteur 2 et le complément dans les rotors ; variante d'expulsion

17 décembre 2026. E : E/ANALYTIQUE.md (avec trois suites de l'Amendement A : phase v26, vagues, paroi progressive), e1194.py, sorties CSV. V : V/V_1194.md (code indépendant, n'a pas lu E ; l'Amendement A lui a été transmis, pas les suites 1–3, écrites après). Contrainte de l'auteur : le vide est strictement non polarisé au niveau cosmologique.

## Critères (E et V concordent sauf mention)
| Critère | Retenu | Contenu |
|---|---|---|
| C1 Newton | **OUI [D]** | A = 0 sans couplage : g = n exactement, moitié directe, moitié relayée. **Correction de V** : pour 0 < A < 1 on n'a pas une loi de type MOND mais une renormalisation de G (champ faible g = n(2 − A)/(2(1 − A)), champ fort g − n → A) ; seul A = 1 donne la loi (vérifié à 1e-11). |
| C2 couplage c | **PARTIEL** | g = G_A(b + (1 − c)q) − (b + (1 − c)q)/2 + n/2 [D]. c = 1 est la valeur de compensation, **réglée** ; à A = 0 il diviserait la charge par 2 dans le vide non polarisé, donc il doit dépendre d'un état du domaine distinct de A (c = A rend la règle inatteignable dès que q > p⋆, V). Énergie et impulsion non conservées sans flux ajouté : ∂ℰ/∂q = −n/2 ≠ −g (V). |
| C3 complément par A | **PARTIEL** | Équivalence exacte : règle ⇔ A = max(0, A_req) [D]. Mais aucun principe : ∂ℰ/∂A ne dépend pas de q (V) ; A_req varie à l'intérieur de chaque galaxie (médiane 0,76, amplitude 0,19–0,25), alors que la note pose la conservation du spectre. |
| C4 SPARC (règle avec q/2) | **OUI à la lettre, avec (b) seulement** | à 5 % de la loi : Moster 72 % (E) / 70,6 % (V) ; halos plafonnés (b) 93 % / 90,8 % ; V200 = V_flat 78 % / 75,8 %. Tully–Fisher : 0 dex ajouté avec (b), 0,021–0,028 avec Moster. Le plafond revient à M200 = 28,5 M* (145 galaxies sur 153). Les échecs sont aux centres (pic NFW). |
| C5 amas | **NON** | À R500 la règle se réduit à la loi : 0,53–0,64 de ΛCDM dans les amas (0,58 à 1e15). Forme correcte (excès concentré au cœur, ×1,2 à ×2,7 la loi) mais amplitude trop faible d'un facteur ~2. |
| C6 expulsion (Amendement A) | **OUI à la lettre, avec exigences** | Sans couplage, g balaie [b + q′, g⋆(b + q′)] et la loi est atteignable ssi q′ ≤ p⋆ [D]. Fraction à expulser (trop-plein) : médiane 11–11,5 %, p90 47 %, 31 % sans expulsion (b) ; 35 %, p90 71 % (Moster, V). Énergie : 1,5–1,6e53 J (paroi 1 Mpc) ≪ énergie du vide du domaine, mais ~10 fois le gain de polarisation calculable (V ; E : rapport 0,1–0,3), et le vide ne fournit aucun travail dans l'action actuelle (V 1191). |

## Exigences de la variante d'expulsion (V, avec les réponses de l'auteur)
- **A local ou expulsion totale.** Avec q′ > 0, A doit varier localement (contraire à la conservation du spectre). **Si toute la charge propre du domaine est expulsée, A = 1 partout et la loi vient des rotors seuls, spectre conservé** (V).
- **Paroi.** Sans barrière, la coquille expulsée retombe en 6 Gyr (paroi à 1 Mpc) ou 13 Gyr (2 Mpc) ; une barrière imperméable devrait tenir ~1e-16 Pa (V). L'auteur : expulsion par vagues, paroi progressive sans falaise. E (suites 2–3) : les vagues sont le refroidissement de la v26 (pas de force de volume, centre de masse en chute libre) ; la marche σ*² étalée sur L garde les satellites liés à leur charge si L ≳ 60–210 kpc (Sextans le plus exigeant) ; la charge de l'hôte dans la couche est aspirée vers l'intérieur (force/gravité = (σ*²/V²)(r/L), 2 pour la Voie lactée à L = r, 25 pour V = 50 km/s) : circulation aspiration / vagues à étudier.
- **Satellites et Groupe local.** V à la paroi : la vitesse circulaire chute de 181 à 87 km/s (Voie lactée, paroi 1 Mpc) ; M31 (0,78 Mpc) est dans un domaine de 1 Mpc. Une paroi imperméable à la charge entrante ferait perdre leur charge aux satellites qui entrent, contre 1143 ; la phase v26 (satellites non polarisés dans l'hôte, une seule polarisation par milieu) et la paroi progressive vont dans l'autre sens.
- **Amas non polarisés** (sélection v26 : rien de polarisable au-delà de ~2,5e13 M☉) : masse = ΛCDM, posé et non prédit (V). Les seuils de la v26 sont à recalculer avec la nouvelle charge.

## Verdict
La version couplée (facteur 2 par c = 1) repose sur trois choix posés et échoue sur les amas : **abandonnée**. La variante d'expulsion de l'auteur est la plus prometteuse, surtout sous sa forme **expulsion totale de la charge propre des domaines polarisés, A = 1 conservé** : la loi vient des rotors seuls (déjà établi dans la note), sans réglage ni couplage, et les amas et le fond gardent la charge de ΛCDM. Restent à construire : le mécanisme et la source d'énergie de l'expulsion (≈ 10 fois le gain de polarisation), la paroi progressive et la circulation de la charge, et ce que lisent les rotors d'un domaine (charge d'un satellite non polarisé).

## Ce que le dossier ne doit pas affirmer (fusion E et V)
1. Que c = 1 découle de X = P_v + Σλ P_c (réglé).
2. Qu'un couplage fonction du seul A est compatible avec le vide non polarisé.
3. Que la règle du maximum ou la borne A ∈ [0, 1] découlent d'un minimum d'énergie.
4. Que A peut s'ajuster localement sans mécanisme (sauf expulsion totale, A = 1).
5. Que des contrastes intermédiaires donnent une loi de type MOND (ils renormalisent G).
6. Que la règle passe SPARC avec les halos de ΛCDM (seul (b), posé, passe).
7. Que le facteur 2 résout les amas.
8. Que l'énergie et l'impulsion sont conservées avec le couplage.
9. Que les galaxies expulsent « la moitié » de leur charge (0 à plus de 70 %, selon le halo ; 100 % dans la forme A = 1).
10. Que le vide paie l'expulsion (W ≪ E_vide n'établit aucune disponibilité).
11. Que la variante prédit la masse des amas (posé).
12. Que la paroi est acquise.
13. Que la variante est sans conséquence hors du domaine (V chute d'un facteur 2 à 3 à la paroi : satellites lointains, Groupe local, flot de Hubble local).
14. Que les suites 1–3 de l'Amendement A (phase v26, vagues, paroi progressive) sont vérifiées par V (E seul).

## Erratum (17 déc., après la relecture de l'auteur)
1. **Bilan d'expulsion incomplet** : les 1,5–1,6e53 J (E et V) ne comptent que la montée jusqu'à la paroi ; la marche M_c σ*² ajoute 2,08e53 J (moitié de la charge de la Voie lactée) ou 4,04e53 J (toute la charge) : total ≈ 3,6e53 et ≈ 7e53 J (auteur).
2. **« Énergie libérée » par la charge en trop (E, Q7 et suite 2)** : la quantité ∫(g_c² − g_gardé²)/8πG dV n'est pas un gain mais le coût gravitationnel de la redistribution (la même quantité que le travail de montée, calculé autrement : rapport ≈ 0,92–0,99). Les rapports « 0,1–0,3 » de E sont sans objet. Le seul gain possible doit venir du hamiltonien des rotors, pas du champ newtonien.
3. **Conservation du spectre** : l'évolution unitaire conserve les valeurs propres de la matrice d'occupation, pas le contraste dans une base qui évolue (R197, R219, auteur). Un contraste effectif local est donc admissible sans évolution non unitaire ; l'objection « A local contre la conservation du spectre » (V, C3 et C6) est levée, au prix de l'énergie du désalignement.
4. **Vagues** (auteur, reproduit) : la charge en transit gravite ; pour rester à 5 % de la loi (6e10 M☉, 630 km/s depuis 10 kpc), débit ≤ 41,7 / 13,4 / 8,0 / 4,0 M☉/an à 100 / 300 / 500 / 1000 kpc, contre 550 M☉/an requis pour 3,3e12 M☉ en 6 Gyr : circulation permanente exclue.
5. **Lentilles empilées** (Mistele et al. 2024) : moyenne sur des galaxies isolées, pas un domaine de 1 Mpc pour chaque galaxie.
