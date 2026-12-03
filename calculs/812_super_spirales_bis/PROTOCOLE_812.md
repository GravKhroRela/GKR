# Protocole 812 — Super-spirales, reprise propre de 810 (« 810bis »)

Écrit le 1er décembre 2026, avant tout calcul. Les critères ne changent plus ; tout écart sera déclaré « hors protocole ».

**Objet.** Le seuil σ* de 809c prédit que les disques en rotation avec V_flat > 344,3 km/s sont en phase figée. Le test : les objets au-dessus du seuil (H) sont-ils mieux décrits par la phase figée que par la loi, et les objets sous le seuil (L) par la loi ?

**Règle de décision de l'auteur (1er déc.).** Verdict SOUTENU : on accepte le terme 811 et on lance l'étape 3. Tout autre verdict : on abandonne σ* et on ouvre la discussion sur la « mémoire de l'histoire ».

**Déclaration d'honnêteté.**
- Les résultats de 810 sont connus. Avec baryons ponctuels et asymptote, la loi sous-prédit les objets H de 0,09 à 0,21 dex, et la phase figée (Moster) les surprédit.
- Les critères ci-dessous ont été écrits en connaissant ces chiffres. Ils sont symétriques et n'ont pas été réglés pour produire un verdict donné.
- **Puissance faible.** Il n'y a que 3 objets H. Les auteurs qualifient d'« extrêmement incertaines » les décompositions de deux d'entre eux (NGC5635 et UGC12591), et UGC12811 n'est que 1,6 km/s au-dessus du seuil. Même un verdict SOUTENU ne serait qu'un indice faible.

## 1. Données

**Vérification (faite avant ce protocole).** `untrusted/donnees_web/diteodoro23_tables.csv` a été comparé à une seconde extraction indépendante des tables 1 et 3 (ar5iv), copiée dans `812/donnees/diteodoro23_ar5iv_2e_extraction.csv`. Résultat : 120 valeurs comparées, **0 écart**. Statut : concordant, mais toujours non fiable par principe (deux extractions du même texte HTML). La seconde extraction ajoute j*, log c et l'indicateur de bulbe.

**Masses**
- M_gas = 10^logMgas, facteur 1,36 inclus.
- Trois conventions de M/L stellaire :
  - **M1 (principale)** : logMs_dec, masses de la décomposition de la table 3 ;
  - **M2** : logMs_W1, avec Υ_W1 = 0,6 (table 1) ;
  - **M3** : logMs_W1 + log(0,9/0,6) = +0,176 dex, soit Υ_W1 = 0,9, haut de la fourchette d'environ 40 % des auteurs.

**Géométrie (P)**
- **R_d = j* / (2 V_flat)**. C'est la relation d'un disque exponentiel à courbe plate. Variante **R×1,4**, motivée par le seul objet commun avec SPARC : pour UGC02885, R_disk(SPARC), ramené à D = 71 Mpc, vaut 10,0 kpc, contre 7,3 kpc pour j*/(2V).
- **Disque stellaire** : disque exponentiel mince (Freeman), de masse M*(1 − B/T).
- **Gaz** : disque exponentiel mince, de rayon 2R_d.
- **Bulbe** : Hernquist de rayon a = 0,1 R_d, uniquement pour les 5 objets marqués « bulbe » (NGC1167, NGC1324, NGC2713, NGC5635, UGC08179).
  - Principal : B/T = 0,2.
  - Variantes : B/T = 0 et 0,4.
- V_bar²(r) = V_d² + V_g² + V_b² dans le plan.

## 2. Seuil (inchangé depuis 809c et 810)

- V_seuil = 243,5 × √2 = 344,3 km/s.
- Objets H : NGC5635, UGC12591, UGC12811. Les 12 autres sont L.

## 3. Prédictions

**Fenêtre de comparaison (P).** V_pred = moyenne de V_c(r) sur 41 rayons régulièrement espacés de r ∈ [4R_d ; 8R_d]. C'est la partie plate externe, d'environ 30 à 60 kpc.
- Variantes de fenêtre : [3 ; 6] R_d et [6 ; 12] R_d.

**Loi (phase souple)**
- g_N(r) = V_bar²/r.
- On résout g_N = 2B(y − D(y)) en y, puis g = B(2y − D) et V_c² = g·r.
- Constantes : B = 6a0, a0 = 1,132e-10 m/s².
- Approximation de loi algébrique au plan médian (P), comme pour SPARC en 801 et 809.

**Phase figée**
- V_c² = V_bar² + f_c V_NFW², avec f_c = 0,84 (convention 807).
- **Famille M (Moster)**, sans paramètre libre :
  - M200 obtenu par inversion de Moster 2013 à z = 0 pour le M* de la convention ;
  - c = 10^(0,905 − 0,101 log(M200 h / 10¹²)) (Dutton–Macciò 2014), h = 0,674 ;
  - R200 défini à 200 ρ_crit, avec H0 = 67,4.
- **Famille F (libre, bornée par la fraction baryonique)** :
  - log M200 ∈ [log(M_b/f_b) ; 15], avec f_b = 0,157 ;
  - c fixé sur Dutton–Macciò.
  - On cherche le M200 qui donne V_pred = V_flat. Trois issues : « capable » (solution dans l'intervalle), « trop lent » (même M200 = 10¹⁵ ne suffit pas), « trop rapide » (même la borne f_b surprédit).

**Incertitudes**
- Loi : σ_L = √[(eV/(V ln10))² + (¼ · M*/M_b)²(elogMs² + 0,1²)] (formule de 810).
- Figé, famille M : σ_F = √(σ_L² + 0,10²). Le terme 0,10 dex représente la dispersion de M_h à M* fixé, prise à 0,3 dex, avec V ∝ M_h^(1/3).
- Écarts : Δ_L = log(V_flat / V_loi) et Δ_F = log(V_flat / V_F,M).

## 4. Classement par objet (convention principale : M1, R×1, B/T = 0,2, fenêtre [4 ; 8])

- Loi OK si |Δ_L| ≤ 2σ_L.
- Figé OK si |Δ_F| ≤ 2σ_F.
- **H « passe en figé »** : figé OK, famille F capable, et |Δ_F|/σ_F < |Δ_L|/σ_L.
- **H « décrit par la loi »** : loi OK et |Δ_L|/σ_L < |Δ_F|/σ_F.
- **L « décrit par la loi »** : loi OK et |Δ_L|/σ_L < |Δ_F|/σ_F.

## 5. Tests et verdicts (convention principale)

- **T1 (loi sous le seuil).** Moyenne de Δ_L sur les objets L, pondérée par 1/σ_L². Satisfait si |moyenne| < 2 erreurs ou |moyenne| < 0,05 dex.
- **T2.** Nombre d'objets H qui « passent en figé ».
- **T3.** Nombre d'objets L « décrits par la loi ».

| Verdict | Condition |
|---|---|
| **SOUTENU** | T2 ≥ 2/3, T1 satisfait et T3 ≥ 9/12 |
| **RÉFUTÉ** | Au moins 2 objets H sont « décrits par la loi » |
| **NON SOUTENU** | Tous les autres cas (la raison est indiquée) |

**Robustesse.** On recalcule le verdict pour M2, M3, R×1,4, B/T ∈ {0 ; 0,4} et les deux autres fenêtres, en changeant un facteur à la fois. Si le verdict principal est SOUTENU mais change dans au moins une variante, il est qualifié de **SOUTENU FRAGILE**. Pour la règle de l'auteur, un SOUTENU FRAGILE reste un SOUTENU ; il sera signalé.

**Contrôle de chaîne (information, sans effet sur le verdict).** La famille F, ajustée à V_flat en M1, doit retrouver le log M_h de la table 3 à 2σ près (elogMh) pour au moins 12 objets sur 15. Si ce n'est pas le cas, la chaîne baryons et fenêtre est déclarée suspecte et le verdict est marqué « sous réserve ».

**Information (sans effet sur le verdict)**
- Verdict recalculé en excluant NGC5635 et UGC12591.
- Δ_L en fonction de V_flat : pente et saut au seuil.

## 6. Organisation

- **E** : `812_super_spirales_bis/E/`. **V** : `812_super_spirales_bis/V/`, agent indépendant qui ne lit pas E.
- `python3 -I -B`, numpy et scipy. Rien dans /tmp, aucun kill.
- Constantes : G = 6,674e-11 SI, M☉ = 1,989e30 kg, kpc = 3,0857e19 m.
