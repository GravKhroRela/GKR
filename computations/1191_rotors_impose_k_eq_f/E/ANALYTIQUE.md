# 1191 — E : comment les rotors pourraient-ils imposer k = f ?

## Q1 — La charge peut-elle payer le déficit des rotors ? [D, C]
- Coût du déficit par rapport à la bande pleine, à champ nul : (8/3)·C en unités a0²/(4πG), avec C = 3∫t²(1−A)dt (uniforme : C = 1 − A = 1/19 ; fenêtre R226 : C = 0,00184).
- Énergie cinétique de la charge sur ses cercles : ρ_c V²/2, avec ρ_c = (M_b/4π r_b³) m′(r)/r². Dans le plateau (m′ ≈ f, V ≈ V_f, G M_b = a0 r_b², V_f² = a0 r_b) :
  **coût / (ρ_c V²/2) ≈ (16/3)(C/f) r²** [D].
- Témoin (M_b = 6e10 M☉, calcul exact avec m⋆(r)) :

| R (kpc) | spectre uniforme | fenêtre R226 |
|---|---|---|
| 300 | 3 362 | 118 |
| 400 | 6 001 | 210 |
| 500 | 9 399 | 329 |

- **C1 : NON.** La charge qui tombe ne peut pas payer l'excitation des rotors : il manque un facteur 10² à 10⁴, et le rapport croît comme r². L'énergie potentielle de chute est du même ordre que V² par unité de masse : elle ne change pas la conclusion.
- **Quelle source a la bonne échelle ?** Avec a0² = Λc⁴/72, a0²/(4πG) = ε_Λ/36 : le déficit coûte 3,9×10⁻³ ε_Λ (uniforme) ou 1,4×10⁻⁴ ε_Λ (fenêtre), **uniformément dans le volume**. Seuls le vide et l'horloge ont une densité d'énergie de cette échelle à 300–500 kpc [D]. Le gain d'ouverture du domaine (≈ (2/3)b^{3/2} dans ces unités, b ≈ 8×10⁻⁴ à 300 kpc) est trop petit de quatre ordres.
- **Conséquence** : le déficit 1 − A, donc f, ne peut pas être fixé galaxie par galaxie par la charge ; s'il existe, c'est une propriété du vide, naturellement **universelle**. C'est ce qu'exigent les observations (f identique dans toutes les galaxies), mais cela retire au « même événement » la possibilité de relier f à k.

## Q2 — Une rétroaction de point fixe k = f ? [D]
- **Le spectre neutre ne peut pas répondre.** La précession unitaire conserve le spectre de la covariance C (« ih̄Ċ = [h, C] », note minimum collectif p. 2) : A est un invariant de la dynamique. La charge peut seulement déplacer les valeurs propres entre niveaux (excitation au-dessus de l'arrangement optimal, coût R_C ≥ 0), ce qui coûte de l'énergie que la charge n'a pas (Q1).
- **Le critère de phase h vs p (brouillon, annexe I.3)** : dans la réduction radiale, X = max(h, p) ; pour h < p les rotors comblent p − h et le champ total est la loi **quelle que soit la charge**, mais la charge n'est alors pas en chute libre ; la chute libre exige h ≥ p. Les deux ensemble donnent h = p, « condition d'appariement, pas un résultat dynamique » (brouillon). Ce n'est pas une rétroaction qui verrouille k sur f : c'est la même condition, réécrite.
- **C2 : NON** dans la théorie actuelle : aucun terme ne relie la quantité de charge par moment cinétique au contraste des rotors.

## Q3 — Couples d'une polarisation neutre non sphérique [Ca]
- Une composante quadripolaire relative ε du champ exerce un couple par unité de masse ~ ε g R, d'où t_J ~ J/(ε g R) ~ (R/V)/ε.
- R/V = 0,17 / 0,56 / 1,69 Gyr à 30 / 100 / 300 kpc ⇒ t_J ≈ 1,7 / 5,6 / 17 Gyr pour ε = 0,1.
- La polarisation x est une fonction du champ total : elle suit la forme de la matière, elle n'a pas d'anisotropie propre. Ces couples sont ceux de la théorie des couples de marée ordinaire, qui donnent précisément la relation de Fall, ~7 fois plus dispersée que la BTFR.
- **C3 : NON à 300–500 kpc aujourd'hui ; possible pendant l'effondrement (rayons plus petits), mais sans raison de donner k = f** : ils produisent la dispersion de Fall, pas une pente universelle.

## Q4 — Collisions [D]
- En chute libre, la charge n'a que la pression de contact P = 2πGκλ³ρ² = Kρ². Polytrope n = 1 : α² = (n+1)K/(4πG) = K/(2πG) = κλ³, **R = π√(κλ³)**, indépendant de la masse : 0,99 / 1,72 / 3,14 kpc pour κ = 0,1 / 0,3 / 1 kpc².
- **C4 : OUI** : une charge relaxée par collisions forme un cœur de ~1 kpc, pas un plateau. Les collisions ne peuvent pas être le mécanisme.

## Q5 — Ce qui manque
1. **Pour f** : un couplage du secteur neutre au vide ou à l'horloge, seul réservoir à la bonne échelle (~10⁻⁴–10⁻² ε_Λ), qui fixe le déficit à une valeur universelle. La précession unitaire seule ne le peut pas (spectre conservé). Construction, pas observation.
2. **Pour k** : un mécanisme qui fixe la masse de charge par unité de moment cinétique à f V_f/G dans toutes les galaxies, à ~6 % près (observation : BTFR), alors que les moments des baryons sont dispersés d'un facteur ~7 de plus (relation de Fall). Ni les couples de marée, ni les collisions, ni le travail de la charge sur les rotors ne le font.
3. **Le lien** : comme f est fixé par le vide et k par la formation, k = f exige soit que la formation de la charge soit elle-même pilotée par une grandeur du vide (a0), soit que la théorie contienne un rappel qui ramène la charge vers h = p. Le premier est une piste de formation (ouverture à accélération fixée, R230) ; le second est le rappel que le pilier a supprimé (la charge « soutenue » de la v26).

## Verdict E
C1 NON (facteur 10²–10⁴), C2 NON, C3 NON (aujourd'hui ; marées ordinaires pendant la formation), C4 OUI. **Le « truc manquant » n'est pas dans la théorie actuelle.** Le plus économique : (i) un couplage neutre–vide qui fixe f universellement, et (ii) une formation de la charge pilotée par a0. Il y a une tension de fond : le pilier (chute libre) a retiré exactement le rappel qui verrouillait la charge sur la loi dans la v26.
