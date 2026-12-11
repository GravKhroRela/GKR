# BILAN 1130 — Centre isotherme des amas (« halo polarisé tiède », piste de l'auteur)

11 déc. 2026. Le protocole a été écrit avant calcul ; C6 a été ajouté avant tout résultat, à la demande de l'auteur. E (E/e1130.py, out_e1130*.txt) et V (V/RAPPORT_V.md) ont travaillé indépendamment.

**Verdict global : NON (E = V)** pour les cœurs d'amas dans la v26 telle qu'écrite.

## A — Données (sept amas de Newman+13)
- **A(b), sans paramètre (σ_c = dispersion des étoiles de la BCG, 250–460 km/s) : NON (E = V).** r1 = 3–21 kpc, pas de cœur. ⟨β⟩ = 0,96–0,99, ⟨log r_core⟩ = −1,3 à −1,5, ⟨γ_tot⟩ = 1,42–1,43.
- **A(a), σ_c libre (200–500 km/s) : NON au sens du protocole, avec des succès isolés.** L'optimum est au bord de la plage (450–500 km/s ; ~600–650 km/s au-delà, d'après V). r1 = 30–60 kpc.
  - Avec des BCG légères ou étendues, 2 cas sur 18 passent les trois critères (E).
  - Les BCG compactes ne forment jamais de cœur.
  - En moyenne à 500 km/s : γ_tot = 1,33, β = 0,79, log r_core = 0,02 (V).
- **C6 (halo polarisé, q < a0) : NON partout, et de façon structurelle (E = V).**
  - Dans la région isotherme, q/a0 vaut 1,8–3,2.
  - La continuité de masse en r1 impose q(r1) = champ de la charge figée, qui ne retombe sous a0 qu'à 270–880 kpc.
  - Densité la plus forte permise : 1,9e7 / 1,3e7 / 9,7e6 M☉/kpc³ pour un cœur de 10 / 15 / 20 kpc. Les cœurs ajustés demandent 3e7–3e9.
  - En densité de surface : 400–1500 M☉/pc², pour une borne d'environ 190.
- **C5 :** OUI pour (b) ; pour (a), seulement jusqu'à ~600 km/s.

## B — Cohérence avec la théorie : NON (E = V)
1. **Le centre ne peut pas être polarisé (C6).** Donc λ = 0 : pas de contact, pas de thermalisation.
2. **Dégénérescence de Bose.** La condensation ne cesse qu'au-dessus de m ≈ 9–33 eV au cœur des amas et de 19–260 eV au centre des galaxies, au-delà de la fenêtre actuelle (≤ 1,8 eV). Dans la fenêtre, D ≥ 1e3 : la charge condense au repos.
3. **Pas de thermostat admissible.** Les voies 1116, 1117, 1122, 1123 et 1129 restent fermées.
4. **Régime fluide (V).** Si l'on suppose λ = 1, la conduction de la chaleur sur 15 kpc prend 35 Gyr à > 1e14 Gyr : pas d'isothermie globale.

## Observations associées (littérature, 11 déc.)
- La relation de Donato (ρ0 r0 ≈ 140 M☉/pc², galaxies) ne s'applique pas aux amas.
- Les amas ont une densité de surface d'environ un ordre de grandeur plus élevée (~1e3 M☉/pc² : Chan 2014 ; étude Chandra de 12 amas relaxés, arXiv:2006.12320 ; Abell 611 ~2350 M☉/pc²).
- Les galaxies sont sous la borne de la loi d'aire (~190 M☉/pc² pour un cœur uniforme), les amas au-dessus.

## Lecture
- **Galaxies.** Un « halo polarisé tiède » reste possible : la densité de surface est sous la borne, et le plafond a0 donnerait une raison à la relation de Donato. Il reste à trouver le thermostat et à lever le verrou de Bose.
- **Amas.** La v26 interdit un cœur polarisé, ce que les observations confirment, puisque leur densité de surface dépasse la borne. Leur centre est figé, et l'aplatissement observé reste inexpliqué.
- **Ce qu'il faudrait changer pour un cœur d'amas polarisé :** la barrière infinie de 𝒰1 au-delà de a0 (choix de construction du modèle de rotors), puis la fenêtre de m (borne de 1,8 eV, contrainte de construction) et le thermostat. Ce sont des décisions de l'auteur.
