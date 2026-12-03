# Protocole 843 — Bord conservatif : la phase souple réorganise la masse sans en créer (étude ; l'action n'est pas modifiée)

Écrit le 2 déc. 2026, avant tout calcul. Les critères ne changent pas après.

## Hypothèse
La phase souple ne crée pas de masse gravitante : la masse fantôme de la loi est la masse du condensat et des baryons réorganisée (charge conservée). Le domaine souple d'un halo s'arrête donc au rayon R_G où la masse fantôme enfermée égale la masse réelle enfermée :
M_ph(R_G) = M_b + M_c(<R_G), avec M_ph(r) = g_loi(G M_b/r²) r²/G et M_c = NFW de Moster (convention 838).
Au-delà, le champ est celui de la masse réelle : la croissance est celle de ΛCDM par construction (D).

## Partie A — Rayon du bord
R_G/R200 pour M_b = 1,3 M_* (Moster) et pour la galaxie KiDS moyenne (log M_gal = 10,69), ainsi que pour log M_* = 9, 10, 10,5, 11. Si M_ph > M_réelle partout ou nulle part, le signaler (pas de bord).

## Partie B — Lentilles (code et conventions de 838 : ΔΣ projeté, deux halos Sheth–Tormen et b = 0, D1 GAMA, D2 KiDS, D3 KiDS tranches)
Modèle G : loi jusqu'à R_G, masse réelle au-delà (continuité automatique). Lectures f_sat = 1 et 1,3 au-delà de 0,3 Mpc.
- **Critère B** : χ²(G) − χ²(L) ≤ +10 sur D1, et sur D2 et D3 avec f_sat = 1,3 (b ST).

## Partie C — SPARC
Fraction des points mesurés à l'intérieur de R_G (halo de Moster, M_b de SPARC au dernier point). **Critère C** : ≥ 95 %.

## Verdicts
- **GAUSS-OUI** : B et C tenus. Bord émergent sans constante, croissance ΛCDM garantie.
- **GAUSS-PARTIEL** : C tenu, B tenu seulement sur D1 ou seulement avec f_sat = 1,3 pour une partie.
- **GAUSS-NON** : C violé, ou B violé sur D1.

## Méthode
E calcule (`E/e_843.py`). V refait tout indépendamment à partir de ce protocole et du protocole 838, en réutilisant son propre code V, sans lire aucun E/. Python 3 -I -B, numpy/scipy seulement.
