# BILAN 1129 — Cœur des amas : la charge figée secouée par la rétroaction des trous noirs centraux

11 déc. 2026. Le protocole a été écrit avant calcul. E (E/ANALYTIQUE.md, e1129.py, out_e1129*.txt) et V (V/RAPPORT_V.md, code en coquilles indépendant tiré de la fonction de distribution d'Eddington) ont travaillé indépendamment.

**Verdict : NON (E = V).** Dans les plages de paramètres observées, les fluctuations du potentiel dues aux trous noirs centraux ne transforment pas la pointe de la charge en cœur. Les calculs témoins gardent leur pointe, le verdict n'est donc pas suspendu.

## Résultats
- **C1 (énergie) : OUI** sur le bilan brut.
  - Besoin : 3,7e60 erg pour un cœur de 15 kpc (E), ou 1,9e59–1,0e60 erg pour 10–20 kpc (V, à masse extérieure fixée).
  - Disponible : 1e61–1e63 erg, soit 7 à 4 400 fois le besoin.
- **C2 (β) : NON, 0/12.** β ≈ 0,90–0,93 (E, échantillonnage de Jeans) et 1,01–1,02 (V, Eddington). L'écart au témoin est ≤ 0,03.
- **C3 (r_core) : NON.** L'ajustement à cœur tend vers r_core → 0 (V) ou ~1 kpc (E).
- **C4 (γ_tot) :** 1,31–1,44. Le seul PARTIEL (V, 1e15) vient de la BCG générique : le témoin donne la même valeur.
- **Rayon d'action.** Par rapport au témoin, la densité baisse de 10–30 % sous 5 kpc (E). La masse baisse de 10–25 % sous 2 kpc, de 3–11 % sous 5 kpc et de ≤ 3 % sous 10 kpc (V). L'effet ne monte jamais jusqu'aux 10–20 kpc où il faudrait creuser.
- **Hors plage observée.** Avec M_g = 3e11 M☉, la densité tombe à 0,44–0,85 du témoin sous 13 kpc (E). Avec M_g = 1e12 M☉, dix fois le gaz froid maximal observé, on obtient β = 0,83, r_core ≈ 6 kpc et γ_tot = 1,41 (V) : toujours insuffisant.

## Pourquoi (analyse corrigée)
- Le gain par cycle est du second ordre, en (δΦ/σ²)². Il est grand seulement là où le gaz déplacé pèse lourd devant la masse enfermée, c'est-à-dire sous ~5 kpc.
- Vers 10–20 kpc, la charge, la galaxie centrale et le gaz enferment > 5e11 M☉ : le gain y chute d'un facteur 10–100.
- Chaque cycle disperse surtout les énergies au hasard (largeur ~7e3 (km/s)² par cycle, contre une dérive moyenne de ~1e3) (V).
- L'estimation analytique initiale de E, une dizaine de cycles, était une moyenne trop optimiste.

## Réserves (V)
- Le modèle favorise le mécanisme : gaz qui disparaît sans coût d'énergie, fluctuations sphériques et cohérentes, pas de contraction préalable.
- Le cycle du protocole est sans doute irréaliste. Vider 1e10–1e11 M☉ du centre en 1 Myr demande 1e62–2,5e63 erg par cycle.
- Ces deux points vont contre le mécanisme : le NON est robuste.

## Conclusion
- Le cœur des amas reste un échec de la v26. Ce n'est pas un calcul incomplet du côté des trous noirs centraux.
- Piste issue de l'échange avec l'auteur (11 déc.) : un domaine central polarisé tôt, contenant une charge tiède, formerait un cœur isotherme. Pour σ ≈ 400 km/s et ρ0 ≈ 1e8 M☉/kpc³, r_c ≈ 15 kpc. C'est la même exigence que pour les barres (1119) : lever le verrou qui rend froide la charge polarisée.
