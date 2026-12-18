# 1218 — PROTOCOLE (temps limité) : le vide comme superfluide — la contrainte de l'horloge tient-elle la paroi ?

Écrit le 18 décembre 2026, avant tout calcul. Accord de l'auteur (« va y »). (Le numéro 1217 a été pris deux fois le même jour : 1217 « pression du halo extérieur » dans le dépôt, 1217 « pont rotors–Verlinde » dans une autre session.)

## Point de départ
- 1216/1217 (V) : pour toute sphère stationnaire, Π(λ_c) + 2K_u∫u′²/r dr + C − J_c (+ G_h − P_ext) = 0 ; aucune voie interne testée ne fournit le gain manquant : ≥ 1,6–1,8 Π₀ en paroi large (R_h ≈ 480–550 kpc), 13–17 Π₀ à R_h ≈ 230–300 kpc, 55–76 Π₀ en paroi mince à r_ex (Voie lactée). Π₀ = (P/2)λ_kh 9H²/c² = 3,45e-15 J/m³.
- Ces dossiers ont tous pris la pénalité sous sa forme déjà relâchée, Π(λ) = Π₀λ/(1+λ), sans résoudre le champ d'horloge à travers la paroi.
- Article v27 (annexe « Sélection des phases », « Relaxation de l'horloge ») : dans un domaine polarisable quasi statique, l'horloge se relâche jusqu'à K̄ = 3H/2c et reste à 3H/c au dehors ; elle conserve ∫(K − 3H/c)dV ; le coût net d'un volume polarisable est la moitié de la pénalité non polarisable. Question ouverte 6 de la v26 : « l'horloge ne peut porter que ∼Π ».
- Image (auteur, 18 déc.) : le vide comme superfluide (Volovik) ; T joue le rôle de la phase, Q_T celui d'un potentiel chimique ; L_TΨ verrouille la phase du condensat sur l'horloge (relation de type Josephson).

## Questions
- **Q1 (D)** : écrire, en symétrie sphérique et en régime quasi statique, l'énergie et les équations du champ d'horloge (bloc khronométrique (P/2)[a·Ĉ·a − λ_kh K²], pénalité −(P/2)λ_kh λ_tot K̄², contrainte de conservation de ∫(K − 3H/c)dV, lissage 𝒲) à travers une paroi où λ passe de 1 à 0. Établir la contrainte (flux d'impulsion radial) que l'horloge exerce sur la paroi, et dire si le Π(λ) relâché utilisé en 1216 l'inclut déjà (double comptage à exclure).
- **Q2 (D)** : la condition de verrouillage de phase (L_TΨ, γ = 1e-7) des deux côtés de la paroi apporte-t-elle une force sur la charge ou sur la paroi ? Ordre de grandeur.
- **Q3 (N)** : Voie lactée (M_b = 6e10 M☉, K_u = 4e29 J/m, σ* = 248 km/s, α = 3e-6) : ajouter la contrainte d'horloge à l'identité de paroi de 1216. Une paroi large commençant vers 180–250 kpc tient-elle ? Sinon, quelle fraction du gain manquant l'horloge fournit-elle ?
- **Q4 (contrôles)** : si l'horloge fournit une poussée, les seuils de sélection (25,1 / 12,6 / 6,3 ρ̄), la stabilité du fond (rapport ≥ 7,9) et la vitesse du mode d'horloge (= c, complétion d'horloge) restent-ils inchangés ? Pas de bosse de vitesse (SPARC).

## Critères (fixés maintenant)
- C1 : contrainte d'horloge écrite à travers la paroi, sans double comptage avec Π(λ) (OUI/NON).
- C2 : l'horloge fournit au moins le gain manquant d'une paroi large (≥ 1,6 Π₀) avec R_h ≲ 550 kpc (OUI/NON) ; sinon, fraction fournie.
- C3 : contrôles de Q4 satisfaits (OUI/NON).
- Verdict favorable seulement si C1, C2 et C3 sont OUI.

## V
Agent indépendant, code propre, ne lit jamais E/. Pas d'E séparé (temps limité) : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
