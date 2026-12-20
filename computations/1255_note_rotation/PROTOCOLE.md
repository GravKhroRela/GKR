# 1255 — PROTOCOLE : vérification de la note de l'auteur « Rotation interne et thermodynamique des domaines galactiques »

Écrit le 20 décembre 2026, avant tout calcul. Accord de l'auteur (« va y »). Note : `V/note_rotation_auteur.tex` (28 sections, document de l'auteur, non publié ; ses nombres sont des données [note] à recontrôler). Contexte : `V/CONTEXTE.md` (état du problème de la paroi au 20 déc.) et rapports `V/ref_V_*.md` (1247 fenêtre de K_u ; 1250 charge piégée et relation d'Euler ; 1252 théorème du sac ; 1253 sac de poussière ; 1254 lentilles et inventaire). Liberté totale sur le modèle (décision du 20 déc.) ; observations seul juge. Vocabulaire et interdits de rédaction : voir CONTEXTE.md.

## Lecture de E (à vérifier, non à croire)
La note ajoute une phase interne θ (type boule Q) conjuguée à une charge conservée 𝒥, couplée au courant de masse par ηh(λ)(ρθ̇ + j·∇θ). À 𝒥 = 0, E_rot = η²M_h²/(2χV_f) décroît avec V_f : pression P = χω²/2 ≈ 1,2 Π₀ (cas D), qui échappe au lemme de signe (charge conservée), à Euler (énergie en 1/V) et à l'apesanteur (portée par le vide). Stabilité radiale (éq. 15.1) ; profil D : condensat jusqu'à 172,5 kpc, R₅₀ = 550 kpc, loi à 4,5 % sur 5–180 kpc. Décentrage instable : 𝓡 = −0,17, croissance 6,25 Myr, ΔS > 0.

## Questions
1. **Recontrôle [D, N].** Reproduire indépendamment, à partir des équations de la note : le tableau des cas A–D (p, d) ; le profil D (R_c, R₅₀, e_g) ; la stabilité radiale (mode négatif local, correction de rang un, unicité d'échelle 15.x) ; la courbure du dipôle 𝓡 (analytique et différence finie) ; le temps de croissance 6,25 Myr ; si possible le ΔS à énergie fixée (E_c = 1 eV). Signaler tout désaccord. Vérifier la cohérence physique : régularité au pôle (χac² = 4K_u/π²), conservation (6.x), absence de vitesse > c, signe de P.
2. **K_u dans la fenêtre des données [N].** Refaire le profil, la stabilité radiale et 𝓡 pour k = K_u/K_u,v27 = 0,125, 0,3, 0,42 (1247). Le rappel radial tient-il ? Le dipôle s'aggrave-t-il (gradient ∝ K_u) ? Quel k annulerait 𝓡, et est-il compatible avec les naines (Aquarius, CVnIdwA) ?
3. **Lentilles et inventaire [N, C].** Le condensat s'épuise à 172,5 kpc (stock calibré à 180 kpc) ; au-delà la courbe est képlérienne. Confronter à 1254 (λ ≥ 0,85–0,93 et loi jusqu'à 0,4–1 Mpc). Avec un stock augmenté (×1,2–3,3, 1254), la construction de la note tient-elle encore (pression, R₅₀, stabilité radiale, dipôle) ?
4. **Stabiliser le dipôle [D, N, I].** Explorer, sans les imposer : (a) un coût transverse d'alignement de θ (que la note n'ajoute pas exprès) ; (b) le couplage aux baryons (la paroi peut-elle être ancrée à la galaxie par un terme local qui ne casse ni la loi ni le principe d'équivalence ?) ; (c) l'horloge ; (d) la rotation orbitale réelle (L_orb ≠ 0). Pour chacun : peut-il rendre 𝓡 ≥ 0 sans casser le reste ? Chiffrer.
5. **État non linéaire du dipôle [N, Ca].** Si l'instabilité demeure : où s'arrête-t-elle ? Le domaine glisse-t-il entièrement hors de la galaxie, ou se décale-t-il d'une quantité finie ? Conséquences observables (lentilles, satellites, la loi à 5–180 kpc reste-t-elle intacte puisque les couches déplacées ne contiennent pas de charge ?).
6. **Synthèse franche.** Ce que la note établit, ce qui est posé (θ, η, h, ζ, a, stock), ce qui casse ; propositions pour la v27 (à soumettre à l'auteur) ; étape suivante.

## Critères
Statuts [D]/[N]/[C]/[Ca]/[I]/[O]/[P]/[A] et [note] ; chiffres recontrôlés numériquement ; références vérifiées en ligne (boules Q : Coleman 1985 ; Friedberg–Lee–Sirlin 1976) sinon « de mémoire, non vérifié ». Ne rien forcer.

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité : le rapport de V tient lieu d'analyse, relu par E.
