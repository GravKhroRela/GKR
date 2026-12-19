# 1227 — PROTOCOLE : rendre le pseudo-spin dynamique. Phase, effet tunnel et précession des rotors

Écrit le 19 décembre 2026, avant tout calcul. **Décision de l'auteur** : « notre modèle est statique. Nous allons le rendre dynamique et ainsi véritablement boucler l'analogie avec les superfluides et les supraconducteurs. » Dossier de **construction** (changement d'architecture décidé par l'auteur), avec tests d'arrêt. **Analytique d'abord.**

## Point de départ
- 1222–1226 : λ = sin²(πu/2) = v² du pseudo-spin d'Anderson, d'angle polaire θ = πu ; K_u est la métrique de Fubini–Study à azimut figé. La GKR actuelle est l'analogue d'un gaz sur réseau de type Ising (classique) : transition du premier ordre, parois de type I, pas de phase, pas de champ transverse.
- Théorème des pôles et redondance (1223, 1224) : sans azimut physique, aucun terme linéaire en A = ½ sin(πu) n'est possible. Un champ transverse **posé** ne pousse une paroi que par sa pente (ΔF = −∫h′|A| dr) et sature vers 0,5 Π₀.
- 1226 : pas d'attraction de paires par phonons (pseudo-spins rangés par position, gravité attractive, miroir de Fröhlich).
- Trois familles où le pseudo-spin a ses trois composantes : BCS (champ de paires auto-cohérent Δ), Ising en champ transverse / ferroélectriques de type KDP (effet tunnel intrinsèque entre deux états, de Gennes), bosons sur réseau (saut → composante XY, Matsubara–Matsuda).
- Réalisation à quatre états de l'article : M = y·Γ + ΔΓ₄, M² = (y² + Δ²)I, H = ½(y² + 2Δ²) + ΔM. Le terme y·Γ anticommute avec Γ₄ : structure d'un spin en champ incliné.
- Remarques d'E (à vérifier ou réfuter) :
  - Pour un spin, la dynamique est du premier ordre (terme de phase géométrique de Berry, ou de Wess–Zumino : L = s(1 − cos θ)φ̇ − H, précession de Landau–Lifshitz). Or 1 − cos θ = 2 sin²(θ/2) = 2λ : **l'activité λ est exactement le coefficient de la phase géométrique**. Une phase qui tourne uniformément (φ̇ = ω) donne un terme −sωλ par rotor, linéaire en λ, comme un potentiel chimique (relation de Josephson : la dérivée temporelle de la phase est le potentiel chimique).
  - Un terme linéaire en λ distingue les deux phases (λ = 0 et λ = 1) et peut donc pousser une paroi, contrairement à un terme en A (1224). Mais s'il existait partout, il polariserait le fond ; il faudrait qu'il n'existe que là où la phase est cohérente, c'est-à-dire dans les domaines. L'étiquette de domaine serait alors la phase du domaine.
  - Le condensat Ψ a déjà sa phase verrouillée sur l'horloge par 𝓛_TΨ. Un verrouillage analogue de la phase du pseudo-spin sur l'horloge fixerait ω (de l'ordre de H ?).
  - L'article contient déjà une inertie de type (K_u/c²)ü (second ordre) ; dire si elle coexiste avec la dynamique de précession ou si elle en est la limite.

## Questions
- **Q1 (D) — les rotors contiennent-ils déjà le pseudo-spin complet ?** Dans la réalisation à quatre états (Cl₄), identifier les états « bloqué » et « libre » et la grandeur qui donne λ (projection sur Γ₄ ? autre ?). Le terme y·Γ est-il un champ transverse (effet tunnel intrinsèque) sur ce pseudo-spin ? Quelle serait l'amplitude Γ_t de l'effet tunnel en fonction de y et Δ, et donc du champ local ? Où l'azimut φ se trouve-t-il dans les quatre états ? Dire ce qui est dérivé et ce qui doit être posé.
- **Q2 (D) — action dynamique minimale.** Écrire une action pour le pseudo-spin complet (θ, φ) d'énergie positive et causale, compatible avec l'action existante (elle doit redonner, à φ figé et en statique, L_u, λ = sin²(πu/2) et K_u), avec :
  - le terme de phase géométrique ;
  - la raideur de φ ;
  - l'effet tunnel Γ_t ;
  - le couplage à l'horloge, au condensat Ψ et à la métrique.
  Préciser les symétries : la redondance u → −u devient-elle une vraie symétrie U(1) ? Quels sont les modes (Goldstone ou précession, Higgs, gap) ?
- **Q3 (D, Ca) — test d'arrêt n° 1 : le fond et la sélection.** Avec l'effet tunnel et/ou une phase qui tourne :
  - le fond cosmique reste-t-il non polarisé, au sens où λ_fond est négligeable et stable ?
  - Que deviennent les seuils (naissance, coexistence, retour), l'ordre de la transition et le triplet 1 : ½ : ¼ ?
  - Que deviennent le tri des naines (V_∞ ; Draco, Sculptor, Aquarius, CVnIdwA non polarisées ; 97 % de SPARC polarisées), la frontière des groupes (1,2e13 M☉) et le postulat U″_pol(0) = 4πG_N ?
  - Si le fond se polarise, ou si le tri des naines casse, sans issue : verdict NON.
- **Q4 (D, Ca) — test d'arrêt n° 2 : la paroi.**
  - Une phase propre au domaine, avec précession ou verrouillée sur l'horloge, ou un effet tunnel qui varie à travers la paroi, donne-t-elle une poussée vers l'extérieur ? Comparer au déficit : ≥ 1,6 Π₀ en paroi large, 13–17 Π₀ à R_h ≈ 230–300 kpc, 55–76 Π₀ en paroi mince (Voie lactée).
  - Une paroi en mouvement de précession (de type Walker) change-t-elle le bilan ?
  - Le terme linéaire en λ issu de la phase s'élimine-t-il du bilan comme la chaleur latente (1216, 1224) ou non ?
- **Q5 (contrôles).**
  - Principe d'équivalence ;
  - causalité (aucune vitesse > c) et énergie positive ;
  - Lyman-α et échelles nouvelles ;
  - mode de Goldstone (amortissement, observabilité) ;
  - satellites (règle d'étiquetage, phase du satellite et phase de l'hôte) ;
  - cohérence avec 1188, 1222 (e* = 1) et 1225 (soutien par activité).
- **Q6 (prédictions).** Signatures nouvelles chiffrées (oscillations, effet Josephson entre domaines, vortex de la phase du vide…).
- **Pépites.** Relever toute relation exacte ou structurelle inattendue, avec son statut, sans l'enjoliver.

## Critères (fixés maintenant)
- C1 : le pseudo-spin complet est identifié dans les rotors (OUI/PARTIEL/NON), avec ce qui est posé.
- C2 : une action dynamique d'énergie positive et causale redonne l'action actuelle à φ figé (OUI/NON).
- C3 : le fond, la sélection et le tri des naines survivent (OUI/NON).
- C4 : la paroi est tenue au-delà de r_ex (OUI/NON).
- C5 : contrôles de Q5 satisfaits (OUI/NON).
- Verdict favorable seulement si C2, C3, C4 et C5 sont OUI. L'action n'est pas modifiée sans l'accord de l'auteur ; un résultat favorable irait dans une v28.

## V
Agent indépendant, code propre, ne lit jamais E/. Pas d'E séparé (temps limité) : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
