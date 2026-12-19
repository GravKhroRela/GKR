# 1226 — PROTOCOLE : les phonons de la GKR. Aller au bout de l'analogie supraconductrice

Écrit le 19 décembre 2026, avant tout calcul. **Décision de l'auteur** : « notre problème c'est que nous n'avons pas le courage de nos opinions […] Nous devons […] aller au bout de notre analogie et introduire l'équivalent des phonons ; c'est ce qui nous manque pour boucler notre modèle. » C'est un dossier de **construction** (changement d'architecture décidé par l'auteur), suivi d'un test d'arrêt. **Analytique d'abord.**

## Ce que l'analogie impose (dictionnaire de départ, à vérifier)
- **Côté BCS.** Des fermions se repoussent (Coulomb, pseudo-potentiel μ*). L'échange retardé de phonons, dans une fenêtre de largeur ω_D, crée une attraction −g. Si g > μ*, l'appariement a lieu : en champ moyen, chaque pseudo-spin sent un champ de paires Δ = g⟨Σ A e^{iθ}⟩, **linéaire en l'amplitude de paire**, avec une phase θ (U(1) brisée).
- **Côté GKR (dossiers 1222–1225).**
  - λ = sin²(πu/2) est le facteur v² (pseudo-spin d'Anderson) ; K_u est la métrique naturelle de λ.
  - L'énergie de sélection contient déjà le terme de paires +A²q²/8πG, **répulsif** (1224, confirmé par 1225 : c'est la signature d'un soutien par activité). Candidat naturel pour l'analogue de la répulsion de Coulomb.
  - Théorème des pôles (1223, 1224) : sans degré de liberté nouveau, aucun terme linéaire en A n'est possible ; il faut un azimut physique (une phase) et un champ transverse. En BCS, ce degré de liberté est exactement la phase de Δ, et la source du champ transverse est l'attraction phononique.
- **Le réseau existe déjà.** Les rotors ont un pas d (κ_ℓ d² = πℓ_P²), des liens, une cohésion κ. L'article donne pour la charge polarisée ω² = ω₀² + c_s²k² + (ħk²/2m)², avec ω₀² = 4πGρ𝒱″ (oscillation propre due aux rotors) et c_s² = 4πGκρ (son de cohésion). La question ouverte « Rotors dynamiques » demande une inertie des liens portée par la même déformation que la cohésion, une action d'énergie positive et le couplage au condensat, à la métrique et à l'horloge.

## Questions
- **Q1 (D) — identifier le phonon.** Quel mode collectif joue le rôle du phonon : vibration du réseau des rotors (liens), oscillation propre ω₀, son de cohésion c_s, mode d'horloge, autre ? Écrire son lagrangien minimal à partir de ce que l'article fixe déjà (inertie des liens, cohésion, énergie positive, vitesse ≤ c). Dire ce qui est dérivé et ce qui doit être posé.
- **Q2 (D) — couplage et signe.** Écrire le couplage du phonon à l'amplitude de paire (ou au pseudo-spin), de la forme la plus simple compatible avec les symétries (redondance u → −u par étiquette, U(1) de la charge, principe d'équivalence). Intégrer le phonon (second ordre, échange retardé) : l'interaction induite est-elle attractive dans le canal de paires ? Ordre de grandeur de g, portée, fenêtre de retard (analogue de ω_D).
- **Q3 (D, Ca) — test d'arrêt.** Comparer g à la répulsion +q²/8πG (analogue de μ ; tenir compte d'un éventuel analogue de la réduction de Morel–Anderson par le retard). L'attraction peut-elle l'emporter, au moins dans la paroi et au bord des halos (q petit), sans réglage fin ? Si l'attraction est impossible ou toujours dominée : verdict NON pour cette architecture, et dire pourquoi.
- **Q4 (D, Ca) — si oui.** Écrire l'équation du gap (champ moyen) et la nouvelle énergie de sélection avec la phase ; le théorème des pôles est-il levé (terme linéaire en A en champ moyen) ? Effet sur :
  - la paroi : pression, comparée au déficit (≥ 1,6 Π₀ en paroi large, 13–17 Π₀ à R_h ≈ 230–300 kpc, 55–76 Π₀ en paroi mince, Voie lactée) ;
  - la sélection : naissance, coexistence, retour ; tri des naines (V_∞ ; Draco, Sculptor, Aquarius, CVnIdwA non polarisées, 97 % de SPARC polarisées) ; frontière des groupes (1,2e13 M☉) ;
  - le fond cosmique (pas de polarisation spontanée) ;
  - la loi intérieure et le postulat U″_pol(0) = 4πG_N.
- **Q5 (contrôles).**
  - Principe d'équivalence : une force d'échange interne à la charge ne doit pas changer sa chute dans un champ extérieur ;
  - causalité (aucune vitesse > c) et énergie positive ;
  - Lyman-α et toute échelle nouvelle ;
  - stabilité (modes de Higgs et de Goldstone de la phase ; un mode de Goldstone non amorti serait-il observable ?) ;
  - cohérence avec 1188 (constituants ~meV exclus, paires serrées côté BEC) et 1222 (e* = 1).
- **Q6 (prédictions).** Signatures nouvelles chiffrées, s'il y en a.
- **Pépites.** Relever toute relation exacte ou structurelle inattendue, avec son statut, sans l'enjoliver.

## Critères (fixés maintenant)
- C1 : un phonon est identifié dans la structure existante, avec son lagrangien et ce qui est posé (OUI/PARTIEL/NON).
- C2 : l'échange du phonon donne une attraction de paire qui peut dominer la répulsion +q²/8πG sans réglage fin (OUI/NON).
- C3 : le terme linéaire en A apparaît en champ moyen et tient la paroi au-delà de r_ex (OUI/NON).
- C4 : contrôles de Q4–Q5 satisfaits, en particulier le tri des naines et le principe d'équivalence (OUI/NON).
- Verdict favorable seulement si C2, C3 et C4 sont OUI. L'action n'est pas modifiée sans l'accord de l'auteur ; le résultat, s'il est favorable, irait dans une v28.

## V
Agent indépendant, code propre, ne lit jamais E/. Pas d'E séparé (temps limité) : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
