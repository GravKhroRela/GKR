# PROTOCOLE 850d — La forme F2 lève-t-elle le verrou ? (écrit avant calcul, 2 déc. 2026)

Étude, sans modification de l'action.

## Bilan de phase (dossier 777, isotherme, vérifié en V à l'époque)
Action actuelle (F0) :
U(1) − U(0) = (2 − f + 3κ f_c/2) ρ_c σ² − G₀
- (2 − f) ρ_c σ² : coût de sélection par le condensat lié (le verrou) ;
- (3κ f_c/2) ρ_c σ² : coût du ressort multi-flots ;
- G₀ : gain de polarisation, ici A_pol |G_2L(y)| sur le champ souple.

Forme F2 : le ressort passe dans la phase figée et la phase souple coûte W_0,p :
U(1) − U(0) = (2 − f − 3κ f_c/2) ρ_c σ² − G₀ + W_0,p dans la région multi-flux (r < R_sp) ;
U(1) − U(0) = (2 − f) ρ_c σ_inf² − G₀ + W_0,p au-delà, avec σ_inf ≈ 0, flux unique.

f ∈ [0 ; 1] est mal défini dans la note 777 : on prend les deux bornes, et f = 0 est le cas le plus défavorable. κ = 10, f_c = 0,84 (niveau ΛCDM).

## Tests (critères fixés avant calcul)
- **T1 (verrou).** Pour M200 = 1e10, 1e11, 1e12 et 1e13 M☉ (NFW de Dutton–Macciò, σ isotherme σ² = GM(<r)/2r ; V : Jeans exact), on calcule la fraction du volume r ∈ [0,02 ; 1] R_sp où U(1) < U(0).
  - **VERROU-LEVÉ** si cette fraction est ≥ 90 % pour les quatre masses, f = 0 compris.
  - **PARTIEL** si elle l'est pour au moins deux masses.
  - **NON** sinon.
- **T2 (naissance).** Spinodale de F2 en u = 0 : courbure U''(0) = 32 W_0,p − 3 A_pol y² − 18·(3κ f_c/2) ρ_c σ². Naissance possible là où elle est négative. Fraction de r ∈ [0,02 ; 1] R_sp où c'est le cas.
- **T3 (état intermédiaire, alerte 777).** Profil U(u) sur u ∈ [0 ; 1], avec les interpolations du traité :
  - gain A_pol G_2L(λy)/λ ;
  - sélection (2 − f) ρσ² λ² ;
  - ressort F2 15 f_c ρσ² (1 − λ)³ ;
  - coût W_0,p λ ;
  - barrière 16 W_0,p u²(1 − u)².

  On recherche un minimum intérieur en cinq rayons par masse.
- **Information.** Même bilan pour l'action actuelle F0 (témoin : le verrou doit apparaître).

V : Jeans exact au lieu de l'isotherme ; forme alternative de la sélection ΔF = A_pol|G_2L|((x/x*)² − 1) avec x = g_c/g_D (table du traité) ; V ne lit pas E.
