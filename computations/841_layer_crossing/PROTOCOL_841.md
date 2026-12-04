# Protocol 841 — Detecting the crossing of the layers: the “rank 3 + degeneracy” rule (study; the action is not modified)

Written on 2 Dec. 2026, before any computation. The criteria do not change afterwards.

## Candidate rule
The condensate is in the soft phase if and only if:
- (R) its flow has crossed its layers along all three axes: velocity dispersion tensor σ_ij of rank 3. The rank is 0 in single-stream flow, 1 in a wall, 2 in a filament and 3 in a halo (ORIGAMI classification of Falck, Neyrinck & Szalay 2012). The outer edge of the rank-3 region around a halo is the last caustic, i.e. the splashback radius;
- (B) it is degenerate: n λ_th³ ≥ ζ(3/2), with m = 3.4 eV (840).

Both thresholds are pure numbers (rank 3; 2.612); the only constant is m.

## Part A — Statements (proof or reference)
A1: rank of σ_ij and number of crossed axes. A2: edge of the rank-3 region = splashback radius. A3: a single-stream flow has σ_ij = 0, hence rank 0 and frozen phase, whatever ρ/σ³. Each statement gets a status (D, I, O).

## Part B — Zones of 832 (points and conventions unchanged)
- SPARC, KiDS r < R_sp: rank 3 by construction; degenerate fraction for m = 3.4 eV.
- KiDS r > R_sp: rank 0, frozen (case of 839).
- Linear universe: rank 0, frozen.
- Lyman-α forest (z = 2 to 5): the mass in haloes (rank 3) is the Sheth–Tormen fraction above M_min = 1e8 M☉ (variant 1e9); the rest (filaments, walls, voids, rank ≤ 2) is frozen. Give this fraction and the fraction of these haloes that is degenerate (halo σ from v_circ(R200)/√2).
- X-COP clusters, groups: non-degenerate fraction.
- **Criterion B**: SPARC degenerate at ≥ 99 %; X-COP non-degenerate at ≥ 95 %; groups non-degenerate at ≥ 80 %.

## Part C — Growth
Soft haloes (rank 3, degenerate) act outwards with M_ph(R_sp) instead of M_ΛCDM(R_sp). Compute ε(M, z) as in 839 (Γ = 1.5) for all degenerate haloes from 1e8 M☉ up to the mass where degeneracy ceases, at z = 0; 0.5; 1; 2; 3; 5. Form ε̄(z) weighted by the mass function and integrate the growth with μ(z) = 1 + ε̄(z).
- **Criterion C**: |σ8(0)/σ8,ΛCDM − 1| ≤ 0.10 and |fσ8/fσ8,ΛCDM − 1| ≤ 0.10 at z = 0.3 and 0.5 (criteria of 837).

## Part D — Dwarf spheroidals (information)
For the 8 dwarfs of 822 (σ, half-light radius), degeneracy for m = 3.4 eV and the law's prediction for σ (isothermal deep-MOND formula, σ⁴ = (4/81) G M a0) compared with the observed σ.

## Verdicts
- **CONSISTENT**: B and C hold. The “rank 3 + degeneracy” rule forms a complete specification, with pure thresholds and the single constant m. The mechanism in the action remains to be built (O).
- **INCONSISTENT**: B or C violated; say which and why.

## Method
E computes (`E/e_841.py`). V redoes everything independently from this protocol and protocols 832, 839 and 840, reusing its own V code, without reading any E/. Python 3 -I -B, numpy/scipy only.
