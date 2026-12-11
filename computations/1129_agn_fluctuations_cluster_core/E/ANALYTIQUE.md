# 1129 — E : analyse

## 1. Énergie nécessaire (amas de 1e15 M☉)
- Charge figée NFW : au centre, q0 ≈ 2,5 a0, donc M_c(<15 kpc) ≈ q0 r²/G ≈ 4,6e11 M☉.
- Passer d'une cuspide à un cœur de ~15 kpc à masse égale coûte ΔE ~ 0,2 G M²/r ≈ 1,2e16 M☉ (km/s)² ≈ 2,4e59 erg, soit ~2,6e4 (km/s)² par unité de masse de la charge centrale. Le calcul exact est fait dans e1129.py.
- Énergie mécanique des trous noirs centraux, déduite des cavités X : 1e44–1e46 erg/s sur quelques Gyr, soit 1e61–1e63 erg.
- **C1 : l'énergie disponible dépasse le besoin d'un facteur 40 à 4000.**

## 2. Efficacité du couplage (cycles impulsifs)
- Une expulsion soudaine de ΔM à l'intérieur de r relève le potentiel de δΦ ≈ GΔM/r, sans changer les vitesses. Le retour lent ne rend qu'en partie cette énergie (invariant adiabatique). Le gain net par cycle est du second ordre : Δε ~ ½ δΦ (δΦ/σ²).
- À r = 10 kpc, σ² ≈ (400–600 km/s)² :

  | ΔM (M☉) | δΦ ((km/s)²) | δΦ/σ² | Δε par cycle ((km/s)²) | cycles pour 2,6e4 |
  |---|---|---|---|---|
  | 1e11 | 4,3e4 | 0,1–0,2 | ~3e3 | ~10 |
  | 5e10 | 2,2e4 | 0,05–0,1 | ~8e2 | ~30 |
  | 1e10 | 4,3e3 | 0,01–0,02 | ~30 | ~1000 |

- L'expulsion de 1e11 M☉ hors de ~10 kpc coûte ~½ΔM v_esc² ≈ 4e60 erg par cycle, soit ~1e62 erg pour 20 cycles : c'est dans le haut de la plage des cavités observées.
- **La conclusion dépend de l'efficacité réelle (facteur d'ordre 1 dans Δε) et des masses de gaz.** L'analyse laisse la question ouverte, ce qui justifie le calcul de coquilles prévu au protocole.
