"""Q5: global amplitude of the medium vs spectrum of gaps. Low-acceleration exponent after
cancelling the linear term (eps chosen so that the total linear coefficient vanishes)."""
import numpy as np
from rotors import make_spectrum, law, logslope

z = np.concatenate([[0], np.geomspace(1e-8, 0.05, 1200)])
aa = 6 * z[1:]
pts = [1e-6, 1e-5, 1e-3, 1e-2]  # below ~1e-6 the quadrature floor on F''(0) (~1e-8) shows up


def run(label, dF):
    f = dF(1e-9) / 1e-9
    eps = -2 * f / (1 + f)
    g, _ = law(z, dF, eps)
    s = logslope(z[1:], g[1:])
    # effective a0 in deep regime: g = a^2/a0_eff
    a0eff = np.interp(1e-6, aa, aa**2 / g[1:])
    print(f"{label:38s} F''(0)={f:+.4f} eps_needed={eps:+.4f}  slopes " +
          ", ".join(f"{p:.0e}:{np.interp(p,aa,s):.3f}" for p in pts) + f"  a0_eff(a=1e-6)={a0eff:.4f}")


print("--- (A) global amplitude lambda of the rotor medium (rho -> lambda rho) ---")
for lam in [0.5, 0.9, 1.0, 1.1, 1.5]:
    run(f"lambda={lam} (pred a0_eff=(2-l)^3/l={(2-lam)**3/lam:.4f})", make_spectrum(amp=lam))
print("--- (B) gap in the spectrum (states Delta < Delta_g removed) ---")
for gap in [1e-4, 1e-3, 1e-2]:
    run(f"gap Delta_g={gap} (a~6 Delta_g={6*gap:.0e})", make_spectrum(gap=gap))
print("--- (C) low-Delta exponent rho ~ Delta^s (marginal normalisation kept) ---")
for s in [0.8, 1.0, 1.2]:
    run(f"s={s} (pred slope 1/(1+s)={1/(1+s):.3f})", make_spectrum(s=s))
print("--- (D) thermal smearing T (spectrum effectively modified below T) ---")
for T in [1e-4, 1e-3]:
    run(f"T={T} (a~6T={6*T:.0e})", make_spectrum(T=T))
