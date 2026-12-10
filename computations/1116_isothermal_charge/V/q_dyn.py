"""Weakly agitated charge: Chandrasekhar factor and order-of-magnitude bar-saturation criterion."""
import numpy as np
from scipy.special import erf
print("Chandrasekhar velocity factor C(X)=erf X - 2X/sqrt(pi) exp(-X^2), X = V/(sqrt2 sigma)")
for s in [0.05, 0.12, 0.2, 0.3, 0.5, 0.707, 1.0]:
    X = 1/(np.sqrt(2)*s); print(f"  sigma/V={s:5.3f}: C={erf(X)-2*X/np.sqrt(np.pi)*np.exp(-X*X):.3f}")
print("\nBar: thermal amplitude xi_s = sigma/omega0, omega0 = 2 Omega_p ; island xi_isl ~ r (eps/beta)^(1/3)")
print("torque per resonance ~ cold x min(1, (xi_isl/xi_s)^2) [slow-sweep, df/dJ argument]")
rCR = 6.6
for eps in [0.01, 0.02, 0.03]:
    for beta in [0.5, 1.0, 3.0]:
        isl = (eps/beta)**(1/3)
        row = []
        for r in [1.1, 1.6, 4.3, 5.1]:
            # sigma/V needed for (xi_isl/xi_s)^2 = 1/4.8  -> xi_s = 2.19 xi_isl ; xi_s/r = (sigma/V)(rCR/2r)
            sv = 2.19*isl*2*r/rCR
            red012 = min(1, (isl/(0.12*rCR/(2*r)))**2)
            row.append(f"r={r}: s/V(F->1)={sv:.2f}, red@0.12={red012:.2f}")
        print(f"  eps={eps} beta={beta}: xi_isl/r={isl:.2f} | " + " | ".join(row))
