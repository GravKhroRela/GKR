"""Control: same shell code with the Newtonian energy eps = -1/2 (b+h)^2 (crossings only, no branch kinks)."""
import numpy as np
import q2_shells as S
S.eps = lambda b, h: -0.5 * (np.asarray(b) + np.asarray(h))**2
L = []
for Mc_tot, rsc in [(10.0, 0.7)]:
    r, vr, j, m, kind = S.setup(0, Mc_tot, rsc)
    for dt in [0.008, 0.004, 0.002, 0.001]:
        E0, Es, rf = S.run(dt, 30.0, r, vr, j, m, kind)
        s = 'Newton control Mc=%g rs=%g dt=%.4f  max|E-E0|/|E0| = %.2e' % (Mc_tot, rsc, dt, np.max(np.abs(Es - E0)) / abs(E0))
        print(s); L.append(s)
open('q2_shells_newton_out.txt', 'w').write('\n'.join(L) + '\n')
