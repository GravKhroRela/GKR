# Study 850d (complement, outside the protocol, declared) -- E. Decomposition and power variants of the F2 spring.
import io, contextlib, numpy as np
exec(open('e_850d.py').read().split("print(f'W0p =")[0])
lam = lambda u: u * u * (3 - 2 * u)
def Uu_p(u, M200, r, f, p):
    dU, c0, rs2, spring, G0, y = bilan(M200, r, f, 'F2'); l = lam(u)
    gain = Apol * (G2L(l * y) / l if l > 1e-12 else 0.0)
    return 16 * W0p * u * u * (1 - u) ** 2 + gain + (2 - f) * rs2 * l * l + spring * (1 - l) ** p + W0p * l
print('Decomposition at radius 0.1 / 0.3 / 0.6 R_sp (f = 0) : selection (2 rho_c s2) / spring / gain / W0p')
for l in (10, 11, 12, 13):
    M2 = 10 ** l * MS; R2, rho, Mr, Rs = halo(M2); out = []
    for x in (0.1, 0.3, 0.6):
        dU, c0, rs2, spring, G0, y = bilan(M2, x * Rs, 0.0, 'F2')
        out.append(f'{x}: sel {2*fc*rs2:.1e} ress {spring:.1e} gain {G0:.1e}')
    print(f'  1e{l} : ' + ' | '.join(out) + f' | W0p {W0p:.1e}')
print('\nLock alone (F2 without the W0p cost) : volume of r in [0.02;1] R_sp where U(1) < U(0)')
for l in (10, 11, 12, 13):
    M2 = 10 ** l * MS; R2, rho, Mr, Rs = halo(M2); rr = np.geomspace(0.02 * Rs, Rs, 200); w = rr ** 3
    s = np.array([(bilan(M2, r, 0.0, 'F2')[0] - W0p) < 0 for r in rr]); print(f'  1e{l} : {(w*s).sum()/w.sum():.1%}')
print('\nIntermediate state as a function of the power p of the F2 spring, (1 - lambda)^p (f = 0) : u_min')
us = np.linspace(0, 1, 401)
for p in (1, 2, 3):
    row = []
    for l in (10, 12, 13):
        M2 = 10 ** l * MS; R2, rho, Mr, Rs = halo(M2)
        for x in (0.03, 0.1, 0.3):
            U = np.array([Uu_p(u, M2, x * Rs, 0.0, p) for u in us]); row.append(f'1e{l}@{x}:{us[int(np.argmin(U))]:.2f}')
    print(f'  p = {p} : ' + '  '.join(row))
