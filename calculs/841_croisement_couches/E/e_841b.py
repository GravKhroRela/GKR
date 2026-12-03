# 841 hors protocole : halos souples seulement au-dessus d'une masse minimale (noyau baryonique capable de nucleer, 831)
import io, contextlib, numpy as np
s = open('e_841.py').read().split('# --- Partie C')[0]
with contextlib.redirect_stdout(io.StringIO()): exec(s)
exec(open('e_841.py').read().split('# --- Partie C')[1].split('EB = {}')[0])
from scipy.integrate import solve_ivp
def run(lmin):
    EB = {}
    for z in (0, 0.5, 1, 2, 3, 5):
        lM = np.arange(lmin, np.log10(Mdeg[z] / MS) + 1e-9, 0.1)
        eps, w = [], []
        for l in lM:
            M200 = 10 ** l * MS; Mb = 1.3 * mstar_of(M200)
            try: R = Rsp(M200, min(z, 2.0), 1.5)
            except ValueError: R = 1.5 * R200of(M200)
            eps.append(glaw(G * Mb / R ** 2) * R ** 2 / G / (Mb + MNFW(R, M200)) - 1); w.append(nST(M200, z) * MNFW(R, M200))
        EB[z] = np.trapezoid(np.array(w) * np.array(eps), lM * np.log(10)) / (OMM * RHOC)
    zs = np.array(sorted(EB)); es = np.array([EB[z] for z in zs])
    def cr(mu):
        def f(la, y):
            a = np.exp(la); E2 = OMM * a ** -3 + OML; Om = OMM * a ** -3 / E2
            return [y[1], -(2 - 1.5 * Om) * y[1] + 1.5 * Om * mu(1 / a - 1) * y[0]]
        return solve_ivp(f, [np.log(1e-3), 0], [1e-3, 1e-3], dense_output=True, rtol=1e-9, atol=1e-14, max_step=0.01)
    s0 = cr(lambda z: 1.0); s1 = cr(lambda z: 1 + float(np.interp(z, zs, es)) if z <= 5 else 1.0)
    print(f'M_min = 1e{lmin} : eps_barre(z=0;0,5;1;2) = ' + ' '.join(f'{EB[z]:+.3f}' for z in (0, 0.5, 1, 2)) +
          f' ; sigma8 {s1.sol(0)[0]/s0.sol(0)[0]:.3f} ; fsigma8(0,3) {s1.sol(np.log(1/1.3))[1]/s0.sol(np.log(1/1.3))[1]:.3f} ; (0,5) {s1.sol(np.log(1/1.5))[1]/s0.sol(np.log(1/1.5))[1]:.3f}')
for lmin in (9.0, 9.5, 10.0, 10.5, 11.0):
    run(lmin)
