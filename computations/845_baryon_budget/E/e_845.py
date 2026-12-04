# Study 845 part A -- E. python3 -I -B e_845.py > e_845_output.txt
import io, contextlib, numpy as np
from scipy.integrate import solve_ivp
s = open('computations/842_baryons_small_halos/E/e_842.py').read().split("print('eps(M) at z=0 :')")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(s)
def Mb_ret(M200, z, fr, pente=0.0):
    f = min(fr * (M200 / (1e12 * MS)) ** pente, 1.0)
    base = 1.3 * mstar_of(M200)
    return max(base, f * FB * M200) if M200 >= Mc(z) else base
def run2(fr, pente=0.0):
    EB = {}
    for z in ZZ:
        lM = np.arange(8.0, np.log10(MD[z] / MS) + 1e-9, 0.1); e, w = [], []
        for l in lM:
            M2 = 10 ** l * MS; Mb = Mb_ret(M2, z, fr, pente)
            try: R = Rsp(M2, min(z, 2.0), 1.5)
            except ValueError: R = 1.5 * R200of(M2)
            e.append(glaw(G * Mb / R ** 2) * R ** 2 / G / (Mb + MNFW(R, M2)) - 1); w.append(nST(M2, z) * MNFW(R, M2))
        EB[z] = np.trapezoid(np.array(w) * np.array(e), lM * np.log(10)) / (OMM * RHOC)
    zs = np.array(sorted(EB)); es = np.array([EB[z] for z in zs])
    def cr(mu):
        def f(la, y):
            a = np.exp(la); E2 = OMM * a ** -3 + OML; Om = OMM * a ** -3 / E2
            return [y[1], -(2 - 1.5 * Om) * y[1] + 1.5 * Om * mu(1 / a - 1) * y[0]]
        return solve_ivp(f, [np.log(1e-3), 0], [1e-3, 1e-3], dense_output=True, rtol=1e-9, atol=1e-14, max_step=0.01)
    s0 = cr(lambda z: 1.0); s1 = cr(lambda z: 1 + float(np.interp(z, zs, es)) if z <= 10 else 1.0)
    r8 = s1.sol(0)[0] / s0.sol(0)[0]; f3 = s1.sol(np.log(1/1.3))[1] / s0.sol(np.log(1/1.3))[1]; f5 = s1.sol(np.log(1/1.5))[1] / s0.sol(np.log(1/1.5))[1]
    ok = max(abs(r8 - 1), abs(f3 - 1), abs(f5 - 1)) <= 0.10
    return r8, f3, f5, ok, EB[0]
print('constant f_ret :')
for fr in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.7, 1.0):
    r8, f3, f5, ok, e0 = run2(fr); print(f'  f_ret = {fr:4.2f} : eps0 {e0:+.3f} ; sigma8 {r8:.3f} ; fsigma8 {f3:.3f} / {f5:.3f} -> {"OK" if ok else "non"}')
print('f_ret(M) = f12 (M/1e12)^0,3 :')
for fr in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0):
    r8, f3, f5, ok, e0 = run2(fr, 0.3); print(f'  f12 = {fr:4.2f} : eps0 {e0:+.3f} ; sigma8 {r8:.3f} ; fsigma8 {f3:.3f} / {f5:.3f} -> {"OK" if ok else "non"}')
