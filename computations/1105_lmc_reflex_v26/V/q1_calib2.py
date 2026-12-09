# Q1 sensitivity: restoring k*g_b (k=1 generous, k=1/4 from 1101 V), stripping delay 0/300/600 Myr,
# reflex normalised (i) to a rigid 1.4e11 LMC (article convention) and (ii) to a LCDM-like
# reference stripped with the same crude prescription (most generous reading).
import numpy as np, runpy, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path('/home/claude/gkr/dossier_1105/V/q1_retention.py')
orbit, rt_solve, tidal_den, G = ns['orbit'], ns['rt_solve'], ns['tidal_den'], ns['G']
gb, Mlaw = ns['gb_LMC'], ns['Mtot_LMC']
Mref = 1.4e11
def hern(a): return lambda r: Mref*r**2/(r+a)**2
def run(M200, W=1500., delays=(0., 300., 600.)):
    sol, Menc, dens = orbit(M200)
    t = sol.t[::-1]; X = sol.y[:3].T[::-1]; V = sol.y[3:].T[::-1]
    D = np.linalg.norm(X, axis=1); L = np.linalg.norm(np.cross(X, V), axis=1)
    den = np.array([tidal_den(D[k], L[k], Menc, dens) for k in range(len(t))])
    w = 1/D**2; s = t >= -W; dt = np.gradient(t[s])
    def meff(Mfun, rest):
        rt = np.array([rt_solve(d, rest) for d in den])
        M = np.minimum.accumulate(np.array([Mfun(r) for r in rt]))
        return [np.sum(np.interp(t[s]-dl, t, M)*w[s]*dt)/np.sum(w[s]*dt) for dl in delays], rt[-1], M[-1]
    refs = [meff(hern(a), lambda r, a=a: G*hern(a)(r)/r**2)[0] for a in (10., 20.)]
    for k in (1.0, 0.25):
        e, rtn, Mn = meff(lambda r: float(np.ravel(Mlaw(r))[0]), lambda r, k=k: k*gb(r))
        rig = [x/Mref for x in e]
        cal = [e[i]/ref[i] for ref in refs for i in range(len(delays))]
        print(f"M200={M200:.1e} k={k:4.2f}: r_t,now={rtn:4.1f} kpc M_now={Mn:.2e}; M_eff(delay 0/300/600)={e[0]:.2e}/{e[1]:.2e}/{e[2]:.2e}")
        print(f"     reflex vs rigid 1.4e11: {21*min(rig):.1f}-{25*max(rig):.1f} km/s ; vs same-stripped LCDM ref: {21*min(cal):.1f}-{25*max(cal):.1f} km/s")
for M200 in (0.8e12, 1.0e12, 1.3e12): run(M200)
