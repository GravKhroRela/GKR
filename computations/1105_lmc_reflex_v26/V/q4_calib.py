# Calibration: run the same crude stripping/weighting model on a LCDM-like LMC of 1.4e11 Msun
# so that reflex(X) = (21-25 km/s) * M_eff(X)/M_eff(ref) is internally consistent.
import numpy as np, runpy, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path('/home/claude/gkr/dossier_1105/V/q1_retention.py')
orbit, rt_solve, tidal_den, G = ns['orbit'], ns['rt_solve'], ns['tidal_den'], ns['G']
Mb, gb, Mlaw, rest_pol, rest_np = ns['Mb_LMC'], ns['gb_LMC'], ns['Mtot_LMC'], ns['rest_pol'], ns['rest_nonpol']
Mtot_ref = 1.4e11
def hern(a):  # total (baryons inside) Hernquist of total mass 1.4e11
    return (lambda r: Mtot_ref*r**2/(r+a)**2)
def nfw(c=10., rho_c=136.):
    R200 = (3*Mtot_ref/(4*np.pi*200*rho_c))**(1/3); rs = R200/c
    mu = lambda x: np.log(1+x) - x/(1+x)
    return (lambda r: Mtot_ref*min(mu(r/rs)/mu(c), 1.0 + 0*r))
models = {"Hernquist a=20": hern(20.), "Hernquist a=10": hern(10.), "NFW c=10": nfw()}
def meff(Mfun, rest, M200=1.0e12, W=1500., delay=(0., 300.)):
    sol, Menc, dens = orbit(M200)
    t = sol.t[::-1]; X = sol.y[:3].T[::-1]; V = sol.y[3:].T[::-1]
    D = np.linalg.norm(X, axis=1); L = np.linalg.norm(np.cross(X, V), axis=1)
    rt = np.array([rt_solve(tidal_den(D[k], L[k], Menc, dens), rest) for k in range(len(t))])
    M = np.minimum.accumulate(np.array([Mfun(r) for r in rt])); w = 1/D**2
    s = t >= -W; dt = np.gradient(t[s]); out = []
    for dl in delay:
        Md = np.interp(t[s]-dl, t, M); out.append(np.sum(Md*w[s]*dt)/np.sum(w[s]*dt))
    return out
for M200 in [1.0e12, 1.3e12]:
    print(f"--- MW M200={M200:.1e}")
    refs = {}
    for k, Mf in models.items():
        rest = lambda r, Mf=Mf: G*float(Mf(r))/r**2
        refs[k] = meff(Mf, rest, M200)
        print(f"ref {k:15s}: M_eff = {refs[k][0]:.2e} (instant) {refs[k][1]:.2e} (300 Myr delay)")
    lo = min(v[0] for v in refs.values()); hi = max(v[1] for v in refs.values())
    for lab, Mf, rest in [("polarised (baryons only)", lambda r: float(np.ravel(Mlaw(r))[0]), rest_pol),
                          ("non-pol from entry, law charge", lambda r: float(np.ravel(Mlaw(r))[0]), rest_np)]:
        e = meff(Mf, rest, M200)
        # same stripping prescription compared with same prescription
        r_inst = [e[0]/v[0] for v in refs.values()]; r_del = [e[1]/v[1] for v in refs.values()]
        rr = r_inst + r_del
        print(f"{lab:32s}: M_eff={e[0]:.2e}/{e[1]:.2e}  ratio to ref = {min(rr):.2f}-{max(rr):.2f} -> reflex {21*min(rr):.1f}-{25*max(rr):.1f} km/s")
