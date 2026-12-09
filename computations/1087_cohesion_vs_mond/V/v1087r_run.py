# v1087r_run.py -- V robustness: per-galaxy fits with D, i, Yd free (Gaussian priors on D, i; log-normal 0.1 dex on Yd)
# Scaling at fixed angular data: r ∝ fD = D/D0, g_b invariant, V_bar^2 ∝ fD, operator L ∝ 1/fD^2
#   => solve on original grid with kappa_eff = kappa/fD^2, then V_mod^2 = fD * v2(kappa_eff, Yd).
# V_obs, errV ∝ s = sin(i0)/sin(i)  =>  chi2 = sum((V - sqrt(fD v2)/s)/eV)^2.
import json, os, time
import numpy as np
from scipy.optimize import minimize, minimize_scalar
exec(open('/home/claude/gkr/dossier_1087/V/v1087_core.py').read())

KGRID = [0, 0.1, 0.3, 1, 3, 10, 30]
OUT = '/home/claude/gkr/dossier_1087/V/v1087r_fits.json'
YLIM = 0.7   # bounds on log10(Yd/0.5), as in v1087
ULIM = 4.0   # bounds on (D-D0)/eD in sigma

RES_OK = 1e-6   # max relative residual accepted as converged

class GalR(Galaxy):
    def solve(self, kappa, Yd, tol=1e-12, maxit=40):
        """Robust solve: warm-started Newton; if not converged, continuation in kappa from 1e-3 kpc^2 (factor 3 steps)."""
        if kappa == 0:
            return Galaxy.solve(self, 0, Yd)
        if self.q is not None:
            p = Galaxy.solve(self, kappa, Yd, tol, maxit)
            if self.last_res < RES_OK:
                return p
        self.q = None
        nst = max(int(np.ceil(np.log(kappa / 1e-3) / np.log(3.0))), 0)
        ladder = [kappa / 3.0 ** j for j in range(nst, 0, -1)] + [kappa]
        for kk in ladder:
            p = Galaxy.solve(self, kk, Yd, tol, 200)
        self.ncont = getattr(self, 'ncont', 0) + 1
        if self.last_res > RES_OK:
            self.nbad = getattr(self, 'nbad', 0) + 1
            self.worst = max(getattr(self, 'worst', 0.0), float(self.last_res))
        return p

    def setup_priors(self):
        d = self.g
        self.D0, self.eD = d['D'], d['e_D']
        self.i0 = np.radians(d['Inc']); self.ei = np.radians(max(d['e_Inc'], 1.0))
        self.ilo = max(self.i0 - 5 * self.ei, np.radians(5.0))
        self.ihi = min(self.i0 + 5 * self.ei, np.radians(90.0))
        self.ulo = max(-ULIM, (0.1 * self.D0 - self.D0) / self.eD)

    def vm_base(self, keff, Yd):
        v2, _ = self.vmod2(keff, Yd)
        return np.sqrt(np.maximum(v2, 0))

    def chi2_full(self, kappa, uD, uY, ret=False):
        fD = (self.D0 + uD * self.eD) / self.D0
        Yd = 0.5 * 10 ** (0.1 * uY)
        try:
            vm = np.sqrt(fD) * self.vm_base(kappa / fD ** 2, Yd)
        except Exception:
            self.nfail = getattr(self, 'nfail', 0) + 1
            self.q = None
            return 1e30
        sin0 = np.sin(self.i0)
        def ci(i):
            s = sin0 / np.sin(i)
            return np.sum(((self.V - vm / s) / self.eV) ** 2) + ((i - self.i0) / self.ei) ** 2
        # inner 1D over inclination (cheap): coarse grid + bounded refinement
        ig = np.linspace(self.ilo, self.ihi, 81)
        cg = [ci(x) for x in ig]
        j = int(np.argmin(cg))
        a, b = ig[max(j - 1, 0)], ig[min(j + 1, 80)]
        r = minimize_scalar(ci, bounds=(a, b), method='bounded', options={'xatol': 1e-7})
        ib, cb = (r.x, r.fun) if r.fun < cg[j] else (ig[j], cg[j])
        c = cb + uD ** 2 + uY ** 2
        if ret:
            return c, dict(D=fD * self.D0, i=float(np.degrees(ib)), Yd=Yd, chi2_data=float(cb - ((ib - self.i0) / self.ei) ** 2))
        return c

    def fit_full(self, kappa, starts):
        best = None
        for x0 in starts:
            self.q = None
            r = minimize(lambda x: self.chi2_full(kappa, x[0], x[1]), x0, method='Nelder-Mead',
                         bounds=[(self.ulo, ULIM), (-YLIM / 0.1, YLIM / 0.1)],
                         options={'xatol': 1e-3, 'fatol': 1e-4, 'maxfev': 400})
            if best is None or r.fun < best.fun:
                best = r
        self.q = None
        c, par = self.chi2_full(kappa, best.x[0], best.x[1], ret=True)
        return float(c), par, best.x

def fit_fixed(G_, kappa):
    """D and i fixed at SPARC values, Yd free (same prior), with the robust solver (redo of v1087 baseline)."""
    G_.q = None
    def f(uY):
        Yd = 0.5 * 10 ** (0.1 * uY)
        try:
            vm = G_.vm_base(kappa, Yd)
        except Exception:
            G_.nfail = getattr(G_, 'nfail', 0) + 1; G_.q = None
            return 1e30
        return np.sum(((G_.V - vm) / G_.eV) ** 2) + uY ** 2
    r = minimize_scalar(f, bounds=(-YLIM / 0.1, YLIM / 0.1), method='bounded', options={'xatol': 1e-4})
    return float(r.fun)

def work(gd):
    t = time.time()
    G_ = GalR(gd); G_.setup_priors()
    res = {'name': gd['name'], 'cls': gd['cls'], 'Mb': gd['Mb'], 'SBeff': gd['SBeff'], 'SBdisk': gd['SBdisk'],
           'n': int(len(G_.r)), 'chi2': {}, 'par': {}}
    prev = None; X = {}
    for k in KGRID:                      # forward sweep: prior centre + previous kappa's optimum
        starts = [np.array([0.0, 0.0])]
        if prev is not None: starts.append(prev)
        c, par, x = G_.fit_full(k, starts)
        res['chi2'][str(k)] = c; res['par'][str(k)] = par
        prev = x; X[k] = x
    for j in range(len(KGRID) - 2, 0, -1):   # backward sweep: start from next-higher kappa's optimum
        k = KGRID[j]
        c, par, x = G_.fit_full(k, [X[KGRID[j + 1]]])
        if c < res['chi2'][str(k)] - 1e-6:
            res['chi2'][str(k)] = c; res['par'][str(k)] = par; X[k] = x
    res['chi2_fixed'] = {str(k): fit_fixed(G_, k) for k in KGRID}
    res['nfail'] = int(getattr(G_, 'nfail', 0))
    res['ncont'] = int(getattr(G_, 'ncont', 0)); res['nbad'] = int(getattr(G_, 'nbad', 0))
    res['worst_res'] = float(getattr(G_, 'worst', 0.0))
    res['time'] = time.time() - t
    return res
