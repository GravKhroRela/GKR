# Dossier 1271, E : équilibre global à masse et énergie fixées (modèle local de la note de l'auteur), méthode du tir radial.
# Unités réduites : x = r/r_M, r_M = V_f^2/a0, Q = q/a0, d = 4 pi G r_M rho / a0, t = k_B T/(m V_f^2), énergie en M_b V_f^2.
# (x^2 Q)' = x^2 d ; H' = b - v'(Q) ; H = lam (d_s - d) - t ln z ; cœur : H <= 0, d = d_s - H/lam ; nuage : d = d_s Li_{3/2}(z)/zeta(3/2).
import numpy as np
from scipy.special import zeta as _zeta, gamma as _gamma, factorial as _fact
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

G = 6.67430e-11; h = 6.62607015e-34; c = 2.99792458e8; eV = 1.602176634e-19
kpc = 3.0856775814913673e19; Msun = 1.98847e30; a0 = 1.132e-10
Z32 = float(_zeta(1.5)); Z52 = float(_zeta(2.5)); Z12 = -1.4603545088095868

def _zeta_any(x):
    # zeta(x) pour x réel non entier : x > 1 direct, x < 1 par la réflexion zeta(1-w) = 2 (2 pi)^-w cos(pi w/2) Gamma(w) zeta(w)
    if x > 1: return float(_zeta(x))
    if abs(x - 0.5) < 1e-14: return Z12
    w = 1 - x
    return float(2*(2*np.pi)**(-w)*np.cos(np.pi*w/2)*_gamma(w)*_zeta_any(w))

def _Li(s, y):
    # Li_s(e^{-y}), y >= 0 ; série directe pour y >= 1, développement autour de y = 0 sinon
    if y >= 1.0:
        j = np.arange(1, 80)
        return float(np.sum(np.exp(-j*y)/j**s))
    k = np.arange(0, 40)
    zk = np.array([_zeta_any(s - kk) for kk in k])
    return float(_gamma(1 - s)*y**(s - 1) + np.sum(zk*(-y)**k/_fact(k)))

# Tables de Li_s(e^{-y}), y de 1e-12 à 300
_y = np.concatenate([[0.0], np.logspace(-12, np.log10(300.0), 2500)])
_L32 = np.array([Z32] + [_Li(1.5, yy) for yy in _y[1:]])
_L52 = np.array([Z52] + [_Li(2.5, yy) for yy in _y[1:]])
_ly = np.log(_y[1:])

def Li32(y):
    return np.interp(np.log(max(y, 1e-12)), _ly, _L32[1:]) if y > 0 else Z32
def Li52(y):
    return np.interp(np.log(max(y, 1e-12)), _ly, _L52[1:]) if y > 0 else Z52

def v(Q):
    s = np.sqrt(1.0 - Q)
    return (1 - s)**3 * (5.0/3.0 + s)
def vp(Q):
    return 2*Q*((1 - Q)**-0.5 - 1)
def Finv(b):
    if b <= 0: return 0.0
    return brentq(lambda Q: vp(Q) - b, 0.0, 1 - 1e-15, xtol=1e-16, rtol=1e-14)

class Galaxie:
    def __init__(self, Vf_kms, m_eV, R_kpc, a_kpc=5.0, kappa_kpc2=0.1):
        self.Vf = Vf_kms*1e3; self.m = m_eV*eV/c**2
        self.rM = self.Vf**2/a0/kpc                      # kpc
        self.Mb = self.Vf**4/(G*a0)/Msun                 # Msun
        self.alpha = a_kpc/self.rM; self.L = R_kpc/self.rM; self.lam = kappa_kpc2/self.rM**2
        self.Cds = 4*np.pi*G*(self.rM*kpc)/a0 * Z32*self.m**4*(2*np.pi)**1.5*self.Vf**3/h**3
        self.R_kpc = R_kpc
    def b(self, x):
        return x/(x*x + self.alpha**2)**1.5
    def M_alg(self):                                     # en unités M_b
        return self.L**2*Finv(self.b(self.L))
    # --- inversion H -> (d, y) dans le nuage, pour une température donnée
    def _prep(self, t):
        self.t = t; self.ds = self.Cds*t**1.5
        Phi = self.lam*self.ds*(1 - _L32[1:]/Z32) + t*_y[1:]
        self._lPhi = np.log(Phi);
    def dens(self, H):
        if H <= 0:
            return self.ds - H/self.lam, 0.0
        y = np.exp(np.interp(np.log(H), self._lPhi, _ly)) if H > np.exp(self._lPhi[0]) else 0.0
        return self.ds*Li32(y)/Z32, y
    def rhs(self, x, S):
        Y, H, E, Mc = S
        Q = Y/(x*x)
        if Q >= 0.999999: Q = 0.999999
        d, y = self.dens(H)
        bx = self.b(x)
        therm = 1.5*self.t*self.ds*(Li52(y) if y > 0 else Z52)/Z32
        e = x*x*(v(Q) - bx*Q + 0.5*self.lam*d*d + therm)
        return [x*x*d, bx - vp(Q), e, x*x*max(d - self.ds, 0.0)]
    def tir(self, H0, dense=False):
        x0 = 1e-7*self.L
        d0, _ = self.dens(H0)
        S0 = [d0*x0**3/3, H0, 0.0, 0.0]
        def cap(x, S): return S[0]/(x*x) - 0.999
        cap.terminal = True
        sol = solve_ivp(self.rhs, (x0, self.L), S0, method='LSODA', rtol=1e-9, atol=1e-14,
                        events=cap, dense_output=dense)
        return sol
    def flux(self, H0):
        s = self.tir(H0)
        if s.status == 1: return np.inf
        return s.y[0, -1]
    def resoudre_T(self, t, M):
        """Profil à température t et masse M (unités M_b) : H0 par tir."""
        self._prep(t)
        f = lambda H0: (self.flux(H0) - M)
        lo, hi = -1.0, 1.0
        while f(lo) < 0: lo *= 4
        while f(hi) > 0: hi *= 4
        H0 = brentq(f, lo, hi, xtol=1e-15, rtol=1e-13, maxiter=300)
        s = self.tir(H0, dense=True)
        return H0, s
    def etat(self, t, M):
        H0, s = self.resoudre_T(t, M)
        Y, H, E, Mc = s.y[:, -1]
        # rayon du front (H = 0)
        xs = s.t; Hs = s.y[1]
        rf = 0.0
        if Hs[0] < 0:
            k = np.argmax(Hs >= 0)
            rf = (np.interp(0.0, [Hs[k-1], Hs[k]], [xs[k-1], xs[k]]) if k > 0 else self.L)*self.rM
        return dict(t=t, H0=H0, E=E, Mc_frac=Mc/M, rf_kpc=rf, M=Y, sol=s)
    def Vc(self, s, r_kpc):
        x = np.atleast_1d(r_kpc)/self.rM
        Y = s.sol(x)[0]
        return self.Vf/1e3*np.sqrt(x*self.b(x) + Y/x)
    def Vloi(self, r_kpc):
        x = np.atleast_1d(r_kpc)/self.rM
        return np.array([self.Vf/1e3*np.sqrt(xx*(self.b(xx) + Finv(self.b(xx)))) for xx in x])

# ---------------------------------------------------------------------------------------------------------
# Le tir depuis le centre est instable (mode croissant de longueur ~ sqrt(lam/v'') << L) : on résout le
# problème aux limites par collocation (scipy solve_bvp), comme la seconde méthode de la note.
from scipy.integrate import solve_bvp, quad

def _Li32v(y):
    y = np.asarray(y, float); out = np.full(y.shape, Z32)
    m = y > 0
    out[m] = np.interp(np.log(np.maximum(y[m], 1e-12)), _ly, _L32[1:])
    return out
def _Li52v(y):
    y = np.asarray(y, float); out = np.full(y.shape, Z52)
    m = y > 0
    out[m] = np.interp(np.log(np.maximum(y[m], 1e-12)), _ly, _L52[1:])
    return out
def vpv(Q):
    Q = np.minimum(np.maximum(Q, 0.0), 0.999999)
    return 2*Q*((1 - Q)**-0.5 - 1)
def vv(Q):
    Q = np.minimum(np.maximum(Q, 0.0), 0.999999); s = np.sqrt(1 - Q)
    return (1 - s)**3*(5.0/3.0 + s)

def _densv(self, H):
    H = np.asarray(H, float)
    d = np.empty(H.shape); y = np.zeros(H.shape)
    core = H <= 0
    d[core] = self.ds - H[core]/self.lam
    n = ~core
    if n.any():
        lH = np.log(H[n])
        yy = np.where(lH > self._lPhi[0], np.exp(np.interp(lH, self._lPhi, _ly)), 0.0)
        y[n] = yy
        d[n] = self.ds*_Li32v(yy)/Z32
    return d, y
Galaxie.densv = _densv

def _bvp(self, t, M, guess=None, nmesh=3000, tol=1e-7):
    self._prep(t)
    x0 = 1e-4
    x = np.concatenate([np.linspace(x0, 1.0, 600), np.logspace(0, np.log10(self.L), nmesh)[1:]])
    def fun(x, S):
        Y, H = S
        d, _ = self.densv(H)
        return np.vstack([x*x*d, self.b(x) - vpv(Y/(x*x))])
    def bc(Sa, Sb):
        da, _ = self.densv(np.array([Sa[1]]))
        return np.array([Sa[0] - da[0]*x0**3/3, Sb[0] - M])
    if guess is None:
        # estimation initiale lisse : densité uniforme (convient à haute température), puis continuation en t
        d = np.full(x.shape, 3*M/self.L**3)
        Y = d*x**3/3
        H = np.where(d > self.ds, self.lam*(self.ds - d), t*np.log(np.maximum(self.ds/d, 1.0)) + 1e-12)
        S0 = np.vstack([Y, H])
    else:
        S0 = guess.sol(x)
    sol = solve_bvp(fun, bc, x, S0, tol=tol, max_nodes=400000, verbose=0)
    return sol
Galaxie.bvp = _bvp

def _mesures(self, sol, M):
    x = np.concatenate([np.linspace(sol.x[0], 1.0, 4000), np.logspace(0, np.log10(self.L), 40000)[1:]])
    Y, H = sol.sol(x)
    d, y = self.densv(H)
    Q = np.minimum(Y/(x*x), 0.999999)
    therm = 1.5*self.t*self.ds*_Li52v(y)/Z32
    e = x*x*(vv(Q) - self.b(x)*Q + 0.5*self.lam*d*d + therm)
    E = np.trapezoid(e, x)
    Mc = np.trapezoid(x*x*np.maximum(d - self.ds, 0.0), x)
    Mtot = np.trapezoid(x*x*d, x)
    rf = 0.0
    if H[0] < 0:
        k = np.argmax(H >= 0)
        rf = (np.interp(0.0, [H[k-1], H[k]], [x[k-1], x[k]]) if k > 0 else self.L)*self.rM
    return dict(t=self.t, E=E, Mc_frac=Mc/M, rf_kpc=rf, Mint=Mtot, Mbord=Y[-1], H0=H[0], ok=sol.status == 0, nodes=sol.x.size)
Galaxie.mesures = _mesures

def _Vc_bvp(self, sol, r_kpc):
    x = np.atleast_1d(np.asarray(r_kpc, float))/self.rM
    Y = sol.sol(x)[0]
    return self.Vf/1e3*np.sqrt(x*self.b(x) + Y/x)
Galaxie.Vc_bvp = _Vc_bvp

def branche(self, M, t_hi=3.0, t_lo=1e-4, n=60, tol=1e-6, pas_min=1.0005):
    """Branche d'équilibre à masse M fixée : continuation en température de t_hi à t_lo,
    avec pas adaptatif (le pas est réduit quand la collocation échoue, par exemple à l'apparition du cœur)."""
    fac0 = (t_hi/t_lo)**(1.0/(n - 1))
    out = []; prev = None; t = t_hi; fac = fac0
    sol = self.bvp(t, M, guess=None, tol=tol)
    if sol.status != 0: raise RuntimeError("départ de la branche non convergé")
    m = self.mesures(sol, M); m['sol'] = sol; out.append(m); prev = sol
    while t > t_lo*1.0000001:
        tn = max(t/fac, t_lo)
        sol = self.bvp(tn, M, guess=prev, tol=tol)
        if sol.status != 0:
            fac = fac**0.5
            if fac < pas_min: raise RuntimeError(f"branche bloquée à t = {t:.4g}")
            continue
        m = self.mesures(sol, M); m['sol'] = sol; out.append(m); prev = sol; t = tn
        fac = min(fac**1.5, fac0)
    return out
Galaxie.branche = branche

def etat_excès(self, br, M, e):
    """État d'excès réduit e = (E - E_min)/(M V_f^2) : encadrement sur la branche, puis résolution exacte en t."""
    Emin = br[-1]['E']
    Es = np.array([b['E'] for b in br]); ts = np.array([b['t'] for b in br])
    Ecible = Emin + e*M
    if Ecible > Es[0] or Ecible < Emin: return None
    k = int(np.searchsorted(-Es, -Ecible))          # Es[k-1] >= Ecible >= Es[k]
    k = min(max(k, 1), len(br) - 1)
    def f(lt, j):
        s = self.bvp(np.exp(lt), M, guess=br[j]['sol'], tol=1e-7)
        return self.mesures(s, M)['E'] - Ecible, s
    lo, hi = k, k - 1                                 # indices de t bas (E bas) et t haut
    flo, _ = f(np.log(ts[lo]), lo); fhi, _ = f(np.log(ts[hi]), hi)
    while flo > 0 and lo < len(br) - 1:
        lo += 1; flo, _ = f(np.log(ts[lo]), lo)
    while fhi < 0 and hi > 0:
        hi -= 1; fhi, _ = f(np.log(ts[hi]), hi)
    if flo > 0 or fhi < 0: return None
    lt = brentq(lambda z: f(z, lo)[0], np.log(ts[lo]), np.log(ts[hi]), xtol=1e-10)
    _, s = f(lt, lo)
    m = self.mesures(s, M); m['sol'] = s; m['e'] = e; m['Emin'] = Emin
    return m
Galaxie.etat_excès = etat_excès

def _bvp_froid(self, t, M, tol=1e-6, nmesh=3000):
    """Départ à basse température depuis le profil de la loi (domaine entièrement condensé), pour M proche de M_alg."""
    self._prep(t)
    x0 = 1e-4
    x = np.concatenate([np.linspace(x0, 1.0, 600), np.logspace(0, np.log10(self.L), nmesh)[1:]])
    QA = np.array([Finv(self.b(xx)) for xx in x])
    Y = x*x*QA; Y = Y*M/Y[-1]
    d = np.maximum(np.gradient(Y, x)/(x*x), 1e-12)
    H = self.lam*(self.ds - d)
    def fun(x, S):
        Yv, Hv = S
        dd, _ = self.densv(Hv)
        return np.vstack([x*x*dd, self.b(x) - vpv(Yv/(x*x))])
    def bc(Sa, Sb):
        da, _ = self.densv(np.array([Sa[1]]))
        return np.array([Sa[0] - da[0]*x0**3/3, Sb[0] - M])
    return solve_bvp(fun, bc, x, np.vstack([Y, H]), tol=tol, max_nodes=400000)
Galaxie.bvp_froid = _bvp_froid

def branche2(self, M, t_hi=4.0, t_lo=1e-5, n=70, tol=1e-6):
    """Branche haute (depuis t_hi, vers le bas) puis, si elle se bloque, branche basse (depuis t_lo, vers le haut)."""
    fac0 = (t_hi/t_lo)**(1.0/(n - 1))
    def marche(t, sol, sens, t_stop):
        out = []; prev = sol; fac = fac0
        while (t > t_stop*1.0000001) if sens < 0 else (t < t_stop/1.0000001):
            tn = max(t/fac, t_stop) if sens < 0 else min(t*fac, t_stop)
            s = self.bvp(tn, M, guess=prev, tol=tol)
            if s.status != 0:
                fac = fac**0.5
                if fac < 1.0005: break
                continue
            m = self.mesures(s, M); m['sol'] = s; out.append(m); prev = s; t = tn
            fac = min(fac**1.5, fac0)
        return out
    s0 = self.bvp(t_hi, M, tol=tol); m0 = self.mesures(s0, M); m0['sol'] = s0
    haut = [m0] + marche(t_hi, s0, -1, t_lo)
    if haut[-1]['t'] <= t_lo*1.0001:
        return haut, None
    sb = self.bvp_froid(t_lo, M, tol=tol)
    if sb.status != 0:
        return haut, (haut[-1]['t'], None)
    mb = self.mesures(sb, M); mb['sol'] = sb
    bas = [mb] + marche(t_lo, sb, +1, haut[-1]['t'])
    trou = (bas[-1]['t'], haut[-1]['t'])
    return sorted(haut + bas, key=lambda b: -b['t']), trou
Galaxie.branche2 = branche2
