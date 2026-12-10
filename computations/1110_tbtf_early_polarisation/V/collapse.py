"""Q3: after infall the charge is dust again (1107). Newtonian evolution (no tides) of a given charge profile.
Cold start (condensed charge at rest): v_r = 0 and a small isotropic tangential seed v_t ~ eps * V_c(r),
standing for the non-spherical perturbations that a 1D shell code cannot carry (bracketing parameter)."""
from sim import Sim, plummer_M
from common import *

class Dust(Sim):
    def __init__(self, rg, Mg, Mb, ab, eps=0.1, N=10000, seed=3, dt=4e-5, z=2.0):
        self.Mb, self.ab, self.mode = Mb, ab, "dust"
        self.rng = np.random.default_rng(seed)
        self.mp = Mg[-1] / N
        u = (np.arange(N) + self.rng.random(N)) / N
        self.r = np.interp(u * Mg[-1], Mg, rg)
        Vc = np.sqrt(G * (np.interp(self.r, rg, Mg) + plummer_M(self.r, Mb, ab)) / self.r)
        self.v = self.rng.normal(0, 1, N) * 0.0
        vt = eps * Vc * np.sqrt(self.rng.normal(0, 1, N)**2 + self.rng.normal(0, 1, N)**2) / np.sqrt(2)
        self.j = self.r * vt
        self.phase = "dust"; self.eps = 0.02; self.dt = dt
        self.zfix = z; self.log = []; self.Rdom = 0.0
    def z(self): return self.zfix
    def accel(self, r):
        o = np.argsort(r); Mc = np.empty(len(r)); Mc[o] = (np.arange(len(r)) + 0.5) * self.mp
        re2 = r**2 + self.eps**2
        g = G * (Mc + plummer_M(r, self.Mb, self.ab)) * r / re2**1.5
        return -g + self.j**2 * r / re2**2
    def energy(self):
        r = self.r; o = np.argsort(r); Mc = np.empty(len(r)); Mc[o] = (np.arange(len(r)) + 0.5) * self.mp
        re = np.sqrt(r**2 + self.eps**2)
        K = 0.5 * self.mp * np.sum(self.v**2 + self.j**2 / re**2)
        W = -np.sum(G * self.mp * (Mc + plummer_M(r, self.Mb, self.ab)) / re)   # approximate (shell) potential energy
        return K + W
    def accrete(self): pass
    def measure_simple(self):
        r = self.r
        n = np.sum((r > 0.1) & (r < 0.225))
        rho150 = n * self.mp / (4 * np.pi / 3 * (0.225**3 - 0.1**3))
        rs = np.sort(r); rg = np.geomspace(0.05, 50, 300)
        Mt = np.interp(rg, rs, (np.arange(len(rs)) + 1) * self.mp, left=0) + plummer_M(rg, self.Mb, self.ab)
        Vc = np.sqrt(G * Mt / rg)
        return rho150, np.sum(r < 0.3) * self.mp, Vc.max()
    def evolve(self, T=2.0, tav=(0.7, 2.0)):
        a = self.accel(self.r); t = 0.0; recs = []; self.E0 = self.energy()
        nsteps = int(T / GYR / self.dt); every = max(1, int(0.05 / GYR / self.dt))
        for k in range(nsteps):
            self.v += 0.5 * self.dt * a; self.r += self.dt * self.v
            neg = self.r < 0; self.r[neg] = -self.r[neg]; self.v[neg] = -self.v[neg]
            a = self.accel(self.r); self.v += 0.5 * self.dt * a; t += self.dt * GYR
            if k % every == 0 and tav[0] <= t <= tav[1]: recs.append(self.measure_simple())
        recs = np.array(recs); self.E1 = self.energy()
        return recs.mean(0), recs.std(0)
