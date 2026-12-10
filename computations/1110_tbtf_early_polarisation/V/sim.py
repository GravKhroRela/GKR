"""Dossier 1110 - verifier V. Spherical shell (particle) code for the charge of an isolated dwarf halo,
with fixed Plummer baryons, cosmological accretion and phase re-evaluated on the fly.

Phases: 'dust' : a = -G(Mb(<r)+Mc(<r))/r^2 + j^2/r^3            (Newtonian, self-gravitating)
        'pol'  : inside the domain r<R_dom:
                 mode A (protocol): a = -g_b + V'(p) + j^2/r^3, p = G Mc(<r)/r^2
                 mode C          : a = -g_b - (1-lam) p + lam V'(p) + j^2/r^3, lam(r) from the u-minimiser
                 mode B          : C + latent-heat force sigma*^2 dlam/dr (step at the wall)
                 outside: Newtonian dust.
Switching: dust->pol if K_sp(profile, edge at coexistence(z)) > K_u ; pol->dust if the polarised branch
(continued from the previous u, relaxed penalty Pi = D lam/(1+lam)) is no longer a local minimum (u -> 0)
or if no region exceeds the coexistence threshold.
Units kpc, km/s, Msun; time in kpc/(km/s) = 0.9778 Gyr.
"""
from common import *
import time as _time
_ZZ = np.concatenate([np.linspace(30, 3, 300), np.linspace(2.99, 0, 600)])
_TT = np.array([age(z) for z in _ZZ])

def plummer_M(r, Mb, a): return Mb * r**3 / (r**2 + a**2)**1.5

def nfw_jeans_sigma(p, rr, rmax):
    """isotropic Jeans sigma(r) for NFW charge truncated at rmax (self-gravity + nothing else)."""
    x = np.geomspace(rr.min() * 0.5, rmax, 3000)
    integrand = p.rho(x) * G * p.M(x) / x**2
    cum = np.concatenate([[0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(x))])
    tail = cum[-1] - cum
    return np.sqrt(np.interp(rr, x, tail) / p.rho(rr))

class Sim:
    def __init__(self, Mb, ab, M0, z_start, z_end=0.0, mode="dust", N=20000, seed=1, hist=hist_fakhouri,
                 dt=5e-4, dcheck=0.02, racc=1.5, Mref0=None, label=""):
        self.Mb, self.ab, self.mode, self.label = Mb, ab, mode, label
        self.rng = np.random.default_rng(seed)
        self.Mz = hist(M0)
        self.z_start, self.z_end = z_start, z_end
        self.t = age(z_start) / GYR                       # internal time
        self.t_end = age(z_end) / GYR
        self.dt, self.dcheck, self.racc = dt, dcheck, racc
        Mi = self.Mz(z_start)
        p, r200, c = nfw_at(Mi, z_start)
        self.p0 = p
        self.mp = Mi / N                                  # particle mass (fixed)
        # sample NFW inside r200
        u = self.rng.random(N)
        rg = np.geomspace(1e-4 * r200, r200, 4000)
        Mg = p.M(rg) / p.M(r200)
        r = np.interp(u, Mg, rg)
        s = nfw_jeans_sigma(p, r, 3 * r200)
        self.r = r
        self.v = self.rng.normal(0, 1, N) * s
        vt = np.sqrt(self.rng.normal(0, 1, N)**2 + self.rng.normal(0, 1, N)**2) * s
        self.j = r * vt
        self.phase = "dust"
        self.u = None; self.lam_r = None; self.lam = None; self.Rdom = 0.0
        self.Macc_done = Mi
        self.log = []; self.events = []
        self.eps = 0.005

    def z(self):
        return float(np.interp(self.t * GYR, _TT, _ZZ))

    # ---------- forces ----------
    def accel(self, r):
        o = np.argsort(r)
        rs = r[o]
        Mc = (np.arange(len(r)) + 0.5) * self.mp           # mass inside each particle (half self)
        Mc_s = np.empty_like(Mc); Mc_s[o] = Mc
        re2 = r**2 + self.eps**2
        Mb = plummer_M(r, self.Mb, self.ab)
        gb = G * Mb / re2
        pc = G * Mc_s / re2
        if self.phase == "dust":
            a = -(gb + pc)
        else:
            inside = r < self.Rdom
            if self.mode == "A":
                lam = inside.astype(float)
            else:
                lam = np.interp(r, self.lam_r, self.lam, right=0.0)
            a = -gb - (1 - lam)**2 * pc + lam * Vp(pc)
            if self.mode == "B":
                dl = np.interp(r, self.lam_r, self.dlam, left=0.0, right=0.0)
                a += SIGS**2 * dl
        return a + self.j**2 / np.maximum(r, 1e-4)**3

    # ---------- profile & phase ----------
    def profile_obj(self, z):
        rs = np.sort(self.r)
        N = len(rs)
        Mc = (np.arange(N) + 1) * self.mp
        # coarse density from cumulative mass on log bins with >= 40 particles inside first edge
        r_in = rs[min(40, N - 1)]
        edges = np.geomspace(r_in, rs[-1], 60)
        Me = np.interp(edges, rs, Mc)
        rho_b = np.diff(Me) / (4 * np.pi / 3 * np.diff(edges**3))
        rc = np.sqrt(edges[1:] * edges[:-1])
        rho_b = np.maximum(rho_b, 1e-3)
        # smooth in log
        lr = np.log(rho_b)
        lr = np.convolve(np.pad(lr, 1, mode="edge"), np.ones(3) / 3, mode="valid")
        thr = thr_coex(z) * rhobar(z)
        above = np.exp(lr) > thr
        if not above[0] and Me[0] / (4 * np.pi / 3 * r_in**3) < thr:
            return None, 0.0, rc, np.exp(lr)
        # first crossing outward
        k = np.argmax(~above) if (~above).any() else len(above) - 1
        if k == 0:
            Rd = r_in
        else:
            Rd = np.exp(np.interp(np.log(thr), [lr[k], lr[k - 1]], [np.log(rc[k]), np.log(rc[k - 1])]))
        Rd = max(Rd, 2 * r_in)
        rg = np.concatenate([[0.0], np.geomspace(1e-3 * Rd, Rd, 250)])
        rho_core = Me[0] / (4 * np.pi / 3 * r_in**3)
        rho = np.where(rg <= rc[0], max(rho_core, np.exp(lr[0])), np.exp(np.interp(np.log(np.maximum(rg, 1e-12)), np.log(rc), lr)))
        q = np.zeros_like(rg); q[1:] = G * np.interp(rg[1:], rs, Mc, left=0) / rg[1:]**2
        core.DPEN = Dpen(z)
        return Obj(rg, rho, q, "", True), Rd, rc, np.exp(lr)

    def check_phase(self):
        z = self.z()
        o, Rd, rc, rho = self.profile_obj(z)
        if o is None:
            if self.phase == "pol":
                self.phase = "dust"; self.events.append((self.t * GYR, z, "depol(no domain)"))
            self.Rdom = 0.0
            return
        UZ = 1e-2                                    # numerical zero for u (the minimiser's own tolerance scale)
        if self.phase == "dust":
            Ks = o.K_spont()
            self.lastK = Ks / K_U
            if Ks > K_U:                             # u = 0 linearly unstable -> the system falls to the minimiser's state
                f, u = o.minimise(K_U)
                if np.max(u) > UZ:
                    self.phase = "pol"; self.u = u; self.urg = o.r.copy()
                    self.events.append((self.t * GYR, z, f"pol Ksp/Ku={Ks/K_U:.2f} Rdom={Rd:.1f} umax={np.max(u):.2f}"))
        else:
            Ks = o.K_spont(); self.lastK = Ks / K_U
            u0 = np.interp(o.r[:-1] / o.r[-2], self.urg[:-1] / self.urg[-2], self.u, right=0.0)
            f, u = o.minimise(K_U, np.maximum(u0, 1e-3))    # continue the polarised branch from the current state
            if np.max(u) < UZ:
                self.phase = "dust"; self.events.append((self.t * GYR, z, f"depol Ksp/Ku={Ks/K_U:.2f} Rdom={Rd:.1f}"))
            else:
                self.u = u; self.urg = o.r.copy()
        if self.phase == "pol":
            self.Rdom = Rd
            uu = np.append(self.u, 0.0)
            lam = np.sin(np.pi * uu / 2)**2
            self.lam_r = o.r; self.lam = lam
            self.dlam = np.gradient(lam, o.r)
        else:
            self.Rdom = Rd

    # ---------- accretion ----------
    def accrete(self):
        z = self.z()
        Mt = self.Mz(z)
        dM = Mt - self.Macc_done
        n = int(dM / self.mp)
        if n <= 0: return
        self.Macc_done += n * self.mp
        p, r200, c = nfw_at(Mt, z)
        V200 = np.sqrt(G * Mt / r200)
        r = np.full(n, self.racc * r200) * (1 + 0.05 * self.rng.normal(0, 1, n))
        v = -0.7 * V200 * (1 + 0.2 * self.rng.normal(0, 1, n))
        vt = np.abs(0.3 * V200 * np.sqrt(self.rng.normal(0, 1, n)**2 + self.rng.normal(0, 1, n)**2))
        self.r = np.concatenate([self.r, r]); self.v = np.concatenate([self.v, v]); self.j = np.concatenate([self.j, r * vt])

    # ---------- diagnostics ----------
    def measure(self):
        z = self.z()
        r = self.r
        n150 = np.sum((r > 0.1) & (r < 0.225))
        rho150 = n150 * self.mp / (4 * np.pi / 3 * (0.225**3 - 0.1**3))
        M300 = np.sum(r < 0.3) * self.mp; M1 = np.sum(r < 1.0) * self.mp
        rs = np.sort(r)
        rg = np.geomspace(0.05, 50, 200)
        Mt = np.interp(rg, rs, (np.arange(len(rs)) + 1) * self.mp, left=0) + plummer_M(rg, self.Mb, self.ab)
        Vc = np.sqrt(G * Mt / rg)
        im = np.argmax(Vc)
        p, r200, c = nfw_at(self.Mz(z), z)
        Min = np.sum(r < r200) * self.mp
        Mout_dom = np.sum(r > self.Rdom) * self.mp if self.Rdom > 0 else np.nan
        # Newtonian binding (total potential) of particles beyond r200
        Mtot = len(r) * self.mp + self.Mb
        rec = dict(t=self.t * GYR, z=z, phase=1 if self.phase == "pol" else 0, rho150=rho150, M300=M300, M1=M1,
                   Vmax=Vc[im], rmax=rg[im], Rdom=self.Rdom, Mtot=len(r) * self.mp, Min200=Min, r200=r200,
                   Kr=getattr(self, "lastK", np.nan), umax=(np.max(self.u) if (self.phase == 'pol' and self.u is not None) else 0.0),
                   rho150_nfw=p.rho(0.15), M300_nfw=p.M(0.3), Vmax_nfw=vmax(p))
        self.log.append(rec)
        return rec

    def run(self, verbose=False, dmeas=0.05):
        a = self.accel(self.r)
        next_check = self.t; next_meas = self.t; next_acc = self.t
        t0 = _time.time()
        while self.t < self.t_end:
            if self.t >= next_acc:
                self.accrete(); a = self.accel(self.r); next_acc += 0.01
            if self.mode != "dust" and self.t >= next_check:
                self.check_phase(); a = self.accel(self.r); next_check += self.dcheck / GYR
            if self.t >= next_meas:
                rec = self.measure(); next_meas += dmeas / GYR
                if verbose and len(self.log) % 20 == 1:
                    print(f"  t={rec['t']:6.2f} z={rec['z']:5.2f} ph={rec['phase']} rho150={rec['rho150']:.2e} M300={rec['M300']:.2e} "
                          f"Vmax={rec['Vmax']:5.1f} Rdom={rec['Rdom']:5.1f} Mtot={rec['Mtot']:.2e} K/Ku={rec['Kr']:.2f} [{_time.time()-t0:.0f}s]", flush=True)
            dt = self.dt
            self.v += 0.5 * dt * a
            self.r += dt * self.v
            neg = self.r < 0
            self.r[neg] = -self.r[neg]; self.v[neg] = -self.v[neg]
            a = self.accel(self.r)
            self.v += 0.5 * dt * a
            self.t += dt
        self.measure()
        return self

def plummer_a(Mb):
    return 0.25 * (Mb / 1e6)**0.17
