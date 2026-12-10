"""Dossier 1116, verifier V: isothermal charge vs the GKR law (short numerical checks).
Units: kpc, km/s, Msun. a0 = 1.132e-10 m/s^2."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from fitgrid import gridmin

G = 4.3009e-6
a0 = 1.132e-10 * 3.0857e19 / 1e6          # (km/s)^2/kpc
B = 2.57e7                                 # Pi(1) = sigma*^2 rho_coex, Msun (km/s)^2 / kpc^3
print(f"a0 = {a0:.1f} (km/s)^2/kpc")

def Vp(q):   # V'(q)
    return 2*q*((1-q/a0)**-0.5 - 1)
def Vpot(q): # V(q)
    u = 1-q/a0
    return 2*a0**2*(4/3 - 2*np.sqrt(u) + 2/3*u**1.5) - q**2
def U1p(q): return q + Vp(q)
def q_law(gb):
    gb = np.atleast_1d(gb); return np.array([brentq(lambda q: Vp(q)-g, 0, a0*(1-1e-15)) for g in gb])

# ---------------------------------------------------------------- Q1
print("\n=== Q1: isothermal charge, Hernquist baryons, sigma^4 = G Mb a0/4")
def hern(Mb, a):
    return (lambda r: Mb*r**2/(r+a)**2)
def law_curve(Mb, a, r):
    Mr = hern(Mb, a)(r); gb = G*Mr/r**2; q = q_law(gb)
    return np.sqrt(r*(gb+q)), q, gb

def isotherm(Mb, a, lnrho0, sig2, r, support):
    Mf = hern(Mb, a)
    def rhs(rr, y):
        lnr, Mc = y; gb = G*Mf(rr)/rr**2; q = G*Mc/rr**2
        q = min(q, a0*(1-1e-12))
        S = {'none': 0.0, 'Vp': Vp(q), 'U1p': U1p(q)}[support]
        return [-(gb + q - S)/sig2, 4*np.pi*rr**2*np.exp(lnr)]
    r0 = r[0]*1e-3
    ev = lambda rr, y: 60.0 - abs(y[0]); ev.terminal = True
    sol = solve_ivp(rhs, (r0, r[-1]), [lnrho0, 4/3*np.pi*r0**3*np.exp(lnrho0)], t_eval=r,
                    rtol=1e-6, atol=1e-9, method='LSODA', events=ev)
    if sol.status != 0 or np.shape(sol.y)[1] != len(r): return None
    Mc = sol.y[1]; Mr = Mf(r)
    return np.sqrt(G*(Mr+Mc)/r), Mc

for Mb, ar in [(5e10, 0.25), (5e10, 1.0), (1e9, 0.5), (1e9, 2.0)]:
    rM = np.sqrt(G*Mb/a0); a = ar*rM
    Vf = (G*Mb*a0)**0.25; sig2 = Vf**2/2
    r = np.geomspace(0.05*rM, 30*rM, 120)
    Vl, ql, gb = law_curve(Mb, a, r)
    for sup in ['none', 'Vp']:
        def cost(l):
            out = isotherm(Mb, a, l, sig2, r, sup)
            if out is None: return 1e9
            return np.sqrt(np.mean(np.log(out[0]/Vl)**2))
        res = gridmin(cost, np.log(1e3), np.log(1e12))
        Vi, Mc = isotherm(Mb, a, res.x, sig2, r, sup)
        d = Vi/Vl-1
        inner = r < rM; outer = r > 3*rM
        print(f"Mb={Mb:.0e} a/rM={ar:4.2f} Vf={Vf:6.1f} support={sup:4s}: best rho0={np.exp(res.x):.2e}"
              f" rms dlnV={res.fun:.3f}; max|dV/V| r<rM {np.max(np.abs(d[inner])):.3f}, r>3rM {np.max(np.abs(d[outer])):.3f}")
    # v26 full support: confinement only by baryons
    print(f"   v26 (support U1'): rho(inf)/rho(0) >= exp(-G Mb/(a sig^2)) = {np.exp(-G*Mb/(a*sig2)):.2e}"
          f" -> finite-mass equilibrium impossible without wall")

# compact baryons: Boltzmann contrast of a pure-gravity isotherm inside the baryon well
print("\n--- compact baryons: rho_c(0)/rho_c(inf) >= exp(G Mb/(a sigma^2)) = exp(2 rM/a) for sigma^4 = G Mb a0/4")
for ar in [0.05, 0.1, 0.25, 1.0]:
    print(f"  a/rM={ar}: exp(2rM/a) = {np.exp(2/ar):.1e}  (law: area-law cusp rho ~ a0/(2 pi G r), bounded)")

# required support S_req = g_law - sigma^2 |dln rho_law/dr| ; is it a universal function of q?
print("\n--- required support S_req(q)/U1'(q) at sigma^2 = Vf^2/2 (universality test)")
for Mb, ar in [(5e10, 0.1), (5e10, 1.0), (1e9, 0.1), (1e9, 3.0)]:
    rM = np.sqrt(G*Mb/a0); a = ar*rM; Vf=(G*Mb*a0)**0.25
    r = np.geomspace(0.01*rM, 50*rM, 3000)
    Vl, ql, gb = law_curve(Mb, a, r)
    rho = np.gradient(ql*r**2, r)/(4*np.pi*G*r**2)
    dln = np.gradient(np.log(rho), r)
    Sreq = gb + ql + (Vf**2/2)*dln
    out = []
    for qq in [0.03, 0.1, 0.3, 0.6, 0.9]:
        i = np.argmin(abs(ql/a0-qq)); out.append(f"q/a0={qq}: {Sreq[i]/U1p(ql[i]):+.2f}")
    print(f"  Mb={Mb:.0e} a/rM={ar}: " + "; ".join(out))

# ---------------------------------------------------------------- Q4 wall identity
print("\n=== Q4 wall: rho sigma^2 = tau q^2/8piG in flat zone; at tau=1 compare to U1(q_b)/4piG + B")
for V, rex in [(50, 150), (100, 250), (150, 300), (200, 360)]:
    qb = V**2/rex
    Piso = qb**2/(8*np.pi*G); Vw = Vpot(qb)/(4*np.pi*G)
    tot = Piso + Vw + B
    print(f"  V={V:3d} r_w={rex}: q_b/a0={qb/a0:.3f}  q^2/8piG={Piso:.2e}  V(q)/4piG={Vw:.2e}  B={B:.2e}"
          f"  -> isotherm covers {Piso/tot:.0%}; tau needed at wall {tot/Piso:.2f}")

# ---------------------------------------------------------------- Q3 + amendment A1
print("\n=== Q3 / A1: collision and condensation times")
hbar=1.0546e-34; h=2*np.pi*hbar; c=2.998e8; eV=1.602e-19; Gsi=6.674e-11
kpc=3.0857e19; Msun=1.989e30; tH=13.8e9*3.156e7; Gyr=3.156e16
kap = 0.1*kpc**2
cases = {'MW 8 kpc (0.01 Msun/pc3, v=200)': (0.01*Msun/(kpc/1e3)**3, 2e5),
         'MW 100 kpc (rho=V^2/4piGr^2, v=200)': (None, 2e5),
         'dwarf 5 kpc (V=50)': (None, 5e4)}
def rho_sis(V, r_kpc): return (V/1e3)**2/(4*np.pi*G*r_kpc**2)*Msun/(kpc/1e3)**3*1e-9  # placeholder unused
def rho_iso(Vkms, rk):  # Msun/kpc^3 -> kg/m^3
    return Vkms**2/(4*np.pi*G*rk**2)*Msun/kpc**3
cases['MW 100 kpc (rho=V^2/4piGr^2, v=200)'] = (rho_iso(200,100), 2e5)
cases['dwarf 5 kpc (V=50)'] = (rho_iso(50,5), 5e4)
def rates(m_eV, rho, v):
    m = m_eV*eV/c**2
    a = Gsi*kap*m**3/hbar**2                       # scattering length
    sm = 8*np.pi*a**2/m                            # sigma/m (identical bosons), m^2/kg
    Gcl = rho*sm*v
    f = rho*h**3/(m**4*v**3)
    lam = np.log(max(m*v*10*kpc/hbar, 10.))
    tgr = 0.7*np.sqrt(2)/(12*np.pi**3)*m**3*v**6/(Gsi**2*rho**2*hbar**3*lam)
    return sm*10, Gcl, f, Gcl*max(f,1), tgr      # sigma/m in cm^2/g
print("  check sigma/m at 1 eV: %.2e cm^2/g (article 1.5e15)" % rates(1, 1e-21, 2e5)[0])
for name,(rho,v) in cases.items():
    print(f"  -- {name}: rho={rho:.2e} kg/m3")
    for m in [2e-20, 1e-6, 1e-4, 1e-3, 6e-3, 1.2e-2, 0.1, 1.8]:
        sm, Gcl, f, GB, tgr = rates(m, rho, v)
        print(f"    m={m:8.1e} eV: sigma/m={sm:8.1e}  f={f:8.1e}  t_cl={1/Gcl/Gyr:8.1e} Gyr"
              f"  t_Bose={1/GB/Gyr:8.1e} Gyr  t_grav(Levkov)={tgr/Gyr:8.1e} Gyr")
    for lab, idx in [('classical', 1), ('Bose', 3)]:
        mm = brentq(lambda lm: np.log(rates(10**lm, rho, v)[idx]*tH), -25, 2)
        print(f"    t({lab}) = t_H at m = {10**mm:.1e} eV")
    mm = brentq(lambda lm: np.log(rates(10**lm, rho, v)[4]/tH), -25, 2)
    print(f"    t_grav = t_H at m = {10**mm:.1e} eV ; f=1 at m = {(rho*h**3/v**3)**0.25*c**2/eV:.1e} eV")

# ---------------------------------------------------------------- Q4 misc
from scipy.special import erf
X=1.0; print("\n=== Q4: Chandrasekhar velocity factor at sigma=V/sqrt2:", round(erf(X)-2*X/np.sqrt(np.pi)*np.exp(-X*X),3))
Sig = 70.0; sig2 = 117.0**2  # MW-ish: Sigma (Msun/pc^2) within 1.1 kpc, sigma=V/sqrt2 with V=~230 -> 163
for s in [117.0, 163.0]:
    Gpc = 4.3009e-3
    dPhi = 2*np.pi*Gpc*Sig*1100
    print(f"  isotherm sigma={s}: Phi(1.1kpc)-Phi(0) ~ {dPhi:.0f} (km/s)^2 -> rho(0)/rho(1.1)-1 = {np.exp(dPhi/s**2)-1:.2f};"
          f" scale height sigma^2/(2piG Sigma) = {s**2/(2*np.pi*Gpc*Sig)/1e3:.0f} kpc")
