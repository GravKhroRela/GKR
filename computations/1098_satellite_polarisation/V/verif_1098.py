"""Dossier 1098, independent verifier V.
Selection rule (gkr_v25 sec. 'Selection des phases' + app. selection), energy-density units:
  U1(q)  = q^2/(4 pi G) [4(2+s)/(3(1+s)^2) - 1/2], s = sqrt(1-q/a0), q<=a0 (infinite beyond)
  B_q    = q^2/(8 pi G)
  E(lam) = lam (U1 + B_q - rho sig*^2) - B_q lam^2 + D lam/(1+lam)      (relaxed clock)
  E'(0)  = U1 + B_q + D - rho sig*^2          -> non-pol unstable if <0  (margin M = rho sig*^2/(U1+B_q+D))
  E'(1)  = U1 - B_q + D/4 - rho sig*^2        -> pol unstable (return) if >0
  non-pol metastable window: U1 + D < rho sig*^2 < U1 + B_q + D
"""
import csv, math, sys
import numpy as np

G = 6.674e-11; pc = 3.0857e16; kpc = 1e3*pc; Msun = 1.989e30
a0 = 1.132e-10; sigs = 248e3
h = 0.674; rho_crit = 3*(100e3*h/(1e6*pc))**2/(8*math.pi*G)   # kg/m3
rho_c_bar = 0.12/h**2 * rho_crit
D = 25.1*rho_c_bar*sigs**2

def U1(q):
    if q > a0: return math.inf
    s = math.sqrt(1-q/a0)
    return q*q/(4*math.pi*G)*(4*(2+s)/(3*(1+s)**2) - 0.5)
def Bq(q): return q*q/(8*math.pi*G)

def analyse(rho, q):
    L = rho*sigs**2
    M = L/(U1(q)+Bq(q)+D)
    win = (U1(q)+D < L < U1(q)+Bq(q)+D)
    ret = (U1(q)-Bq(q)+D/4 - L) > 0
    return M, win, ret

print(f"rho_c_bar = {rho_c_bar:.3e} kg/m3 = {rho_c_bar/(Msun/pc**3):.3e} Msun/pc3")
print(f"check U1(a0)*4piG/a0^2 = {U1(a0)*4*math.pi*G/a0**2:.4f} (13/6={13/6:.4f})")
print(f"check small q: U1/(q^2/8piG) at q=1e-3 a0 = {U1(1e-3*a0)/Bq(1e-3*a0):.4f} (->1)")
# thresholds at q->0 : birth rho=D/sig^2, coexistence E(1)=E(0): rho sig^2 = D/2, return D/4
print("thresholds/rho_c_bar: birth %.2f coexist %.2f return %.2f" % (25.1, 25.1/2, 25.1/4))

# ---------------- Q1 host density along orbits ----------------
def rho_iso(Vc, r): return Vc**2/(4*math.pi*G*r**2)
def nfw(M200, c, r):
    R200 = (3*M200/(4*math.pi*200*rho_crit))**(1/3); rs = R200/c
    rhos = 200/3*rho_crit*c**3/(math.log(1+c)-c/(1+c)); x = r/rs
    return rhos/(x*(1+x)**2), R200
fc = 0.12/(0.12+0.0224)
print("\nQ1: host charge density / rho_c_bar")
for r in [45, 50, 80, 110, 150, 230, 262, 360, 402]:
    s = " ".join(f"iso{int(V)}={rho_iso(V*1e3, r*kpc)/rho_c_bar:8.0f}" for V in (150,200,250))
    s += " " + " ".join(f"NFW{m:.1e}={fc*nfw(m*Msun,10,r*kpc)[0]/rho_c_bar:7.1f}" for m in (0.8e12,1.0e12,1.5e12))
    print(f" r={r:4d} kpc  {s}")

def nfw_M(M200, c, r):
    R200 = (3*M200/(4*math.pi*200*rho_crit))**(1/3); rs = R200/c
    mu = lambda x: math.log(1+x)-x/(1+x)
    return M200*mu(r/rs)/mu(c)
def bisect(f, a, b):
    fa = f(a)
    for _ in range(200):
        m = 0.5*(a+b); fm = f(m)
        if (fm > 0) == (fa > 0): a, fa = m, fm
        else: b = m
    return 0.5*(a+b)
print("\nQ1b: host walls including host charge cost (q = charge field of host, fc*G M(<r)/r^2)")
for m in (0.8e12, 1.0e12, 1.5e12):
    M200 = m*Msun
    rho = lambda r: fc*nfw(M200, 10, r)[0]
    q = lambda r: fc*G*nfw_M(M200, 10, r)/r**2
    coex = lambda r: U1(q(r)) - rho(r)*sigs**2 + D/2          # >0 -> non-pol preferred
    ret = lambda r: U1(q(r)) - Bq(q(r)) + D/4 - rho(r)*sigs**2  # >0 -> pol unstable
    birth = lambda r: U1(q(r)) + Bq(q(r)) + D - rho(r)*sigs**2  # <0 -> non-pol unstable
    rc = bisect(coex, 20*kpc, 3000*kpc); rr = bisect(ret, 20*kpc, 3000*kpc); rb = bisect(birth, 20*kpc, 3000*kpc)
    R200 = nfw(M200, 10, kpc)[1]
    print(f" M200={m:.1e}: R200={R200/kpc:.0f} kpc; birth r={rb/kpc:.0f}, coexistence r={rc/kpc:.0f}, return r={rr/kpc:.0f} kpc;"
          f" cost ratio U1/(rho sig^2) at 100 kpc = {U1(q(100*kpc))/(rho(100*kpc)*sigs**2):.3f}")
print(" isothermal host: cost ratio U1/(rho sig*^2) ~ V^2/(2 sig*^2):", {V: round((V*1e3)**2/(2*sigs**2),3) for V in (150,200,250)})

# ---------------- Q2/Q3 satellites ----------------
rows = []
with open('/home/claude/depot_gkr/data/astro/dsph_847.csv') as fh:
    lines = [l for l in fh if not l.startswith('#')]
for r in csv.DictReader(lines): rows.append(r)

def sat_point(rho, qint, Rhost, Vc):
    q = qint + Vc**2/Rhost
    return q, analyse(rho, q)

print("\nQ2/Q3: dSph at r_1/2 (Wolf). rho = mean in r_1/2 (protocol) and local isothermal rho = mean/3 (sensitivity)")
print(" name   r12[pc] Mw[Msun] rhoW/rhocbar q_int/a0 | Vc  pos  q/a0  M(mean)  M(local)  window? return?")
allM = []
for r in rows:
    sig = float(r['sig'])*1e3; r12 = 4/3*float(r['rh_sph'])*pc
    Mw = 3*sig**2*r12/G; rhoW = Mw/(4/3*math.pi*r12**3); qint = G*Mw/r12**2
    for Vc in (150, 200, 250):
        for pos in ('dGC', 'rperi', 'rapo'):
            R = float(r[pos])*kpc
            q, (M, win, ret) = sat_point(rhoW, qint, R, Vc*1e3)
            M3, win3, ret3 = analyse(rhoW/3, q)
            allM.append((r['nom'], Vc, pos, M, M3))
            if Vc == 200 or pos == 'rperi':
                print(f" {r['nom']:9s} {r12/pc:5.0f} {Mw/Msun:8.2e} {rhoW/rho_c_bar:9.2e} {qint/a0:5.3f} | {Vc} {pos:5s} {q/a0:5.3f} {M:7.0f} {M3:7.0f}  {win or win3} {ret or ret3}")
Ms = np.array([a[3] for a in allM]); M3s = np.array([a[4] for a in allM])
print(f" dSph min M (mean rho) = {Ms.min():.0f} ({allM[Ms.argmin()][:3]}); min M (local) = {M3s.min():.0f}")
print(f" analytic check (no host): M ~ 2 sig*^2/sig^2 / f, f=(U1+Bq)/Bq")

# LMC: literature order-of-magnitude values (stated in report)
print("\nLMC (V_c=92 km/s flat inside the LMC halo; d=50 kpc; r_peri~48 kpc)")
VL = 92e3
for rk in (4.5, 8.7, 15, 20, 30):
    rr = rk*kpc; Mencl = VL**2*rr/G; rhom = 3*VL**2/(4*math.pi*G*rr**2); qint = VL**2/rr
    out = []
    for Vc in (150, 200, 250):
        for R in (50, 48):
            q, (M, win, ret) = sat_point(rhom, qint, R*kpc, Vc*1e3)
            M3, win3, ret3 = analyse(rhom/3, q)
            if R == 48: out.append(f"Vc{Vc}: q/a0={q/a0:.2f} M={M:5.2f} Mloc={M3:5.2f} win={win or win3} ret={ret or ret3}")
    print(f" r={rk:4.1f} kpc M(<r)={Mencl/Msun:.1e} rho/rhocbar={rhom/rho_c_bar:.1e} | " + " ; ".join(out))
# where the satellite charge itself ceases to matter: q from host alone
print("\nQ4: q >= a0 needed to forbid polarisable phase; host field alone V^2/r = a0 at r =",
      {V: round((V*1e3)**2/a0/kpc, 1) for V in (200, 500, 1000, 1500)}, "kpc")
# Draco-like satellite placed in a group/cluster field q_host
sig = 9.55e3; r12 = 4/3*193.22*pc; Mw = 3*sig**2*r12/G; rhoW = Mw/(4/3*math.pi*r12**3); qint = G*Mw/r12**2
for qh in (0.2, 0.4, 0.6, 0.8, 0.9, 0.95):
    q = qint + qh*a0
    print(f" Draco-like in host field {qh:.2f} a0: q/a0={q/a0:.3f} M={analyse(rhoW, q)[0] if q<=a0 else 0:.1f}")
# massive satellite: M at r_half as function of sigma (no host)
for s in (50, 100, 150, 200, 250, 300):
    sg = s*1e3; r12 = 3*sg**2/(0.5*a0)  # placed where q_int = 0.5 a0
    rho = 3*sg**2*r12/G/(4/3*math.pi*r12**3)
    print(f" satellite sigma={s} km/s, q_int=0.5a0: M={analyse(rho, 0.5*a0)[0]:.2f}")
