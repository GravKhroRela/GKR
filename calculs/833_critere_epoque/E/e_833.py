# Dossier 833 -- E. python3 -I -B e_833.py > e_833_sortie.txt
import io, contextlib, itertools, numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    exec(open('base_833.py').read())
OML = 0.685; CL = 2.998e8
Hz = lambda z: H0 * 1e3 / MPC * np.sqrt(OMM * (1 + z) ** 3 + OML)
rhocrit = lambda z: 3 * Hz(z) ** 2 / (8 * np.pi * G)
RHOL = OML * RHOC

print('PARTIE I -- inventaire')
print(f'  c H0 = {CL*Hz(0):.3e} m/s2 = {CL*Hz(0)/A0:.2f} a0 ; c H0 / 2pi = {CL*Hz(0)/2/np.pi/A0:.3f} a0')
zeq = (OML / OMM) ** (1 / 3) - 1; zacc = (2 * OML / OMM) ** (1 / 3) - 1
print(f'  egalite matiere-Lambda z = {zeq:.3f} ; q = 0 a z = {zacc:.3f}')
for z in [5, 2, 1, zacc, 0.3, 0.2, 0]:
    Om = OMM * (1 + z) ** 3 / (OMM * (1 + z) ** 3 + OML); q = 0.5 * Om - (1 - Om)
    print(f'  z={z:5.2f} : H/H0={Hz(z)/Hz(0):5.2f} cH/a0={CL*Hz(z)/A0:5.2f} rho_crit={rhocrit(z):.2e} rho_m={OMM*RHOC*(1+z)**3:.2e} '
          f'Om_L={1-Om:.3f} q={q:+.3f} f=Om^0,55={Om**0.55:.3f} rho_m/rho_L={OMM*(1+z)**3/OML:.2f}')

for zz, p in P:
    z = p['z']; H = Hz(z); gc = max(p['gN'] - p['gb'], 0.0)
    Om = OMM * (1 + z) ** 3 / (OMM * (1 + z) ** 3 + OML)
    lg = lambda x: np.log10(x) if x > 0 else -np.inf
    p.update(L1=lg(p['rho'] / RHOL), L2=lg(p['rho'] / rhocrit(z)), L3=lg(p['rho'] / (OMM * RHOC * (1 + z) ** 3)),
             L4=lg(p['gN'] / (CL * H)), L5=lg(p['gb'] / (CL * H)), L6=lg(gc / (CL * H)),
             L7=lg(p['sig'] / (H * p['r'])), G1=1 - Om, G2=0.5 * Om - (1 - Om))
NEW = ['L1', 'L2', 'L3', 'L4', 'L5', 'L6', 'L7', 'G1', 'G2']
OLD = ['lrho', 'lsig', 'lgb', 'lgN', 'lrat', 'lphi', 'lpsd', 'vir']
Z = ['A1', 'A2', 'P1', 'P2', 'P3', 'P4']
def pts(zone, v): return np.array([p[v] for zz, p in P if zz == zone])
def etendue(zone, v):
    a = pts(zone, v)
    if zone in ('P1', 'P2'): return a.min(), a.max()
    lo, hi = np.percentile(np.where(np.isfinite(a), a, np.sign(a) * 1e300), [5, 95])
    return (-np.inf if lo <= -1e299 else lo), (np.inf if hi >= 1e299 else hi)
print('\nEtendues (5-95 % ; P1, P2 completes)')
for v in NEW:
    print(f'  {v:3s} ' + ' | '.join(f'{zz} [{etendue(zz, v)[0]:7.2f} ; {etendue(zz, v)[1]:7.2f}]' for zz in Z))
print('\nVariables seules :')
for v in NEW + OLD:
    A = [etendue(zz, v) for zz in Z if zz[0] == 'A']; Pp = [etendue(zz, v) for zz in Z if zz[0] == 'P']
    aL, aH = min(a[0] for a in A), max(a[1] for a in A); pL, pH = min(p[0] for p in Pp), max(p[1] for p in Pp)
    ok = aH < pL or pH < aL
    chev = [zz for zz in Z if zz[0] == 'P' and not (etendue(zz, v)[1] < aL or etendue(zz, v)[0] > aH)]
    print(f'  {v:5s} : {"SEPARE" if ok else "non":6s} chevauchent : {chev}')
def rogne(zone, vx, vy):
    a = np.array([[p[vx], p[vy]] for zz, p in P if zz == zone])
    if zone in ('P1', 'P2'): return a
    (lx, hx), (ly, hy) = etendue(zone, vx), etendue(zone, vy)
    return a[(a[:, 0] >= lx) & (a[:, 0] <= hx) & (a[:, 1] >= ly) & (a[:, 1] <= hy)]
res = []
for vx, vy in itertools.combinations(NEW + OLD, 2):
    if vx in OLD and vy in OLD: continue
    A = np.vstack([rogne(zz, vx, vy) for zz in Z if zz[0] == 'A']); Q = np.vstack([rogne(zz, vx, vy) for zz in Z if zz[0] == 'P'])
    best = None
    for sx, sy in itertools.product((1, -1), repeat=2):
        ax, ay, px, py = sx * A[:, 0], sy * A[:, 1], sx * Q[:, 0], sy * Q[:, 1]
        n1 = int(((px >= ax.min()) & (py >= ay.min())).sum()); r1 = ('ET', sx, sy, ax.min() * sx, ay.min() * sy)
        n2 = int(((ax <= px.max()) & (ay <= py.max())).sum()); r2 = ('OU', sx, sy, px.max() * sx, py.max() * sy)
        for n, r in ((n1, r1), (n2, r2)):
            if best is None or n < best[0]: best = (n, r)
    res.append((best[0], vx, vy, best[1]))
res.sort(key=lambda t: t[0])
sg = lambda s: '>' if s > 0 else '<'
print('\nMeilleures paires (mal classes) :')
for n, vx, vy, r in res[:20]:
    print(f'  {vx:5s} x {vy:5s} : {n:4d}  regle A {r[0]} ({sg(r[1])} {r[3]:.2f}, {sg(r[2])} {r[4]:.2f})')
loc = [(vx, vy) for n, vx, vy, r in res if n == 0 and not {'G1', 'G2'} & {vx, vy}]
glo = [(vx, vy) for n, vx, vy, r in res if n == 0 and {'G1', 'G2'} & {vx, vy}]
print('\nPaires locales qui separent :', loc)
print('Paires avec horloge physique qui separent :', glo)
# diagnostic : quelles zones genent les meilleures paires locales
print('\nDiagnostic : meilleure paire locale sans A2 au-dela de R200, puis sans P2')
for lab, keep in (('sans A2 hors R200', lambda zz, p: not (zz == 'A2' and p['vir'] == 0)), ('sans P2', lambda zz, p: zz != 'P2')):
    out = []
    for n0, vx, vy, r in res:
        if {'G1', 'G2'} & {vx, vy}: continue
        A = np.array([[p[vx], p[vy]] for zz, p in P if zz[0] == 'A' and keep(zz, p)]); Q = np.array([[p[vx], p[vy]] for zz, p in P if zz[0] == 'P' and keep(zz, p)])
        b = 10 ** 9
        for sx, sy in itertools.product((1, -1), repeat=2):
            ax, ay, px, py = sx * A[:, 0], sy * A[:, 1], sx * Q[:, 0], sy * Q[:, 1]
            b = min(b, int(((px >= ax.min()) & (py >= ay.min())).sum()), int(((ax <= px.max()) & (ay <= py.max())).sum()))
        out.append((b, vx, vy))
    out.sort(); print(f'  {lab} : {out[:5]}')
