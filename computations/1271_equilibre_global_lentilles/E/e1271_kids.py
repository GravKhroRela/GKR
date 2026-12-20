# Dossier 1271, E : lentilles KiDS-1000 (Brouwer et al. 2021, fig. 3) face aux profils d'équilibre global.
# M0 = loi sans bord (baryons ponctuels, jusqu'à 30 Mpc), M_b libre par tranche ; équilibre : M = M_alg(r_ta), même excès e dans les 4 tranches.
M_EV = globals().get('M_EV_SET', 3.0)   # masse du boson (eV), fixée avant exec par M_EV_SET
exec(open('/home/claude/dossiers/1271_equilibre_global_lentilles/E/e1271_lib.py').read())
import os, json, time, itertools
from scipy.optimize import minimize
os.makedirs('e1271', exist_ok=True)
DIR = '/home/claude/gkr/data/astro/content/06_lensing_brouwer_mistele/brouwer/'
KMS_KPC_GYR = 1.0227121650537077
def r_ta(Vf): return 2*np.sqrt(2)/np.pi*Vf*KMS_KPC_GYR*13.8
def Vf_of(Mb): return (G*Mb*Msun*a0)**0.25/1e3

# ---- données
R = None; ESD = []
for k in range(1, 5):
    A = np.loadtxt(DIR + f'Fig-3_Lensing-rotation-curves_Massbin-{k}.txt', comments='#')
    R = A[:, 0]*1e3; ESD.append(A[:, 1]/A[:, 4])
ESD = np.array(ESD); nR = R.size
C = np.zeros((4*nR, 4*nR))
cm = np.loadtxt(DIR + 'Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt', comments='#')
mins = np.unique(cm[:, 0]); Ru = np.unique(cm[:, 2])
for row in cm:
    i = np.argmin(abs(mins - row[0]))*nR + np.argmin(abs(Ru - row[2]))
    j = np.argmin(abs(mins - row[1]))*nR + np.argmin(abs(Ru - row[3]))
    C[i, j] = row[4]/row[6]
sel1 = R <= 1500.0
sel = np.concatenate([sel1]*4)
Ci = np.linalg.inv(C[np.ix_(sel, sel)])
def chi2(model):            # model : tableau (4, nR) en Msun/pc^2
    r = (ESD - model)[:, sel1].ravel()
    return float(r @ Ci @ r)

# ---- projection d'une densité sphérique (Msun/kpc^3 sur une grille r), nulle au-delà de rmax
def dsigma_sph(rg, rho, Rk):
    M3 = np.concatenate([[0], np.cumsum(0.5*(4*np.pi*rg[1:]**2*rho[1:] + 4*np.pi*rg[:-1]**2*rho[:-1])*np.diff(rg))])
    out = []
    for Rr in Rk:
        if Rr >= rg[-1]: out.append(0.0); continue
        u = np.linspace(0, np.arccosh(rg[-1]/Rr), 4000)
        rr = Rr*np.cosh(u)
        rh = np.interp(rr, rg, rho)
        Sig = 2*np.trapezoid(rh*Rr*np.cosh(u), u)
        mm = rg > Rr
        w = 4*np.pi*rg[mm]**2*rho[mm]*(1 - np.sqrt(1 - (Rr/rg[mm])**2))
        Mcyl = np.interp(Rr, rg, M3) + np.trapezoid(w, rg[mm])
        out.append((Mcyl/(np.pi*Rr**2) - Sig)/1e6)
    return np.array(out)

# ---- M0 : loi sans bord, baryons ponctuels
def esd_M0(Mb):
    Vf = Vf_of(Mb); rM = (Vf*1e3)**2/a0/kpc
    rg = np.logspace(np.log10(0.5), np.log10(3e4), 1500); x = rg/rM
    QA = np.array([Finv(1.0/xx**2) for xx in x])
    Mch = Mb*x*x*QA
    rho = np.gradient(Mch, rg)/(4*np.pi*rg**2)
    return dsigma_sph(rg, np.maximum(rho, 0), R) + Mb/(np.pi*R**2)/1e6
def chi2_M0(lm):
    return chi2(np.array([esd_M0(10**l) for l in lm]))
r0 = minimize(chi2_M0, [10.3, 10.8, 10.9, 11.1], method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-4))
lM0 = r0.x; X0 = r0.fun
L = [f"M0 (loi sans bord, baryons ponctuels, M_b libre) : chi2 = {X0:.2f} (N = {sel.sum()}), log M_b = " + " ".join(f"{l:.3f}" for l in lM0) + "  [1269 : 141,6 ; 10,32 10,79 10,93 11,12]"]
print(L[-1], flush=True)

# ---- équilibre global
EXC = [0.003, 0.01, 0.02, 0.05, 0.1, 0.18]
OFF = [0.0]          # M_b fixé au meilleur ajustement de M0 (coût de calcul) ; réajustement local séparé
table = {}          # (bin, off, e) -> esd
info = {}
t0 = time.time()
for kb in range(4):
    for off in OFF:
        Mb = 10**(lM0[kb] + off); Vf = Vf_of(Mb)
        a = 5.0*(Vf/200.0)**2
        g = Galaxie(Vf, M_EV, r_ta(Vf), a_kpc=a)
        M = g.M_alg()
        br, trou = g.branche2(M, t_hi=0.8, t_lo=1e-5, n=30)
        for e in EXC:
            st = g.etat_excès(br, M, e)
            if st is None: continue
            rg = np.concatenate([np.linspace(0.05, 1.0, 50), np.logspace(0, np.log10(g.L), 3000)[1:]])*g.rM
            xg = rg/g.rM
            Y, H = st['sol'].sol(xg); d, _ = g.densv(H)
            rho = g.Mb*d/(4*np.pi*g.rM**3)
            esd = dsigma_sph(rg, rho, R) + g.Mb*R**2/(np.pi*(a**2 + R**2)**2)/1e6
            table[(kb, off, e)] = esd
            info[(kb, off, e)] = (st['rf_kpc'], st['Mc_frac'], np.sqrt(st['t'])*Vf)
        print(f"   trou de la branche : {trou}", flush=True)
        print(f"tranche {kb+1} décalage {off:+.2f} : V_f = {Vf:.1f} km/s, r_ta = {g.R_kpc:.0f} kpc, M = {M:.1f} M_b ({time.time()-t0:.0f} s)", flush=True)

L.append(f"Équilibre global, m = {M_EV} eV, M = M_alg(r_ta), baryons de Plummer a = 5 kpc (V_f/200)^2 ; M_b par tranche sur la grille log M_b(M0) + {OFF}")
best = {}
for e in EXC:
    xs = []
    for combo in itertools.product(range(len(OFF)), repeat=4):
        keys = [(kb, OFF[combo[kb]], e) for kb in range(4)]
        if not all(k in table for k in keys): continue
        xs.append((chi2(np.array([table[k] for k in keys])), combo))
    if not xs: L.append(f"  e = {e}: pas d'état"); continue
    x2, combo = min(xs)
    rfs = [info[(kb, OFF[combo[kb]], e)] for kb in range(4)]
    best[e] = (x2, combo)
    L.append(f"  e = {e:5.3f} : chi2 = {x2:7.2f}  Δchi2/M0 = {x2 - X0:+7.2f}  décalages = " + " ".join(f"{OFF[c]:+.2f}" for c in combo)
             + " ; r_f (kpc) = " + " ".join(f"{r[0]:.0f}" for r in rfs) + " ; M_c/M = " + " ".join(f"{r[1]:.2f}" for r in rfs)
             + " ; sqrt(kT/m) = " + " ".join(f"{r[2]:.0f}" for r in rfs) + " km/s")
txt = "\n".join(L); open(f'e1271/kids_{M_EV}eV_out.txt', 'w').write(txt + "\n"); print(txt)
np.savez(f'e1271/kids_{M_EV}eV_esd.npz', R=R, ESD=ESD, **{f"b{k[0]}_o{k[1]:+.2f}_e{k[2]}": v for k, v in table.items()})
