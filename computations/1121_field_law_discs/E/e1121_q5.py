"""1121 / E -- Q5: per-galaxy fits, local law vs field law (sheet, calibrated c(Y)), fixed and free M/L."""
import sys
sys.argv = ["x"]
src = open("/home/claude/gkr/dossier_1121/E/e1121_sparc.py").read().split('if __name__ == "__main__":')[0]
exec(src)
from scipy.optimize import minimize
M = read_master(); res = []
def model_v(d, m, ud, ub, field, Sg):
    R, V, eV, vg, vd, vb, SBd, SBb = d.T
    vb2 = vg*np.abs(vg) + ud*vd*np.abs(vd) + ub*vb*np.abs(vb)
    gb = np.maximum(vb2, 1e-6)/R
    g = nu(gb)*gb
    if field:
        Sig = ud*SBd*1e6 + Sg
        Y = 2*np.pi*G*Sig/gb
        c = np.clip(0.62+0.2*np.log(np.maximum(Y,1e-3)), 0.35, 0.85)
        g = g*10**(c*np.log10(nu(gb*np.sqrt(1+Y**2))/nu(gb)))
    return np.sqrt(g*R)
for n, m in M.items():
    if m["Q"] > 2 or m["inc"] < 30: continue
    try: d = np.loadtxt(f"{DATA}/rotmod/{n}_rotmod.dat", comments="#")
    except OSError: continue
    if d.ndim < 2 or len(d) < 5: continue
    hasb = np.any(d[:,5] > 0); Sg = gas_sigma(d, 1.33*m["MHI"])
    row = [n, len(d), hasb]
    for field in (False, True):
        chi_fix = np.sum((model_v(d,m,0.5,0.7,field,Sg)-d[:,1])**2/d[:,2]**2)
        def f(p):
            ud, ub = 10**p[0], 10**p[1]
            return np.sum((model_v(d,m,ud,ub,field,Sg)-d[:,1])**2/d[:,2]**2) + ((p[0]-np.log10(0.5))/0.1)**2 + (((p[1]-np.log10(0.7))/0.1)**2 if hasb else 0)
        o = minimize(f, [np.log10(0.5), np.log10(0.7)], method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-3))
        row += [chi_fix, o.fun, 10**o.x[0]]
    res.append(row)
A = np.array([r[1:] for r in res], float); N = A[:,0]; hb = A[:,1].astype(bool)
cl_fix, cl_free, ud_l, cf_fix, cf_free, ud_f = A[:,2], A[:,3], A[:,4], A[:,5], A[:,6], A[:,7]
lines=[f"Q5: {len(res)} galaxies"]
for lab, mk in (("all", np.ones(len(res),bool)), ("bulgeless", ~hb), ("with bulge", hb)):
    lines.append(f" [{lab}] median chi2_nu: local fixed {np.median(cl_fix[mk]/N[mk]):.2f}, field fixed {np.median(cf_fix[mk]/N[mk]):.2f} | local Ufree {np.median(cl_free[mk]/(N[mk]-1)):.2f}, field Ufree {np.median(cf_free[mk]/(N[mk]-1)):.2f}")
    d1 = cf_fix[mk]-cl_fix[mk]; d2 = cf_free[mk]-cl_free[mk]
    lines.append(f"     field better (dchi2<-4) / worse (>4): fixed {np.sum(d1<-4)}/{np.sum(d1>4)}, Ufree {np.sum(d2<-4)}/{np.sum(d2>4)};  sum dchi2 fixed {d1.sum():.0f}, Ufree {d2.sum():.0f}")
    lines.append(f"     median fitted U_disk: local {np.median(ud_l[mk]):.2f}, field {np.median(ud_f[mk]):.2f}")
print("\n".join(lines)); open(f"{OUT}/out_e1121_q5.txt","w").write("\n".join(lines)+"\n")
