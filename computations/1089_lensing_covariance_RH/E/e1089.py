# Study 1089, E: weak lensing (Brouwer et al. 2021, KiDS-1000 isolated lenses, Fig. 3, four stellar-mass bins)
# with the full covariance. Models: law alone; GKR with charge exhaustion for R_H = infinity and R_H = 2.2 Mpc.
import sys, os, json, glob
import numpy as np

D = sys.argv[1] if len(sys.argv) > 1 else 'data/astro/content/06_lensing_brouwer_mistele/brouwer'
OUT = os.path.dirname(os.path.abspath(__file__))
G = 4.30091e-6                       # kpc (km/s)^2 / Msun
a0 = 1.132e-10*3.0857e19/1e6         # (km/s)^2 / kpc
LOGM = [10.14, 10.57, 10.78, 10.96]  # mean log10 M_gal (stars + cold gas), B21
REX_INF = [228., 309., 490., 939.]   # kpc, R_H infinite (study 1070, V)
REX_FIN = [193., 263., 371., 550.]   # kpc, R_H = 2.2 Mpc (study 1070, V)
REX_R200 = [112., 163., 266., 518.]  # kpc, charge limited to R200 (study 1069)
RH = 2200.0

# ---------- data
def load_bins():
    prof = []
    for k in range(1, 5):
        a = np.loadtxt(os.path.join(D, f'Fig-3_Lensing-rotation-curves_Massbin-{k}.txt'), comments='#')
        prof.append(dict(R=a[:, 0]*1e3, esd=a[:, 1]/a[:, 4], err=a[:, 3]/a[:, 4]))   # R in kpc
    c = np.loadtxt(os.path.join(D, 'Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt'), comments='#')
    mins = sorted(set(c[:, 0])); radii = sorted(set(np.round(c[:, 2], 8)))
    nR = len(radii); N = 4*nR; C = np.zeros((N, N))
    ri = {r: i for i, r in enumerate(radii)}; mi = {m: i for i, m in enumerate(mins)}
    for row in c:
        i = mi[row[0]]*nR + ri[round(row[2], 8)]; j = mi[row[1]]*nR + ri[round(row[3], 8)]
        C[i, j] = row[4]/row[6]
    return prof, C, nR

# ---------- models: enclosed 3D mass M(<r) on a log grid, projected to ESD
r = np.geomspace(1.0, 2.0e4, 4000)    # kpc
def M_law(Mb, Delta=0.0):
    gb = G*Mb/r**2 + Delta
    x = gb/a0
    # law: g = gb + psi, psi solves U1'(p) - p = gb; closed form of note v21.2: b = 2 a0 t^2 (2-t)/(1-t), q = a0 t (2-t)
    lo = np.zeros_like(x); hi = np.full_like(x, 1.0 - 1e-15)
    for _ in range(80):
        mid = 0.5*(lo + hi); big = 2*mid**2*(2 - mid)/(1 - mid) > x
        hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    t = 0.5*(lo + hi)
    q = a0*t*(2 - t)
    g = G*Mb/r**2 + q + (0.0 if Delta == 0 else Delta)   # total field (baryons + charge); Delta adds the raised field
    return r**2*g/G
def M_gkr(Mb, rex, Delta=0.0):
    M = M_law(Mb, Delta)
    Mex = np.interp(rex, r, M)
    return np.where(r <= rex, M, Mex)
def esd(Mr, Rk):
    # shells: dM_i at r_i; fraction of a shell of radius s inside a cylinder of radius R: 1 - sqrt(1 - R^2/s^2) for s > R, 1 otherwise
    dM = np.diff(np.concatenate([[0.0], Mr])); s = r
    out = []
    for R in Rk:
        f = np.where(s > R, 1 - np.sqrt(np.clip(1 - (R/s)**2, 0, 1)), 1.0)
        M2 = np.sum(dM*f)
        h = 1e-3*R
        fp = np.where(s > R + h, 1 - np.sqrt(np.clip(1 - ((R + h)/s)**2, 0, 1)), 1.0)
        fm = np.where(s > R - h, 1 - np.sqrt(np.clip(1 - ((R - h)/s)**2, 0, 1)), 1.0)
        dM2 = (np.sum(dM*fp) - np.sum(dM*fm))/(2*h)
        Sbar = M2/(np.pi*R**2); Sig = dM2/(2*np.pi*R)
        out.append((Sbar - Sig)/1e6)          # Msun/kpc^2 -> Msun/pc^2
    return np.array(out)

def Mc_dom(Mb, rex, Delta=0.0):
    return np.interp(rex, r, M_law(Mb, Delta)) - Mb

def chi2(pred, prof, C, nR, rmin, rmax):
    idx = []; res = []
    for k in range(4):
        for i, R in enumerate(prof[k]['R']):
            if rmin <= R < rmax: idx.append(k*nR + i); res.append(prof[k]['esd'][i] - pred[k][i])
    Cs = C[np.ix_(idx, idx)]; res = np.array(res)
    return float(res @ np.linalg.solve(Cs, res)), len(idx)
def chi2_bin(pred, prof, C, nR, k, rmin, rmax):
    idx = [k*nR + i for i, R in enumerate(prof[k]['R']) if rmin <= R < rmax]
    res = np.array([prof[k]['esd'][i] - pred[k][i] for i, R in enumerate(prof[k]['R']) if rmin <= R < rmax])
    return float(res @ np.linalg.solve(C[np.ix_(idx, idx)], res))

if __name__ == '__main__':
    prof, C, nR = load_bins()
    out = {'n_radii': nR}
    for dm in (0.0, -0.1, 0.1):
        preds = {}
        for name in ('law', 'gkr_RHinf', 'gkr_RHfin', 'gkr_R200'):
            P = []
            for k in range(4):
                Mb = 10**(LOGM[k] + dm)
                if name == 'law': Mr = M_law(Mb)
                elif name == 'gkr_RHinf': Mr = M_gkr(Mb, REX_INF[k])
                elif name == 'gkr_R200': Mr = M_gkr(Mb, REX_R200[k])
                else:
                    Md = Mc_dom(Mb, REX_INF[k])                  # domain charge (fixed by the R_H = inf budget)
                    Delta = G*Md/(2*RH**2)
                    Mr = M_gkr(Mb, REX_FIN[k], Delta)
                P.append(esd(Mr, prof[k]['R']))
            preds[name] = P
        res = {}
        for name, P in preds.items():
            res[name] = {rng: dict(zip(('chi2', 'n'), chi2(P, prof, C, nR, *lim)))
                         for rng, lim in (('A_lt300', (0, 300)), ('B_300_1000', (300, 1000)), ('AB_lt1000', (0, 1000)))}
            res[name]['per_bin_A'] = [chi2_bin(P, prof, C, nR, k, 0, 300) for k in range(4)]
            res[name]['per_bin_B'] = [chi2_bin(P, prof, C, nR, k, 300, 1000) for k in range(4)]
        out[f'dlogM={dm:+.1f}'] = res
        if dm == 0.0:
            out['predictions_nominal'] = {n: [p.tolist() for p in P] for n, P in preds.items()}
            out['data'] = [dict(R=p['R'].tolist(), esd=p['esd'].tolist(), err=p['err'].tolist()) for p in prof]
            out['Mc_dom'] = [Mc_dom(10**LOGM[k], REX_INF[k]) for k in range(4)]
    json.dump(out, open(os.path.join(OUT, 'e1089.json'), 'w'), indent=1)
    for key in ('dlogM=+0.0', 'dlogM=-0.1', 'dlogM=+0.1'):
        print(key)
        for name, v in out[key].items():
            print(f"  {name:10s} A: {v['A_lt300']['chi2']:7.1f}/{v['A_lt300']['n']}  B: {v['B_300_1000']['chi2']:7.1f}/{v['B_300_1000']['n']}  A+B: {v['AB_lt1000']['chi2']:7.1f}  binsA {[round(x,1) for x in v['per_bin_A']]} binsB {[round(x,1) for x in v['per_bin_B']]}")
    print('M_c,dom', ['%.2e' % m for m in out['Mc_dom']])
