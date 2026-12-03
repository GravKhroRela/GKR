"""931 E — runs CLASS (copie modifiée, patch_lvdm.py) : référence, runs amplifiés en Y, variantes.
Écrit e931_resultats.txt. Usage : python e_931_runs.py <binaire class> <ini de base> <répertoire Planck> <répertoire de travail>"""
import numpy as np, os, subprocess, sys, re
from scipy.interpolate import interp1d
CLASS, INI, P, WD = sys.argv[1:5]
os.makedirs(WD, exist_ok=True)
base = [l for l in open(INI) if not l.split('=')[0].strip() in ('root','format','l_max_scalars','z_pk') and 'verbose' not in l]
H0 = 67.32117/2.99792458e5  # Mpc^-1
def run(tag, env):
    ini = os.path.join(WD, tag+'.ini')
    open(ini, 'w').write(''.join(base)+f"root = {os.path.join(WD, tag)}_\nformat = camb\nfourier_verbose = 1\nl_max_scalars = 2600\nz_pk = 0, 0.5\n")
    e = dict(os.environ); [e.pop(k, None) for k in list(e) if k.startswith('LVDM_')]
    e.update({k: repr(v) for k, v in env.items()})
    out = subprocess.run([CLASS, ini], capture_output=True, text=True, env=e)
    if out.returncode: raise RuntimeError(tag+out.stdout[-500:]+out.stderr[-500:])
    s8 = [float(x) for x in re.findall(r'sigma8=([0-9.eE+-]+)', out.stdout)]
    cl = np.loadtxt(os.path.join(WD, tag+'_00_cl_lensed.dat'))
    clu = np.loadtxt(os.path.join(WD, tag+'_00_cl.dat'))
    pk = np.loadtxt(os.path.join(WD, tag+'_00_z1_pk.dat'))
    return dict(cl=cl, clu=clu, pk=pk, s8=s8)
files = {'TT': ('PowerSpect_CMB-TT-binned_R3.01.txt', 1), 'TE': ('PowerSpect_CMB-TE-binned_R3.02.txt', 4), 'EE': ('PowerSpect_CMB-EE-binned_R3.02.txt', 2)}
dat = {s: np.loadtxt(os.path.join(P, f)) for s, (f, _) in files.items()}
def chi2(r):
    L = r['cl'][:, 0]; tot = 0
    for s, (f, col) in files.items():
        d = dat[s]; th = interp1d(L, r['cl'][:, col])(d[:, 0]); tot += np.sum(((d[:, 1]-th)/d[:, 2])**2)
    return tot
def compare(r, ref):
    m = (r['cl'][:, 0] >= 2) & (r['cl'][:, 0] <= 2500)
    out = {}
    for s, col in [('TT', 1), ('EE', 2)]:
        out[s] = np.max(np.abs(r['cl'][m, col]/ref['cl'][m, col]-1))
    te = r['cl'][m, 4]-ref['cl'][m, 4]; out['TE'] = np.max(np.abs(te)/np.sqrt(ref['cl'][m, 1]*ref['cl'][m, 2]))
    mu = (r['clu'][:, 0] >= 2) & (r['clu'][:, 0] <= 2500)
    out['pp'] = np.max(np.abs(r['clu'][mu, 5]/ref['clu'][mu, 5]-1))  # dd column (lensing potential)
    kk = r['pk'][:, 0]; sel = (kk > 1e-3) & (kk < 1)
    out['Pk'] = np.max(np.abs(r['pk'][sel, 1]/ref['pk'][sel, 1]-1))
    out['s8'] = r['s8'][0]/ref['s8'][0]-1 if r['s8'] and ref['s8'] else np.nan
    out['dchi2'] = chi2(r)-chi2(ref)
    return out
ref = run('ref', {})
std = run('std', {})   # binaire modifié sans LVDM : doit être identique à ref (il l'est par construction : même appel)
c2 = 0.02; boa = 0.5; B = 3*c2-1
cases = []
for Y in [1e-3, 1e-2, 1e-1]:
    cases.append((f'Y{Y:g}_PN', dict(LVDM_Y=Y, LVDM_CCHI2=c2, LVDM_BOA=boa, LVDM_B=B, LVDM_M2=0.0)))
cases.append(('Y0.01_boa0', dict(LVDM_Y=1e-2, LVDM_CCHI2=c2, LVDM_BOA=0.0, LVDM_B=0.0, LVDM_M2=0.0)))
cases.append(('Y0.01_M2', dict(LVDM_Y=1e-2, LVDM_CCHI2=c2, LVDM_BOA=boa, LVDM_B=B, LVDM_M2=1e3*H0**2)))
cases.append(('Y0_on', dict(LVDM_Y=0.0, LVDM_CCHI2=c2, LVDM_BOA=boa, LVDM_B=B, LVDM_M2=0.0)))
lines = ['chi2(ref) = %.3f ; sigma8(ref) = %s' % (chi2(ref), ref['s8'])]
for tag, env in cases:
    o = compare(run(tag, env), ref)
    lines.append(tag+'  '+'  '.join(f'{k}={v:.3e}' for k, v in o.items()))
    print(lines[-1], flush=True)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'e931_resultats.txt'), 'w').write('\n'.join(lines)+'\n')
print(lines[0])
