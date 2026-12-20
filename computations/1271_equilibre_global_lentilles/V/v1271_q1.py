# v1271_q1.py -- reproduction de l'exemple de la note (Vf=200, R=1 Mpc, M=30 Mb, E=1.5 Mb Vf^2, 3 eV)
import sys, time, importlib
import numpy as np
v_dir = '/home/claude/dossiers/1271_equilibre_global_lentilles/V/'
sys.path.insert(0, v_dir)
import v1271_core as C
importlib.reload(C)
v_out = open(v_dir + 'v1271_q1_out.txt', 'w')
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); v_out.write(s + '\n'); v_out.flush()

P = C.v_params(200.0, 3.0, R_kpc=1000.0)
pr('Mb [Msun] = %.5e  rM = %.6f kpc  L = %.6f  alpha=%.6f  lam=%.8f  ds_coef=%.8f' %
   (P['Mb_sun'], P['rM_kpc'], P['L'], P['alpha'], P['lam'], P['ds_coef']))
pr('flux algebrique M_alg(R)/Mb = %.4f' % C.v_Malg(P))
pr('terme de surface lam L Q_L^2 = %.4e' % (P['lam'] * P['L'] * (30 / P['L'] ** 2) ** 2))

res = {}
for N in (2048, 4096, 8192, 16384):
    t0 = time.time()
    B = C.v_Branch(P, N, 30.0)
    t = B.t_for_E(1.5, lo=0.1, hi=0.3)
    o = B.sol(t); dg = C.v_diag(o, P, B.G)
    Em = B.emin(); chk = B.emin_check(1e-3)
    Vc300 = C.v_Vc(o, P, B.G, 300.0)[0]
    Vl300 = C.v_Vloi(P, 300.0)[0]
    exc = (1.5 - Em) / 30.0
    t300 = B.t_for_rf(300.0, lo=0.02, hi=0.15)
    o3 = B.sol(t300); dg3 = C.v_diag(o3, P, B.G)
    exc300 = (o3['E'] - Em) / 30.0
    sig300 = np.sqrt(t300) * 200.0
    res[N] = (t, dg['rf_kpc'], dg['Mc_over_M'], Vc300, Em, exc, exc300, sig300, dg3['Mc_over_M'])
    pr('N=%5d : t=%.9f rf=%.5f kpc Mc/M=%.8f Vc300=%.4f (loi %.3f) Emin=%.7f [E(t=1e-3)-Emin=%.1e, bord froid x_e=%.3f -> %.1f kpc] exces=%.6f | rf=300: t=%.6f exces=%.6f sigma=%.3f Mc/M=%.5f | B(R)=%.6f masse=%.10f Mc=%.6f  [%.1fs]' %
       (N, t, dg['rf_kpc'], dg['Mc_over_M'], Vc300, Vl300, Em, chk, B.cold['xe'], B.cold['xe'] * P['rM_kpc'], exc, t300, exc300, sig300, dg3['Mc_over_M'], dg['Bedge'], o['m'][-1], dg['Mc'], time.time() - t0))
    kT = t * P['m'] * P['Vf'] ** 2 / C.v_kB
    pr('     T = %.5f mK, sqrt(kT/m)=%.3f km/s, capacite L^3/3*ds = %.4f Mb, rM/sqrt(ds)=%.2f kpc, part thermique ds xf^2/(3Qf)=%.4f %%' %
       (kT * 1e3, np.sqrt(t) * 200, P['L'] ** 3 / 3 * o['ds'], P['rM_kpc'] / np.sqrt(o['ds']),
        100 * o['ds'] * (dg['rf_kpc'] / P['rM_kpc']) ** 3 / 3 / C.v_mass_at(o, B.G, dg['rf_kpc'] / P['rM_kpc'])[0]))
    # profil pour la figure de la note
    if N == 16384:
        rr = np.array([10, 50, 100, 131.18, 200, 300, 400, 600, 800, 1000.0])
        pr('     Vc(r):', ' '.join('%g:%.1f' % (r, v) for r, v in zip(rr, C.v_Vc(o, P, B.G, rr))))

Ns = sorted(res)
note = dict(t=0.17705818, rf=131.177, McM=0.363951, Vc300=139.1, Emin=-2.75470, exc=0.14182, exc300=0.01116, sig=49.40, McM300=0.8501)
keys = ['t', 'rf', 'McM', 'Vc300', 'Emin', 'exc', 'exc300', 'sig', 'McM300']
pr('\nComparaison a la note (N le plus fin = %d) :' % Ns[-1])
for i, k in enumerate(keys):
    v = res[Ns[-1]][i]; v2 = res[Ns[-2]][i]
    pr('  %-7s V=%.8g  (N/2: %.8g)  note=%.8g  ecart rel=%.2e' % (k, v, v2, note[k], v / note[k] - 1))
v_out.close()
