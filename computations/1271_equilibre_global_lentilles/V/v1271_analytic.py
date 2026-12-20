# v1271_analytic.py -- controles des resultats analytiques de V (seuil de condensation totale, f=1)
# Resultat [D] : si rho_sat(T) <= min rho_froid = rho_froid(R), f_T est constante sur tout le profil froid,
# donc le minimiseur de J_T est le profil froid ; E - E_min = (3/2) P_sat(T) |Omega| exactement.
# Seuil t* : d_s(t*) = d_froid(L) ; e* = zeta(5/2)/(2 zeta(3/2)) * t* d_s(t*) L^3 / M.
import sys, importlib
import numpy as np
from scipy.optimize import brentq
v_dir = '/home/claude/dossiers/1271_equilibre_global_lentilles/V/'
sys.path.insert(0, v_dir)
import v1271_core as C; importlib.reload(C)
out = open(v_dir + 'v1271_analytic_out.txt', 'w')
def pr(s):
    print(s); out.write(s + '\n'); out.flush()
for (Vf, mc2, Rmode) in [(200., 3., 'rta'), (200., 3., '1Mpc'), (120., 3., 'rta'), (200., 2.5, 'rta'), (200., 2.5, '1Mpc'), (120., 3., '1Mpc')]:
    P = C.v_params(Vf, mc2, R_ta=(Rmode == 'rta'), R_kpc=(None if Rmode == 'rta' else 1000.))
    M = C.v_Malg(P)
    B = C.v_Branch(P, 2048, M)
    Em = B.emin()
    dL = (B.cold['m'][-1] - B.cold['m'][-2]) / B.G['dV'][-1]
    L = P['L']
    bL = C.v_bfun(L, P['alpha']); QA = C.v_Finv(bL)[0]
    # densite de la loi au bord : d_A = (x^2 Q_A)'/x^2, derivee numerique
    h = 1e-4 * L
    mA = lambda x: x * x * C.v_Finv(C.v_bfun(x, P['alpha']))[0]
    dA = (mA(L + h) - mA(L - h)) / (2 * h) / L ** 2
    ts = (dL / P['ds_coef']) ** (2 / 3)
    es = C.v_Z52 / (2 * C.v_Z32) * ts * P['ds_coef'] * ts ** 1.5 * L ** 3 / M
    ts_dm = (1 / (P['ds_coef'] * L ** 2)) ** (2 / 3)   # MOND profond : d_A ~ 1/L^2
    # numerique : e(t*) et rayon du coeur juste au-dessus / au-dessous
    e_num = (B.E(ts) - Em) / M
    rf_lo = C.v_diag(B.sol(0.98 * ts), P, B.G)['rf_kpc']
    rf_hi = C.v_diag(B.sol(1.05 * ts), P, B.G)['rf_kpc']
    kTs = ts * P['m'] * P['Vf'] ** 2 / C.v_kB
    pr('Vf=%g mc2=%g R=%s (L=%.2f, M=%.2f Mb): d_froid(L)=%.4e d_A(L)=%.4e 1/L^2=%.4e | t*=%.5f (MOND prof. %.5f) kT*=%.3f mK sigma*=%.1f km/s | e*(formule)=%.5f e(t*) num=%.5f | rf(0.98 t*)=%.0f rf(1.05 t*)=%.0f kpc (R=%.0f)' %
       (Vf, mc2, Rmode, L, M, dL, dA, 1 / L ** 2, ts, ts_dm, kTs * 1e3, np.sqrt(ts) * Vf, es, e_num, rf_lo, rf_hi, P['R_kpc']))
out.close()
