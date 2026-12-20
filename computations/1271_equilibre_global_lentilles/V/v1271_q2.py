# v1271_q2.py -- cas realistes : M = f M_alg(R), excess e fixe ; rf, Mc/M, Vc/Vloi, e90, e(rf=300)
# usage : definir v_cases = [(Vf, mc2, 'rta'|'1Mpc', f), ...] et v_tag avant exec.
import sys, time, importlib, json
import numpy as np
v_dir = '/home/claude/dossiers/1271_equilibre_global_lentilles/V/'
sys.path.insert(0, v_dir)
import v1271_core as C
importlib.reload(C)
from scipy.optimize import brentq

v_N = globals().get('v_N', 2048)
v_E_LIST = [0.003, 0.01, 0.02, 0.05, 0.1, 0.18]
v_RR = np.array([100.0, 200.0, 300.0, 500.0, 1000.0])
v_out = open(v_dir + 'v1271_q2_%s_out.txt' % v_tag, 'w')
v_json = []
def pr(s):
    print(s); v_out.write(s + '\n'); v_out.flush()

def ratio_min(B, o, rlim):
    P = B.P
    r = np.concatenate([np.geomspace(1.0, rlim, 400)])
    r = r[r <= P['R_kpc'] * (1 + 1e-12)]
    return np.min(C.v_Vc(o, P, B.G, r) / C.v_Vloi(P, r))

def cold_obj(B):
    c = B.cold
    o = C.v_eval(c['m'], B.P, B.G, 0.0, False); o['m'] = c['m']; o['t'] = 0.0; o['M'] = B.M
    return o

def find_lo(B, cond, lo=2e-3):
    """plus petite temperature exploitable : on part de lo et on verifie cond(lo)"""
    return lo

for (Vf, mc2, Rmode, f) in v_cases:
    t0 = time.time()
    P = C.v_params(Vf, mc2, R_ta=(Rmode == 'rta'), R_kpc=(None if Rmode == 'rta' else 1000.0))
    Malg = C.v_Malg(P)
    M = f * Malg
    B = C.v_Branch(P, v_N, M)
    Em = B.emin()
    oc = cold_obj(B)
    pr('=== Vf=%g km/s, mc2=%g eV, R=%s (%.1f kpc, L=%.3f), f=%g : M_alg=%.4f Mb, M=%.4f Mb, Mb=%.4e Msun, E_min=%.7f Mb Vf^2, bord froid=%.1f kpc' %
       (Vf, mc2, Rmode, P['R_kpc'], P['L'], f, Malg, M, P['Mb_sun'], Em, B.cold['xe'] * P['rM_kpc']))
    rc = C.v_Vc(oc, P, B.G, v_RR[v_RR <= P['R_kpc'] + 1e-9]) / C.v_Vloi(P, v_RR[v_RR <= P['R_kpc'] + 1e-9])
    pr('  froid (e=0): Vc/Vloi a %s kpc = %s' % (list(v_RR[v_RR <= P['R_kpc'] + 1e-9].astype(int)), ' '.join('%.3f' % x for x in rc)))
    # fonction e(t)
    ef = lambda t: (B.E(t) - Em) / M
    tlo = 2e-3
    elo = ef(tlo)
    pr('  e(t=%.0e) = %.3e' % (tlo, elo))
    rows = []
    for e in v_E_LIST:
        try:
            if elo > e:
                raise ValueError('e < e(tlo)')
            t = np.exp(brentq(lambda lt: ef(np.exp(lt)) - e, np.log(tlo), np.log(5.0), xtol=1e-10, rtol=1e-10))
        except ValueError as ex:
            pr('  e=%.3f : echec (%s)' % (e, ex)); continue
        o = B.sol(t); dg = C.v_diag(o, P, B.G)
        rr = v_RR[v_RR <= P['R_kpc'] + 1e-9]
        rat = C.v_Vc(o, P, B.G, rr) / C.v_Vloi(P, rr)
        pr('  e=%.3f t=%.5f sigma=%.1f km/s rf=%.1f kpc Mc/M=%.4f  Vc/Vloi[%s]= %s  min(<=300)=%.3f min(<=1000)=%.3f' %
           (e, t, np.sqrt(t) * Vf, dg['rf_kpc'], dg['Mc_over_M'], ','.join(str(int(x)) for x in rr), ' '.join('%.3f' % x for x in rat),
            ratio_min(B, o, 300.0), ratio_min(B, o, 1000.0)))
        rows.append(dict(e=e, t=t, rf=dg['rf_kpc'], McM=dg['Mc_over_M'], rat=list(rat)))
    # e90
    res90 = {}
    for rlim in (300.0, 1000.0):
        g = lambda t: ratio_min(B, B.sol(t), rlim) - 0.9
        gc = ratio_min(B, oc, rlim) - 0.9
        if gc < 0:
            res90[rlim] = None
            pr('  e90(<=%d kpc): aucun (meme l etat froid donne min Vc/Vloi = %.3f)' % (rlim, gc + 0.9)); continue
        if g(tlo) < 0:
            res90[rlim] = ('<', elo); pr('  e90(<=%d): < e(tlo)=%.3e' % (rlim, elo)); continue
        thi = 0.05
        while g(thi) > 0 and thi < 5:
            thi *= 2
        if g(thi) > 0:
            res90[rlim] = ('>', ef(thi)); pr('  e90(<=%d): > %.3f' % (rlim, ef(thi))); continue
        t90 = np.exp(brentq(lambda lt: g(np.exp(lt)), np.log(tlo), np.log(thi), xtol=1e-8))
        res90[rlim] = ef(t90)
        dg = C.v_diag(B.sol(t90), P, B.G)
        pr('  e90(<=%d kpc) = %.4f  (t=%.5f, sigma=%.1f km/s, rf=%.1f kpc, Mc/M=%.3f)' % (rlim, res90[rlim], t90, np.sqrt(t90) * Vf, dg['rf_kpc'], dg['Mc_over_M']))
    # rf = 300
    try:
        rflo = C.v_diag(B.sol(tlo), P, B.G)['rf_kpc']
        if rflo < 300:
            raise ValueError('rf(tlo)=%.1f < 300' % rflo)
        thi = 0.05
        while C.v_diag(B.sol(thi), P, B.G)['rf_kpc'] > 300 and thi < 5:
            thi *= 2
        t3 = np.exp(brentq(lambda lt: C.v_diag(B.sol(np.exp(lt)), P, B.G)['rf_kpc'] - 300.0, np.log(tlo), np.log(thi), xtol=1e-10))
        e3 = ef(t3)
        o3 = B.sol(t3); dg3 = C.v_diag(o3, P, B.G)
        rr = v_RR[v_RR <= P['R_kpc'] + 1e-9]
        rat3 = C.v_Vc(o3, P, B.G, rr) / C.v_Vloi(P, rr)
        pr('  rf=300 kpc : e=%.4f t=%.5f sigma=%.1f km/s Mc/M=%.3f Vc/Vloi=%s' % (e3, t3, np.sqrt(t3) * Vf, dg3['Mc_over_M'], ' '.join('%.3f' % x for x in rat3)))
    except Exception as ex:
        e3 = None; pr('  rf=300 : %s' % ex)
    pr('  [%.0f s]' % (time.time() - t0))
    v_json.append(dict(Vf=Vf, mc2=mc2, R=Rmode, f=f, M=M, Malg=Malg, Emin=Em, rows=rows,
                       e90_300=res90.get(300.0), e90_1000=res90.get(1000.0), e_rf300=e3))
    json.dump(v_json, open(v_dir + 'v1271_q2_%s.json' % v_tag, 'w'), indent=1, default=str)
v_out.close()
