# Dossier 1271, E : cas réalistes. M = f M_alg(R), R = r_ta = (2 sqrt2/pi) V_f t0 (t0 = 13,8 Gyr) ou 1 Mpc ; excès e.
exec(open('/home/claude/dossiers/1271_equilibre_global_lentilles/E/e1271_lib.py').read())
import os, json, time
os.makedirs('e1271', exist_ok=True)
KMS_KPC_GYR = 1.0227121650537077     # 1 km/s = 1,0227 kpc/Gyr
def r_ta(Vf): return 2*np.sqrt(2)/np.pi*Vf*KMS_KPC_GYR*13.8
EXC = [0.003, 0.01, 0.02, 0.05, 0.1, 0.18]
RAY = [100, 200, 300, 500, 1000]

def ratio_min(g, sol, rmax):
    r = np.linspace(20.0, min(rmax, g.R_kpc), 300)
    return np.min(g.Vc_bvp(sol, r)/g.Vloi(r))

def e_seuil(g, br, M, crit):
    """Plus grand excès e pour lequel crit(sol) >= 0 sur la branche (interpolation linéaire en e)."""
    Emin = br[-1]['E']
    es = np.array([(b['E'] - Emin)/M for b in br]); cs = np.array([crit(b['sol']) for b in br])
    ok = cs >= 0
    if ok.all(): return f">{es.max():.3g}"
    if not ok.any(): return "aucun"
    # branche ordonnée en e décroissant ; premier passage de non-ok à ok
    k = np.argmax(ok)
    if k == 0: return f">{es[0]:.3g}"
    return float(np.interp(0.0, [cs[k-1], cs[k]], [es[k-1], es[k]]))

cas = [(200.0, 5.0, 3.0, r_ta(200.0), 0.5), (200.0, 5.0, 3.0, 1000.0, 1.0), (200.0, 5.0, 3.0, 1000.0, 0.5),
       (200.0, 5.0, 2.5, r_ta(200.0), 1.0), (120.0, 1.8, 3.0, r_ta(120.0), 1.0)]
# (V_f = 200, 3 eV, r_ta, f = 1 : calculé à part, e1271_cas_ref.py)
L = []; res = []
t0 = time.time()
for Vf, a, m, Rk, f in cas:
    g = Galaxie(Vf, m, Rk, a_kpc=a)
    M = f*g.M_alg()
    br, trou = g.branche2(M, t_hi=0.8, t_lo=1e-5, n=30)
    okb = all(b['ok'] for b in br)
    Emin = br[-1]['E']
    tete0 = f"   (trou de continuation en t : {trou})"
    tete = f"V_f={Vf:.0f} km/s (M_b={g.Mb:.3e}, a={a} kpc) m={m} eV R={Rk:.0f} kpc f={f} : M = {M:.2f} M_b (M_alg = {g.M_alg():.2f}) ; E_min = {Emin:.4f} ; branche ok {okb}"
    L.append(tete); L.append(tete0)
    s90_300 = e_seuil(g, br, M, lambda s: ratio_min(g, s, 300.0) - 0.9)
    s90_1000 = e_seuil(g, br, M, lambda s: ratio_min(g, s, 1000.0) - 0.9)
    rfs = np.array([b['rf_kpc'] for b in br]); es = np.array([(b['E'] - Emin)/M for b in br])
    e300 = float(np.interp(-300.0, -rfs, es)) if rfs.max() >= 300 else "aucun"
    L.append(f"   e(V_c >= 0,9 V_loi jusqu'à 300 kpc) = {s90_300} ; jusqu'à 1 Mpc = {s90_1000} ; e(r_f = 300 kpc) = {e300}")
    for e in EXC:
        st = g.etat_excès(br, M, e)
        if st is None:
            L.append(f"   e={e}: hors branche"); continue
        rats = [g.Vc_bvp(st['sol'], r)[0]/g.Vloi(r)[0] if r <= Rk else np.nan for r in RAY]
        L.append(f"   e={e:5.3f} t={st['t']:.4g} (sqrt(t)V_f={np.sqrt(st['t'])*Vf:.1f} km/s) r_f={st['rf_kpc']:7.1f} kpc M_c/M={st['Mc_frac']:.3f} V_c/V_loi @100,200,300,500,1000 kpc = " + " ".join(f"{x:.3f}" for x in rats))
        res.append(dict(Vf=Vf, m=m, R=Rk, f=f, e=e, t=st['t'], rf=st['rf_kpc'], Mcf=st['Mc_frac'], rats=rats))
    print(L[-8:] if len(L) >= 8 else L, f"({time.time()-t0:.0f} s)", flush=True)
txt = "\n".join(L); open('e1271/reel_out.txt', 'w').write(txt + "\n")
json.dump(res, open('e1271/reel.json', 'w'), indent=1, default=float)
print(txt)
